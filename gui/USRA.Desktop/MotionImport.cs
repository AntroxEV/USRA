using System.Globalization;
using System.IO;
using System.Text.RegularExpressions;

namespace USRA.Desktop;

public enum MotionAccelerationUnit { MetresPerSecondSquared, CentimetresPerSecondSquared, Gravity }
public enum MotionImportFormat { Delimited, PeerAt2 }

public sealed record MotionImportOptions(GroundMotionKind Kind, MotionImportFormat Format, MotionAccelerationUnit AccelerationUnit,
    MotionSpectrumType? SpectrumType = null, double? DampingRatio = null);

/// <summary>Reads explicitly specified text formats into canonical numerical representations.</summary>
public static class MotionImport
{
    private static readonly Regex PeerHeader = new(@"NPTS\s*=\s*(\d+)\s*,?\s*DT\s*=\s*([+\-\d.eEdD]+)\s*(?:SEC|S)?\s*,?\s*$", RegexOptions.IgnoreCase | RegexOptions.CultureInvariant);

    public static MotionNumericalRepresentation Read(string path, string identifier, MotionImportOptions options)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        ArgumentNullException.ThrowIfNull(options);
        if (!Enum.IsDefined(options.Kind) || !Enum.IsDefined(options.Format) || !Enum.IsDefined(options.AccelerationUnit))
            throw new InvalidDataException("Invalid import options.");
        if (options.Kind != GroundMotionKind.ResponseSpectrum && (options.SpectrumType is not null || options.DampingRatio is not null))
            throw new InvalidDataException("Spectrum type and damping apply only to response spectra.");
        double factor = options.AccelerationUnit switch
        {
            MotionAccelerationUnit.MetresPerSecondSquared => 1.0,
            MotionAccelerationUnit.CentimetresPerSecondSquared => 0.01,
            MotionAccelerationUnit.Gravity => 9.80665,
            _ => throw new InvalidDataException("Unknown acceleration unit.")
        };
        var lines = File.ReadAllLines(path);
        MotionNumericalRepresentation representation;
        if (options.Format == MotionImportFormat.PeerAt2)
        {
            if (options.Kind != GroundMotionKind.TimeHistory) throw new InvalidDataException("PEER records must be imported as time histories.");
            int header = Array.FindIndex(lines, line => PeerHeader.IsMatch(line));
            if (header < 0) throw new InvalidDataException("PEER header must contain NPTS and DT.");
            var match = PeerHeader.Match(lines[header]);
            if (!int.TryParse(match.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out int count) || count < 2 || count > 10_000_000)
                throw new InvalidDataException("PEER NPTS must be between 2 and 10000000.");
            double dt = Number(match.Groups[2].Value, header + 1);
            if (dt <= 0) throw new InvalidDataException("PEER DT must be positive.");
            var values = new List<double>(count);
            for (int i = header + 1; i < lines.Length; i++)
                foreach (string token in lines[i].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries))
                {
                    if (values.Count == count) throw new InvalidDataException("PEER contains more values than NPTS.");
                    values.Add(Number(token, i + 1));
                }
            if (values.Count != count) throw new InvalidDataException($"PEER specifies {count} samples but contains {values.Count}.");
            var time = new double[count];
            var acceleration = new double[count, 1];
            for (int i = 0; i < count; i++) { time[i] = i * dt; acceleration[i, 0] = values[i] * factor; }
            representation = new(identifier, options.Kind, time, Acceleration: acceleration);
        }
        else
        {
            var rows = new List<double[]>();
            int columns = 0;
            for (int i = 0; i < lines.Length; i++)
            {
                string line = lines[i].Trim();
                if (line.Length == 0) continue;
                string[] tokens = line.Contains(',') ? line.Split(',').Select(s => s.Trim()).ToArray() : line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (columns == 0) columns = tokens.Length;
                if (columns < 2 || tokens.Length != columns || (options.Kind != GroundMotionKind.TimeHistory && columns != 2))
                    throw new InvalidDataException($"Inconsistent or invalid column count on line {i + 1}.");
                if (rows.Count >= 10_000_000 || (long)(rows.Count + 1) * (columns - 1) > 50_000_000)
                    throw new InvalidDataException("Import exceeds numerical size limits.");
                rows.Add(tokens.Select(token => Number(token, i + 1)).ToArray());
            }
            if (rows.Count < 2) throw new InvalidDataException("At least two data rows are required.");
            var x = rows.Select(row => row[0]).ToArray();
            if (options.Kind == GroundMotionKind.TimeHistory)
            {
                var acceleration = new double[rows.Count, columns - 1];
                for (int i = 0; i < rows.Count; i++) for (int j = 1; j < columns; j++) acceleration[i, j - 1] = rows[i][j] * factor;
                representation = new(identifier, options.Kind, x, Acceleration: acceleration);
            }
            else
            {
                double ordinateFactor = options.Kind == GroundMotionKind.PowerSpectralDensity ? factor * factor : factor;
                representation = new(identifier, options.Kind, x, Ordinate: rows.Select(row => row[1] * ordinateFactor).ToArray(),
                    DampingRatio: options.DampingRatio, SpectrumType: options.SpectrumType);
            }
        }
        MotionFileService.Validate(new("import", "validation", [representation]));
        return representation;
    }

    private static double Number(string token, int line)
    {
        if (!double.TryParse(token.Replace('D', 'E').Replace('d', 'e'), NumberStyles.Float, CultureInfo.InvariantCulture, out double value) || !double.IsFinite(value))
            throw new InvalidDataException($"Invalid number '{token}' on line {line}.");
        return value;
    }
}
