using System.IO;
using System.Reflection;
using System.Text.Json;

namespace USRA.Desktop;

public sealed record CurvePoint(double StrainPercent, double Value);
public sealed record ConstitutiveCurve(string Identifier, string Name, string Source,
                                       IReadOnlyList<CurvePoint> Modulus, IReadOnlyList<CurvePoint> Damping);

public sealed class CurveCatalogue
{
    public List<ConstitutiveCurve> Curves { get; } = new();
    public List<string> Errors { get; } = new();

    public CurveCatalogue()
    {
        var assembly = Assembly.GetExecutingAssembly();
        var resources = assembly.GetManifestResourceNames().Where(n => n.Contains(".CurveData.") && n.EndsWith(".json", StringComparison.OrdinalIgnoreCase)).OrderBy(n => n).ToArray();
        if (resources.Length == 0) Errors.Add("No embedded cyclic-curve files were found.");
        foreach (var resource in resources)
        {
            try
            {
                using var stream = assembly.GetManifestResourceStream(resource) ?? throw new InvalidDataException("Resource is missing.");
                using var document = JsonDocument.Parse(stream);
                var root = document.RootElement;
                string name = root.GetProperty("name").GetString() ?? throw new InvalidDataException("Curve name is missing.");
                var units = root.GetProperty("units");
                if (units.GetProperty("strain").GetString() != "percent" || units.GetProperty("damping").GetString() != "percent" ||
                    units.GetProperty("modulus_ratio").GetString() != "dimensionless")
                    throw new InvalidDataException("Unsupported curve units.");
                var modulus = Points(root, "strain_percent_g", "modulus_ratio");
                var damping = Points(root, "strain_percent_damping", "damping_percent");
                const string marker = ".CurveData.";
                string identifier = resource[(resource.IndexOf(marker, StringComparison.Ordinal) + marker.Length)..^5];
                Curves.Add(new ConstitutiveCurve(identifier, name, root.GetProperty("source").GetString() ?? "", modulus, damping));
            }
            catch (Exception ex) when (ex is JsonException or InvalidDataException or InvalidOperationException or KeyNotFoundException or FormatException or OverflowException or IOException)
            {
                Errors.Add($"{resource}: {ex.Message}");
            }
        }
    }

    private static IReadOnlyList<CurvePoint> Points(JsonElement root, string xName, string yName)
    {
        var xs = root.GetProperty(xName).EnumerateArray().Select(v => v.GetDouble()).ToArray();
        var ys = root.GetProperty(yName).EnumerateArray().Select(v => v.GetDouble()).ToArray();
        if (xs.Length < 2 || xs.Length != ys.Length) throw new InvalidDataException("Curve arrays must have matching lengths of at least two.");
        var points = new List<CurvePoint>();
        for (int i = 0; i < xs.Length; i++)
        {
            if (!double.IsFinite(xs[i]) || xs[i] <= 0 || !double.IsFinite(ys[i]) || ys[i] < 0 || (i > 0 && xs[i] <= xs[i - 1]))
                throw new InvalidDataException("Curve data must be finite, non-negative and ordered by positive strain.");
            points.Add(new CurvePoint(xs[i], ys[i]));
        }
        return points;
    }
}
