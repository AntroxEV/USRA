using System.IO;
using PureHDF;

namespace USRA.Desktop;

public enum MotionSpectrumType { PseudoAcceleration, AbsoluteAcceleration }

/// <summary>Numerical data for one representation, in the canonical units of the .mot format.</summary>
public sealed record MotionNumericalRepresentation(
    string Identifier,
    GroundMotionKind Kind,
    double[] Abscissa,
    double[,]? Acceleration = null,
    double[]? Ordinate = null,
    double? DampingRatio = null,
    MotionSpectrumType? SpectrumType = null);

public sealed record MotionNumericalFile(
    string DatasetId,
    string RevisionId,
    IReadOnlyList<MotionNumericalRepresentation> Representations);

public enum MotionFileProblem { Missing, Unreadable, Corrupt, Unsupported, Mismatch }

public sealed class MotionFileException : IOException
{
    public MotionFileException(MotionFileProblem problem, string message, Exception? inner = null) : base(message, inner) => Problem = problem;
    public MotionFileProblem Problem { get; }
}

/// <summary>Versioned, copy-on-write storage for numerical ground motion data.</summary>
public static class MotionFileService
{
    public const int SchemaVersion = 1;
    public const string Format = "usra-motion";
    private const int MaxSamples = 10_000_000;
    private const long MaxElements = 50_000_000;
    private const int MaxRepresentations = 10_000;

    public static void Validate(MotionNumericalFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        GroundMotionDataset.ValidateIdentifier(file.DatasetId, "dataset");
        GroundMotionDataset.ValidateIdentifier(file.RevisionId, "revision");
        if (file.Representations is null || file.Representations.Count > MaxRepresentations)
            throw new InvalidDataException("Invalid representation collection.");
        var ids = new HashSet<string>(StringComparer.Ordinal);
        foreach (var rep in file.Representations)
        {
            if (rep is null) throw new InvalidDataException("Null numerical representation.");
            GroundMotionDataset.ValidateIdentifier(rep.Identifier, "representation");
            if (!ids.Add(rep.Identifier)) throw new InvalidDataException("Duplicate numerical representation identifier.");
            if (!Enum.IsDefined(rep.Kind)) throw new InvalidDataException("Unknown numerical representation kind.");
            var x = rep.Abscissa;
            if (x is null || x.Length < 2 || x.Length > MaxSamples)
                throw new InvalidDataException("Abscissa must contain between 2 and 10000000 samples.");
            for (int i = 0; i < x.Length; i++)
                if (!double.IsFinite(x[i]) || (i > 0 && x[i] <= x[i - 1]) || (rep.Kind != GroundMotionKind.TimeHistory && x[i] < 0))
                    throw new InvalidDataException("Abscissa must be finite and strictly increasing; frequency and period must be nonnegative.");
            if (rep.Kind == GroundMotionKind.TimeHistory)
            {
                var a = rep.Acceleration;
                if (a is null || a.GetLength(0) != x.Length || a.GetLength(1) < 1 || a.LongLength > MaxElements || rep.Ordinate is not null || rep.DampingRatio is not null || rep.SpectrumType is not null)
                    throw new InvalidDataException("Invalid time-history dimensions or metadata.");
                foreach (double value in a) if (!double.IsFinite(value)) throw new InvalidDataException("Acceleration must be finite.");
            }
            else
            {
                var y = rep.Ordinate;
                if (rep.Acceleration is not null || y is null || y.Length != x.Length)
                    throw new InvalidDataException("Invalid spectrum dimensions.");
                foreach (double value in y) if (!double.IsFinite(value) || value < 0) throw new InvalidDataException("Spectrum ordinates must be finite and nonnegative.");
                if (rep.Kind == GroundMotionKind.ResponseSpectrum)
                {
                    if (rep.DampingRatio is not double damping || !double.IsFinite(damping) || damping < 0 || damping > 1 || rep.SpectrumType is not MotionSpectrumType type || !Enum.IsDefined(type))
                        throw new InvalidDataException("Response spectrum requires a valid damping ratio and spectrum type.");
                }
                else if (rep.DampingRatio is not null || rep.SpectrumType is not null)
                    throw new InvalidDataException("PSD cannot have response-spectrum metadata.");
            }
        }
    }

    /// <summary>Reads and validates all numerical data; optional IDs reject a different file or revision.</summary>
    public static MotionNumericalFile Read(string path, string? expectedDatasetId = null, string? expectedRevisionId = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        try
        {
            using var stream = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read);
            using var root = H5File.Open(stream, leaveOpen: true);
            if (Text(root, "format") != Format) throw new MotionFileException(MotionFileProblem.Corrupt, "Not a USRA motion file.");
            int version = root.Attribute("schema_version").Read<int>();
            if (version != SchemaVersion) throw new MotionFileException(MotionFileProblem.Unsupported, $"Unsupported motion schema version {version}.");
            string datasetId = Text(root, "dataset_id");
            string revisionId = Text(root, "revision_id");
            if ((expectedDatasetId is not null && datasetId != expectedDatasetId) || (expectedRevisionId is not null && revisionId != expectedRevisionId))
                throw new MotionFileException(MotionFileProblem.Mismatch, "Motion dataset or revision identifier does not match the expected value.");
            var groups = root.Group("representations").Children().ToArray();
            if (groups.Length > MaxRepresentations) throw new InvalidDataException("Too many representations.");
            var representations = new List<MotionNumericalRepresentation>(groups.Length);
            foreach (var item in groups)
            {
                if (item is not IH5Group group) throw new InvalidDataException("Representation entry is not a group.");
                string id = Text(group, "representation_id");
                string kind = Text(group, "kind");
                if (kind == "time_history")
                {
                    RequireUnits(group, "s", "m/s^2");
                    var x = ReadVector(group, "time");
                    var data = ReadMatrix(group, "acceleration", x.Length);
                    representations.Add(new(id, GroundMotionKind.TimeHistory, x, Acceleration: data));
                }
                else if (kind == "psd")
                {
                    RequireUnits(group, "Hz", "(m/s^2)^2/Hz");
                    if (Text(group, "sidedness") != "one-sided") throw new InvalidDataException("Unsupported PSD sidedness.");
                    representations.Add(new(id, GroundMotionKind.PowerSpectralDensity, ReadVector(group, "frequency"), Ordinate: ReadVector(group, "psd")));
                }
                else if (kind == "response_spectrum")
                {
                    RequireUnits(group, "s", "m/s^2");
                    var type = Text(group, "spectrum_type") switch
                    {
                        "pseudo_acceleration" => MotionSpectrumType.PseudoAcceleration,
                        "absolute_acceleration" => MotionSpectrumType.AbsoluteAcceleration,
                        _ => throw new InvalidDataException("Unsupported response spectrum type.")
                    };
                    representations.Add(new(id, GroundMotionKind.ResponseSpectrum, ReadVector(group, "period"), Ordinate: ReadVector(group, "spectral_acceleration"), DampingRatio: group.Attribute("damping_ratio").Read<double>(), SpectrumType: type));
                }
                else throw new InvalidDataException($"Unknown representation kind '{kind}'.");
            }
            var result = new MotionNumericalFile(datasetId, revisionId, representations);
            Validate(result);
            return result;
        }
        catch (MotionFileException) { throw; }
        catch (FileNotFoundException ex) { throw new MotionFileException(MotionFileProblem.Missing, $"Motion file not found: {path}", ex); }
        catch (DirectoryNotFoundException ex) { throw new MotionFileException(MotionFileProblem.Missing, $"Motion directory not found: {path}", ex); }
        catch (UnauthorizedAccessException ex) { throw new MotionFileException(MotionFileProblem.Unreadable, $"Motion file cannot be accessed: {path}", ex); }
        catch (InvalidDataException ex) { throw new MotionFileException(MotionFileProblem.Corrupt, $"Invalid motion file: {ex.Message}", ex); }
        catch (Exception ex) when (ex is EndOfStreamException or KeyNotFoundException or FormatException or InvalidOperationException or ArgumentException or NotSupportedException or IndexOutOfRangeException ||
            (ex.GetType() == typeof(Exception) && ex.Source == "PureHDF"))
        { throw new MotionFileException(MotionFileProblem.Corrupt, $"Invalid motion file: {ex.Message}", ex); }
        catch (IOException ex) { throw new MotionFileException(MotionFileProblem.Unreadable, $"Motion file cannot be read: {ex.Message}", ex); }
    }

    /// <summary>Reads and validates a file without retaining its numerical arrays.</summary>
    public static (string DatasetId, string RevisionId, int RepresentationCount) Inspect(string path, string? expectedDatasetId = null, string? expectedRevisionId = null)
    {
        var file = Read(path, expectedDatasetId, expectedRevisionId);
        return (file.DatasetId, file.RevisionId, file.Representations.Count);
    }

    /// <summary>Reads the referenced file and checks its representations against project metadata.</summary>
    public static MotionNumericalFile ReadForProject(ProjectState project, GroundMotionDataset dataset, string? requiredRepresentationId = null, string? expectedRevisionId = null)
    {
        ArgumentNullException.ThrowIfNull(project);
        ArgumentNullException.ThrowIfNull(dataset);
        if (!project.GroundMotions.Contains(dataset)) throw new ArgumentException("Dataset does not belong to project.", nameof(dataset));
        if (project.ProjectDirectory is null) throw new InvalidOperationException("Project has not been saved.");
        if (expectedRevisionId is not null && dataset.ExpectedRevisionId is not null && expectedRevisionId != dataset.ExpectedRevisionId)
            throw new MotionFileException(MotionFileProblem.Mismatch, "Requested revision does not match project metadata.");
        var file = Read(Path.GetFullPath(dataset.MotionFilePath, project.ProjectDirectory), dataset.Identifier, dataset.ExpectedRevisionId ?? expectedRevisionId);
        foreach (var representation in file.Representations)
        {
            var metadata = dataset.Representations.FirstOrDefault(r => r.Identifier == representation.Identifier);
            if (metadata is null || metadata.Kind != representation.Kind)
                throw new MotionFileException(MotionFileProblem.Mismatch, $"Representation '{representation.Identifier}' does not match project metadata.");
        }
        if (requiredRepresentationId is not null && !file.Representations.Any(r => r.Identifier == requiredRepresentationId))
            throw new MotionFileException(MotionFileProblem.Mismatch, $"Numerical representation '{requiredRepresentationId}' is missing.");
        return file;
    }

    /// <summary>Publishes a complete numerical snapshot as a new revision, then updates its project reference.</summary>
    public static string PublishRevision(ProjectState project, GroundMotionDataset dataset, IReadOnlyList<MotionNumericalRepresentation> representations,
        IReadOnlyList<GroundMotionRepresentation>? projectRepresentations = null)
    {
        ArgumentNullException.ThrowIfNull(project);
        ArgumentNullException.ThrowIfNull(dataset);
        if (!project.GroundMotions.Contains(dataset)) throw new ArgumentException("Dataset does not belong to project.", nameof(dataset));
        if (project.ProjectDirectory is null) throw new InvalidOperationException("Save the project before publishing numerical data.");
        ArgumentNullException.ThrowIfNull(representations);
        string revision = Guid.NewGuid().ToString("N");
        var file = new MotionNumericalFile(dataset.Identifier, revision, representations);
        Validate(file);
        var proposed = projectRepresentations ?? dataset.Representations;
        GroundMotionDataset.ValidateRepresentations(proposed);
        foreach (var rep in representations)
        {
            var metadata = proposed.FirstOrDefault(r => r.Identifier == rep.Identifier);
            if (metadata is null || metadata.Kind != rep.Kind) throw new InvalidDataException("Numerical representation does not match project metadata.");
        }
        string oldPath = Path.GetFullPath(dataset.MotionFilePath, project.ProjectDirectory);
        string directory = Path.GetDirectoryName(oldPath)!;
        string destination = Path.Combine(directory, $"motion.{revision}.mot");
        string relative = Path.GetRelativePath(project.ProjectDirectory, destination);
        GroundMotionDataset.ValidatePath(relative);
        string temporary = Path.Combine(directory, $".{Guid.NewGuid():N}.tmp");
        bool created = false;
        try
        {
            using (var stream = new FileStream(temporary, FileMode.CreateNew, FileAccess.ReadWrite, FileShare.None))
            {
                created = true;
                Build(file).Write(stream);
                stream.Flush(flushToDisk: true);
            }
            Read(temporary, dataset.Identifier, revision);
            File.Move(temporary, destination, overwrite: false);
            created = false;
            if (projectRepresentations is not null) dataset.SetRepresentations(proposed);
            dataset.MotionFilePath = relative;
            dataset.SetExpectedRevision(revision);
            return destination;
        }
        finally { if (created) File.Delete(temporary); }
    }

    private static H5File Build(MotionNumericalFile file)
    {
        var groups = new H5Group();
        for (int i = 0; i < file.Representations.Count; i++)
        {
            var rep = file.Representations[i];
            var group = new H5Group { Attributes = new() { ["representation_id"] = rep.Identifier } };
            if (rep.Kind == GroundMotionKind.TimeHistory)
            {
                group.Attributes["kind"] = "time_history";
                group.Attributes["abscissa_unit"] = "s";
                group.Attributes["ordinate_unit"] = "m/s^2";
                group["time"] = rep.Abscissa;
                group["acceleration"] = rep.Acceleration!;
            }
            else if (rep.Kind == GroundMotionKind.PowerSpectralDensity)
            {
                group.Attributes["kind"] = "psd";
                group.Attributes["abscissa_unit"] = "Hz";
                group.Attributes["ordinate_unit"] = "(m/s^2)^2/Hz";
                group.Attributes["sidedness"] = "one-sided";
                group["frequency"] = rep.Abscissa;
                group["psd"] = rep.Ordinate!;
            }
            else
            {
                group.Attributes["kind"] = "response_spectrum";
                group.Attributes["abscissa_unit"] = "s";
                group.Attributes["ordinate_unit"] = "m/s^2";
                group.Attributes["damping_ratio"] = rep.DampingRatio!.Value;
                group.Attributes["spectrum_type"] = rep.SpectrumType == MotionSpectrumType.PseudoAcceleration ? "pseudo_acceleration" : "absolute_acceleration";
                group["period"] = rep.Abscissa;
                group["spectral_acceleration"] = rep.Ordinate!;
            }
            groups[$"r{i:D8}"] = group;
        }
        return new H5File
        {
            Attributes = new() { ["format"] = Format, ["schema_version"] = SchemaVersion, ["dataset_id"] = file.DatasetId, ["revision_id"] = file.RevisionId },
            ["representations"] = groups
        };
    }

    private static string Text(IH5Object obj, string name) => obj.Attribute(name).Read<string>();
    private static void RequireUnits(IH5Object group, string x, string y)
    {
        if (Text(group, "abscissa_unit") != x || Text(group, "ordinate_unit") != y) throw new InvalidDataException("Noncanonical or missing numerical units.");
    }
    private static void CheckDataset(IH5Dataset dataset, int rank)
    {
        if (dataset.Type.Class != H5DataTypeClass.FloatingPoint || dataset.Type.Size != 8 || dataset.Space.Rank != rank ||
            dataset.Layout.Class is not (H5DataLayoutClass.Contiguous or H5DataLayoutClass.Compact))
            throw new InvalidDataException($"Invalid numerical dataset: type={dataset.Type.Class}, size={dataset.Type.Size}, rank={dataset.Space.Rank}, layout={dataset.Layout.Class}.");
        ulong count = 1;
        foreach (ulong dimension in dataset.Space.Dimensions)
        {
            if (dimension == 0 || dimension > MaxSamples || count > MaxElements / dimension)
                throw new InvalidDataException("Numerical dataset exceeds size limits.");
            count *= dimension;
        }
    }
    private static double[] ReadVector(IH5Group group, string name)
    {
        var dataset = group.Dataset(name);
        CheckDataset(dataset, 1);
        return dataset.Read<double[]>();
    }
    private static double[,] ReadMatrix(IH5Group group, string name, int rows)
    {
        var dataset = group.Dataset(name);
        CheckDataset(dataset, 2);
        if (dataset.Space.Dimensions[0] != (ulong)rows) throw new InvalidDataException("Time and acceleration sample counts differ.");
        return dataset.Read<double[,]>();
    }
}
