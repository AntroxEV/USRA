using System.Globalization;
using System.IO;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Text.RegularExpressions;

namespace USRA.Desktop;

/// <summary>Reads and writes versioned project documents without serializing the WPF object graph.</summary>
public static class ProjectPersistence
{
    public const string FileExtension = ".usra";
    private const string Format = "usra-project";
    private const int Version = 3;
    private static readonly JsonSerializerOptions Options = new()
    {
        PropertyNamingPolicy = JsonNamingPolicy.CamelCase,
        WriteIndented = true,
        UnmappedMemberHandling = JsonUnmappedMemberHandling.Disallow,
        AllowDuplicateProperties = false,
        Converters = { new JsonStringEnumConverter(JsonNamingPolicy.CamelCase, allowIntegerValues: false) }
    };

    public static void Save(string path, ProjectState project)
    {
        CheckExtension(path);
        ArgumentNullException.ThrowIfNull(project);
        string destination = Path.GetFullPath(path);
        string directory = Path.GetDirectoryName(destination)!;
        var document = Snapshot(project);
        if (project.ProjectDirectory is not null)
            foreach (var motion in document.GroundMotions)
            {
                string target = Path.GetFullPath(motion.MotionFilePath, project.ProjectDirectory);
                motion.MotionFilePath = Path.GetRelativePath(directory, target);
                GroundMotionDataset.ValidatePath(motion.MotionFilePath);
            }
        Validate(document);
        string json = JsonSerializer.Serialize(document, Options);
        string temporary = Path.Combine(directory, $".{Path.GetFileName(destination)}.{Guid.NewGuid():N}.tmp");
        bool created = false;
        try
        {
            using (var stream = new FileStream(temporary, FileMode.CreateNew, FileAccess.Write, FileShare.None))
            {
                created = true;
                using (var writer = new StreamWriter(stream, leaveOpen: true)) writer.Write(json);
                stream.Flush(flushToDisk: true);
            }
            File.Move(temporary, destination, overwrite: true);
            created = false;
            for (int i = 0; i < project.GroundMotions.Count; i++)
            {
                project.GroundMotions[i].RebasePath(document.GroundMotions[i].MotionFilePath);
                project.GroundMotions[i].MarkSaved();
            }
            project.ProjectDirectory = directory;
        }
        finally
        {
            if (created) File.Delete(temporary);
        }
    }

    public static ProjectState Load(string path)
    {
        CheckExtension(path);
        string fullPath = Path.GetFullPath(path);
        var project = Deserialize(File.ReadAllText(fullPath));
        project.ProjectDirectory = Path.GetDirectoryName(fullPath)!;
        return project;
    }

    public static string Serialize(ProjectState project)
    {
        ArgumentNullException.ThrowIfNull(project);
        var document = Snapshot(project);
        Validate(document);
        return JsonSerializer.Serialize(document, Options);
    }

    public static ProjectState Deserialize(string json)
    {
        ArgumentNullException.ThrowIfNull(json);
        try
        {
            using var parsed = JsonDocument.Parse(json);
            var root = parsed.RootElement;
            if (root.ValueKind != JsonValueKind.Object || !root.TryGetProperty("format", out var format) ||
                format.ValueKind != JsonValueKind.String || format.GetString() != Format)
                throw new InvalidDataException("Invalid project format; expected 'usra-project'.");
            if (!root.TryGetProperty("schemaVersion", out var version) || version.ValueKind != JsonValueKind.Number || !version.TryGetInt32(out int number))
                throw new InvalidDataException("Project schemaVersion must be an integer.");
            if (number is not (1 or 2 or Version))
                throw new InvalidDataException($"Unsupported project schema version {number}; expected 1, 2 or {Version}.");
            if (number >= 2 && !root.TryGetProperty("groundMotions", out _))
                throw new InvalidDataException("Version 2 and later projects must include groundMotions.");
            var document = JsonSerializer.Deserialize<ProjectDocument>(json, Options)
                ?? throw new InvalidDataException("Project document is empty.");
            Validate(document);
            return Restore(document);
        }
        catch (JsonException ex)
        {
            throw new InvalidDataException($"Invalid project JSON: {ex.Message}", ex);
        }
    }

    private static void CheckExtension(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        if (!string.Equals(Path.GetExtension(path), FileExtension, StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException($"Project files must use the {FileExtension} extension.", nameof(path));
    }

    private static ProjectDocument Snapshot(ProjectState project)
    {
        var profile = project.SoilProfile;
        foreach (var layer in profile.Layers)
            if (layer.Material is not null && !profile.Materials.Any(m => ReferenceEquals(m, layer.Material)))
                throw new InvalidDataException($"Layer '{layer.Identifier}' does not reference a project material.");
        if (profile.Bedrock.Material is not null && !profile.Materials.Any(m => ReferenceEquals(m, profile.Bedrock.Material)))
            throw new InvalidDataException("Bedrock does not reference a project material.");
        foreach (var analysisCase in project.Cases)
        {
            if (!ReferenceEquals(analysisCase.SoilProfile, profile))
                throw new InvalidDataException($"Case '{analysisCase.Identifier}' belongs to another project.");
            foreach (var setting in analysisCase.LayerSettings)
                if (!profile.Layers.Any(layer => ReferenceEquals(layer, setting.Layer)))
                    throw new InvalidDataException($"Case '{analysisCase.Identifier}' references a layer outside the project.");
        }
        return new ProjectDocument
        {
            Format = Format,
            SchemaVersion = Version,
            Metadata = new() { Name = project.Name, Description = project.Description },
            NextCaseNumber = project.NextCaseNumber,
            Materials = profile.Materials.Select(m => new MaterialDocument
            {
                Id = m.Identifier, Name = m.Name, IsBuiltIn = m.IsBuiltIn, DensityKgPerM3 = m.Density,
                ReferenceVelocityMPerS = m.ReferenceVelocity, DampingRatio = m.Damping, Color = m.Color,
                PressureVelocity = m.PressureVelocity is null ? null : new() { ReferencePressureKpa = m.PressureVelocity.ReferencePressure, Exponent = m.PressureVelocity.Exponent },
                ConstitutiveCurveId = m.ConstitutiveRelationship
            }).ToList(),
            SoilProfile = new()
            {
                NextLayerNumber = profile.NextLayerNumber,
                Layers = profile.Layers.Select(layer => new LayerDocument
                {
                    Id = layer.Identifier, MaterialId = layer.MaterialIdentifier!, ThicknessM = ParseThickness(layer)
                }).ToList(),
                Bedrock = new() { MaterialId = profile.Bedrock.MaterialIdentifier! }
            },
            AnalysisCases = project.Cases.Select(c => new AnalysisCaseDocument
            {
                Id = c.Identifier, Name = c.Name, AnalysisType = AnalysisTypeText(c.AnalysisType),
                GroundMotionDatasetId = c.GroundMotionDatasetId, GroundMotionRepresentationId = c.GroundMotionRepresentationId,
                Boundary = BoundaryText(c.Boundary), LayerSettings = c.LayerSettings.Select(s => new LayerSettingsDocument
                {
                    LayerId = s.Layer.Identifier, Model = ModelText(s.Model), PressureDependent = s.PressureDependent,
                    Sublayers = s.TrySublayers(out int n) ? n : throw new InvalidDataException($"Case '{c.Identifier}', layer '{s.Layer.Identifier}' has an invalid sublayer count.")
                }).ToList()
            }).ToList(),
            ExternalDatasets = project.ExternalDatasets.Select(d => new ExternalDatasetDocument
            {
                Id = d.Identifier, Kind = d.Kind, Location = d.Location, Source = d.Source
            }).ToList(),
            GeotechnicalDatasets = project.GeotechnicalDatasets.Select(d => new GeotechnicalDatasetDocument
            {
                Id = d.Identifier, Name = d.Name, MaterialId = d.MaterialIdentifier
            }).ToList(),
            GroundMotions = project.GroundMotions.Select(d => new GroundMotionDocument
            {
                Id = d.Identifier, Name = d.Name, MotionFilePath = d.MotionFilePath, ExpectedRevisionId = d.ExpectedRevisionId, Representations = d.Representations.ToList()
            }).ToList()
        };
    }

    private static double ParseThickness(SoilLayer layer) =>
        ProfileProperties.TryNumber(layer.Thickness, false, out double value) ? value :
        throw new InvalidDataException($"Layer '{layer.Identifier}' has an invalid thickness.");

    private static void Validate(ProjectDocument d)
    {
        if (d.Format != Format || d.SchemaVersion is not (1 or 2 or Version)) throw new InvalidDataException("Unsupported project format or version.");
        if (d.Metadata is null || d.Metadata.Name is null || d.Metadata.Description is null) throw new InvalidDataException("Project metadata must include a name and description.");
        if (d.NextCaseNumber < 1 || d.NextCaseNumber == int.MaxValue) throw new InvalidDataException("Invalid next case number.");
        if (d.Materials is null || d.SoilProfile is null || d.AnalysisCases is null || d.ExternalDatasets is null || d.GeotechnicalDatasets is null || d.GroundMotions is null)
            throw new InvalidDataException("Project collections and soil profile must not be null.");
        var materials = new Dictionary<string, MaterialDocument>(StringComparer.Ordinal);
        foreach (var m in d.Materials)
        {
            if (m is null) throw new InvalidDataException("Material must not be null.");
            Id(m.Id, "material");
            if (!materials.TryAdd(m.Id, m)) throw new InvalidDataException($"Duplicate material identifier '{m.Id}'.");
            Text(m.Name, $"Material '{m.Id}' name");
            if (!Positive(m.DensityKgPerM3) || !Positive(m.ReferenceVelocityMPerS) ||
                !double.IsFinite(m.DensityKgPerM3 * m.ReferenceVelocityMPerS * m.ReferenceVelocityMPerS) ||
                !double.IsFinite(m.DampingRatio) || m.DampingRatio < 0 || m.DampingRatio > 1)
                throw new InvalidDataException($"Material '{m.Id}' has invalid physical values.");
            if (m.Color is null || !Regex.IsMatch(m.Color, "^#[0-9a-fA-F]{6}$")) throw new InvalidDataException($"Material '{m.Id}' has an invalid colour.");
            if (m.PressureVelocity is { } p && (!Positive(p.ReferencePressureKpa) || !double.IsFinite(p.Exponent) || p.Exponent < 0))
                throw new InvalidDataException($"Material '{m.Id}' has invalid pressure-velocity parameters.");
            if (m.ConstitutiveCurveId is not null) Id(m.ConstitutiveCurveId, "constitutive curve");
        }
        var profile = d.SoilProfile;
        if (profile.NextLayerNumber < 1 || profile.NextLayerNumber == int.MaxValue || profile.Layers is null || profile.Bedrock is null)
            throw new InvalidDataException("Invalid soil profile or next layer number.");
        MaterialReference(profile.Bedrock.MaterialId, materials, "Bedrock");
        var layers = new Dictionary<string, LayerDocument>(StringComparer.Ordinal);
        foreach (var layer in profile.Layers)
        {
            if (layer is null) throw new InvalidDataException("Layer must not be null.");
            Id(layer.Id, "layer");
            if (!layers.TryAdd(layer.Id, layer)) throw new InvalidDataException($"Duplicate layer identifier '{layer.Id}'.");
            MaterialReference(layer.MaterialId, materials, $"Layer '{layer.Id}'");
            if (!Positive(layer.ThicknessM)) throw new InvalidDataException($"Layer '{layer.Id}' has invalid thickness.");
        }
        var motions = new Dictionary<string, GroundMotionDocument>(StringComparer.Ordinal);
        foreach (var motion in d.GroundMotions)
        {
            if (motion is null || motion.Representations is null) throw new InvalidDataException("Ground motion dataset and representations must not be null.");
            GroundMotionDataset.ValidateIdentifier(motion.Id, "dataset");
            Text(motion.Name, "Ground motion dataset name");
            GroundMotionDataset.ValidatePath(motion.MotionFilePath);
            if (motion.ExpectedRevisionId is not null) GroundMotionDataset.ValidateIdentifier(motion.ExpectedRevisionId, "revision");
            GroundMotionDataset.ValidateRepresentations(motion.Representations);
            if (!motions.TryAdd(motion.Id, motion)) throw new InvalidDataException("Duplicate ground motion dataset identifier.");
        }
        var caseIds = new HashSet<string>(StringComparer.Ordinal);
        foreach (var c in d.AnalysisCases)
        {
            if (c is null) throw new InvalidDataException("Analysis case must not be null.");
            Id(c.Id, "case");
            if (!caseIds.Add(c.Id)) throw new InvalidDataException($"Duplicate case identifier '{c.Id}'.");
            Text(c.Name, $"Case '{c.Id}' name");
            ParseAnalysisType(c.AnalysisType);
            ParseBoundary(c.Boundary);
            if ((c.GroundMotionDatasetId is null) != (c.GroundMotionRepresentationId is null))
                throw new InvalidDataException($"Case '{c.Id}' must specify both ground motion references.");
            if (c.GroundMotionDatasetId is not null)
            {
                GroundMotionDataset.ValidateIdentifier(c.GroundMotionDatasetId, "dataset reference");
                GroundMotionDataset.ValidateIdentifier(c.GroundMotionRepresentationId, "representation reference");
                if (!motions.ContainsKey(c.GroundMotionDatasetId)) throw new InvalidDataException($"Case '{c.Id}' references an unknown ground motion dataset.");
            }
            if (c.LayerSettings is null) throw new InvalidDataException($"Case '{c.Id}' layer settings must not be null.");
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var s in c.LayerSettings)
            {
                if (s is null) throw new InvalidDataException($"Case '{c.Id}' contains null layer settings.");
                Id(s.LayerId, "layer reference");
                if (!layers.TryGetValue(s.LayerId, out var layer)) throw new InvalidDataException($"Case '{c.Id}' references unknown layer '{s.LayerId}'.");
                if (!seen.Add(s.LayerId)) throw new InvalidDataException($"Case '{c.Id}' has duplicate settings for layer '{s.LayerId}'.");
                ParseModel(s.Model);
                if (s.Sublayers <= 0) throw new InvalidDataException($"Case '{c.Id}', layer '{s.LayerId}' has invalid sublayers.");
                if (s.PressureDependent && materials[layer.MaterialId].PressureVelocity is null)
                    throw new InvalidDataException($"Case '{c.Id}', layer '{s.LayerId}' requires pressure-velocity parameters.");
            }
            if (seen.Count != layers.Count) throw new InvalidDataException($"Case '{c.Id}' must have settings for every layer.");
        }
        var datasetIds = new HashSet<string>(StringComparer.Ordinal);
        foreach (var dataset in d.ExternalDatasets)
        {
            if (dataset is null) throw new InvalidDataException("External dataset must not be null.");
            Id(dataset.Id, "dataset");
            if (!datasetIds.Add(dataset.Id)) throw new InvalidDataException($"Duplicate dataset identifier '{dataset.Id}'.");
            Text(dataset.Kind, $"Dataset '{dataset.Id}' kind");
            Text(dataset.Location, $"Dataset '{dataset.Id}' location");
        }
        foreach (var dataset in d.GeotechnicalDatasets)
        {
            if (dataset is null) throw new InvalidDataException("Geotechnical dataset must not be null.");
            Id(dataset.Id, "dataset");
            if (!datasetIds.Add(dataset.Id)) throw new InvalidDataException($"Duplicate dataset identifier '{dataset.Id}'.");
            Text(dataset.Name, $"Dataset '{dataset.Id}' name");
            if (dataset.MaterialId is not null) MaterialReference(dataset.MaterialId, materials, $"Dataset '{dataset.Id}'");
        }
    }

    private static ProjectState Restore(ProjectDocument d)
    {
        var profile = new SoilProfile(false);
        foreach (var m in d.Materials)
            profile.Materials.Add(new SoilMaterial(m.Id, m.Name, m.DensityKgPerM3, m.ReferenceVelocityMPerS, m.DampingRatio, m.Color,
                m.PressureVelocity is null ? null : new(m.PressureVelocity.ReferencePressureKpa, m.PressureVelocity.Exponent), m.ConstitutiveCurveId, m.IsBuiltIn));
        foreach (var l in d.SoilProfile.Layers)
            profile.Layers.Add(new SoilLayer(l.Id, profile.Materials) { MaterialIdentifier = l.MaterialId, Thickness = l.ThicknessM.ToString("R", CultureInfo.CurrentCulture) });
        profile.Bedrock.MaterialIdentifier = d.SoilProfile.Bedrock.MaterialId;
        profile.NextLayerNumber = d.SoilProfile.NextLayerNumber;
        var project = new ProjectState(profile) { Name = d.Metadata.Name, Description = d.Metadata.Description, NextCaseNumber = d.NextCaseNumber };
        foreach (var motion in d.GroundMotions)
        {
            var dataset = new GroundMotionDataset(motion.Id, motion.Name, motion.MotionFilePath);
            dataset.RestoreRepresentations(motion.Representations);
            dataset.SetExpectedRevision(motion.ExpectedRevisionId);
            dataset.MarkSaved();
            project.AddGroundMotion(dataset);
        }
        foreach (var c in d.AnalysisCases)
        {
            var analysisCase = new AnalysisCase(project, c.Name, ParseAnalysisType(c.AnalysisType), c.Id) { Boundary = ParseBoundary(c.Boundary) };
            analysisCase.RestoreGroundMotion(c.GroundMotionDatasetId, c.GroundMotionRepresentationId);
            var settings = c.LayerSettings.ToDictionary(s => s.LayerId, StringComparer.Ordinal);
            foreach (var setting in analysisCase.LayerSettings)
            {
                var saved = settings[setting.Layer.Identifier];
                setting.Model = ParseModel(saved.Model);
                setting.PressureDependent = saved.PressureDependent;
                setting.Sublayers = saved.Sublayers.ToString(CultureInfo.CurrentCulture);
            }
            project.Cases.Add(analysisCase);
        }
        foreach (var dataset in d.ExternalDatasets)
            project.ExternalDatasets.Add(new ExternalDatasetReference(dataset.Id, dataset.Kind, dataset.Location, dataset.Source));
        foreach (var dataset in d.GeotechnicalDatasets)
            project.GeotechnicalDatasets.Add(new GeotechnicalDataset(dataset.Id, dataset.Name, dataset.MaterialId));
        return project;
    }

    private static void Id(string? id, string kind)
    {
        if (string.IsNullOrWhiteSpace(id) || id != id.Trim() || id.Any(char.IsControl))
            throw new InvalidDataException($"Invalid {kind} identifier.");
    }
    private static void Text(string? text, string field)
    {
        if (string.IsNullOrWhiteSpace(text)) throw new InvalidDataException($"{field} must not be empty.");
    }
    private static bool Positive(double value) => double.IsFinite(value) && value > 0;
    private static void MaterialReference(string? id, Dictionary<string, MaterialDocument> materials, string owner)
    {
        Id(id, "material reference");
        if (!materials.ContainsKey(id!)) throw new InvalidDataException($"{owner} references unknown material '{id}'.");
    }
    private static string AnalysisTypeText(AnalysisType type) => type switch
    {
        AnalysisType.Deterministic => "deterministic", AnalysisType.MonteCarlo => "monteCarlo", AnalysisType.StochasticRvt => "stochasticRvt",
        AnalysisType.Stochastic => "stochastic", AnalysisType.Fuzzy => "fuzzy", AnalysisType.Possrel => "possrel",
        _ => throw new InvalidDataException("Invalid analysis type.")
    };
    private static AnalysisType ParseAnalysisType(string? type) => type switch
    {
        "deterministic" => AnalysisType.Deterministic, "monteCarlo" => AnalysisType.MonteCarlo, "stochasticRvt" => AnalysisType.StochasticRvt,
        "stochastic" => AnalysisType.Stochastic, "fuzzy" => AnalysisType.Fuzzy, "possrel" => AnalysisType.Possrel,
        _ => throw new InvalidDataException($"Unknown analysis type '{type}'.")
    };
    private static string BoundaryText(BedrockBoundary boundary) => boundary switch
    {
        BedrockBoundary.Elastic => "elastic", BedrockBoundary.Rigid => "rigid", _ => throw new InvalidDataException("Invalid bedrock boundary.")
    };
    private static BedrockBoundary ParseBoundary(string? boundary) => boundary switch
    {
        "elastic" => BedrockBoundary.Elastic, "rigid" => BedrockBoundary.Rigid, _ => throw new InvalidDataException($"Unknown bedrock boundary '{boundary}'.")
    };
    private static string ModelText(LayerAnalysisModel model) => model switch
    {
        LayerAnalysisModel.Linear => "linear", LayerAnalysisModel.EquivalentLinear => "equivalentLinear", _ => throw new InvalidDataException("Invalid layer model.")
    };
    private static LayerAnalysisModel ParseModel(string? model) => model switch
    {
        "linear" => LayerAnalysisModel.Linear, "equivalentLinear" => LayerAnalysisModel.EquivalentLinear, _ => throw new InvalidDataException($"Unknown layer model '{model}'.")
    };
}
