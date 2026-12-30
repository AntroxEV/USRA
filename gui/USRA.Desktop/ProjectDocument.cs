namespace USRA.Desktop;

// Persistence-only types: field names are the versioned JSON contract, not the runtime object graph.
internal sealed class ProjectDocument
{
    public required string Format { get; init; }
    public required int SchemaVersion { get; init; }
    public required ProjectMetadataDocument Metadata { get; init; }
    public required int NextCaseNumber { get; init; }
    public required List<MaterialDocument> Materials { get; init; }
    public required ProfileDocument SoilProfile { get; init; }
    public required List<AnalysisCaseDocument> AnalysisCases { get; init; }
    public List<ExternalDatasetDocument> ExternalDatasets { get; init; } = new();
    public List<GeotechnicalDatasetDocument> GeotechnicalDatasets { get; init; } = new();
    public List<GroundMotionDocument> GroundMotions { get; init; } = new();
}

internal sealed class GroundMotionDocument
{
    public required string Id { get; init; }
    public required string Name { get; init; }
    public required string MotionFilePath { get; set; }
    public string? ExpectedRevisionId { get; init; }
    public required List<GroundMotionRepresentation> Representations { get; init; }
}

internal sealed class ProjectMetadataDocument
{
    public required string Name { get; init; }
    public required string Description { get; init; }
}

internal sealed class MaterialDocument
{
    public required string Id { get; init; }
    public required string Name { get; init; }
    public required bool IsBuiltIn { get; init; }
    public required double DensityKgPerM3 { get; init; }
    public required double ReferenceVelocityMPerS { get; init; }
    public required double DampingRatio { get; init; }
    public required string Color { get; init; }
    public PressureVelocityDocument? PressureVelocity { get; init; }
    public string? ConstitutiveCurveId { get; init; }
}

internal sealed class PressureVelocityDocument
{
    public required double ReferencePressureKpa { get; init; }
    public required double Exponent { get; init; }
}

internal sealed class ProfileDocument
{
    public required int NextLayerNumber { get; init; }
    public required List<LayerDocument> Layers { get; init; }
    public required BedrockDocument Bedrock { get; init; }
}

internal sealed class LayerDocument
{
    public required string Id { get; init; }
    public required string MaterialId { get; init; }
    public required double ThicknessM { get; init; }
}

internal sealed class BedrockDocument
{
    public required string MaterialId { get; init; }
}

internal sealed class AnalysisCaseDocument
{
    public required string Id { get; init; }
    public required string Name { get; init; }
    public required string AnalysisType { get; init; }
    public required string Boundary { get; init; }
    public required List<LayerSettingsDocument> LayerSettings { get; init; }
    public string? GroundMotionDatasetId { get; init; }
    public string? GroundMotionRepresentationId { get; init; }
}

internal sealed class LayerSettingsDocument
{
    public required string LayerId { get; init; }
    public required string Model { get; init; }
    public required bool PressureDependent { get; init; }
    public required int Sublayers { get; init; }
}

internal sealed class ExternalDatasetDocument
{
    public required string Id { get; init; }
    public required string Kind { get; init; }
    public required string Location { get; init; }
    public string? Source { get; init; }
}

internal sealed class GeotechnicalDatasetDocument
{
    public required string Id { get; init; }
    public required string Name { get; init; }
    public string? MaterialId { get; init; }
}
