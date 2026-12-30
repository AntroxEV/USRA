using System.Globalization;

namespace USRA.Desktop;

internal static class GroundMotionDisplay
{
    public static string Kind(GroundMotionKind kind) => kind switch
    {
        GroundMotionKind.TimeHistory => "Acceleration time history",
        GroundMotionKind.PowerSpectralDensity => "Power spectral density (PSD)",
        GroundMotionKind.ResponseSpectrum => "Acceleration response spectrum",
        _ => throw new ArgumentOutOfRangeException(nameof(kind))
    };

    public static string Role(GroundMotionRole role) => role switch
    {
        GroundMotionRole.Authoritative => "Authoritative",
        GroundMotionRole.Derived => "Derived",
        GroundMotionRole.ExternalComparison => "External comparison",
        _ => throw new ArgumentOutOfRangeException(nameof(role))
    };

    public static string Summary(GroundMotionRepresentation representation) =>
        $"{Kind(representation.Kind)} — {Role(representation.Role)} — {representation.Validation}{(representation.IsOutdated ? ", outdated" : "")}";

    public static string Details(GroundMotionDataset dataset, GroundMotionRepresentation representation)
    {
        var root = representation;
        while (root.SourceRepresentationId is { } sourceId)
            root = dataset.Representations.First(r => r.Identifier == sourceId);
        var lines = new List<string>
        {
            Summary(representation),
            $"Representation ID: {representation.Identifier}",
            $"Current authority: {(dataset.Authoritative is { } source ? $"{Kind(source.Kind)} ({source.Identifier})" : "None")}",
            $"Derivation root: {(representation.Role == GroundMotionRole.Derived ? $"{Kind(root.Kind)} ({root.Identifier}, {Role(root.Role)})" : "Not applicable")}",
            $"Derived from: {representation.SourceRepresentationId ?? "Not applicable"}",
            $"External source: {representation.ExternalSource ?? "Not specified"}",
            $"Processing: {representation.ProcessingMetadata ?? "Not specified"}",
            $"Validation: {representation.Validation}{(representation.ValidationMessage is null ? "" : $" — {representation.ValidationMessage}")}",
            $"Derivation status: {(representation.IsOutdated ? "Outdated" : representation.Role == GroundMotionRole.Derived ? "Current" : "Not applicable")}" 
        };
        if (representation.DataMetadata is { } metadata)
        {
            lines.Add($"Units: {metadata.AbscissaUnit ?? "unknown"} / {metadata.OrdinateUnit ?? "unknown"}");
            lines.Add($"Samples: {metadata.SampleCount?.ToString(CultureInfo.CurrentCulture) ?? "unknown"}; realisations: {metadata.RealizationCount?.ToString(CultureInfo.CurrentCulture) ?? "unknown"}");
            if (metadata.SampleInterval is { } interval) lines.Add($"Sampling interval: {interval.ToString("G", CultureInfo.CurrentCulture)}");
            if (metadata.MinimumAbscissa is { } minimum) lines.Add($"Minimum axis value: {minimum.ToString("G", CultureInfo.CurrentCulture)}");
            if (metadata.MaximumAbscissa is { } maximum) lines.Add($"Maximum axis value: {maximum.ToString("G", CultureInfo.CurrentCulture)}");
            if (metadata.DampingRatio is { } damping) lines.Add($"Damping ratio: {damping.ToString("G", CultureInfo.CurrentCulture)}");
        }
        return string.Join(Environment.NewLine, lines);
    }
}
