using System.Collections.ObjectModel;
using System.ComponentModel;
using System.IO;
using System.Text.Json.Serialization;

namespace USRA.Desktop;

public enum GroundMotionKind { TimeHistory, PowerSpectralDensity, ResponseSpectrum }
public enum GroundMotionRole { Authoritative, Derived, ExternalComparison }
public enum GroundMotionValidationState { Unknown, Valid, Invalid }
public enum GroundMotionFileState { Unknown, Missing, Present }
public enum GroundMotionCompatibility { Compatible, Incompatible, Unknown }

[Flags]
public enum GroundMotionInputState
{
    None = 0, Unassigned = 1, Modified = 2, Outdated = 4, Missing = 8,
    Invalid = 16, Unknown = 32, Incompatible = 64
}

public sealed record GroundMotionDataMetadata(
    string? AbscissaUnit = null,
    string? OrdinateUnit = null,
    int? SampleCount = null,
    int? RealizationCount = null,
    double? SampleInterval = null,
    double? MinimumAbscissa = null,
    double? MaximumAbscissa = null,
    double? DampingRatio = null);

public sealed record GroundMotionRepresentation(
    [property: JsonRequired] string Identifier,
    [property: JsonRequired] GroundMotionKind Kind,
    [property: JsonRequired] GroundMotionRole Role,
    string? SourceRepresentationId = null,
    string? ExternalSource = null,
    string? ProcessingMetadata = null,
    GroundMotionValidationState Validation = GroundMotionValidationState.Unknown,
    string? ValidationMessage = null,
    bool IsOutdated = false,
    GroundMotionDataMetadata? DataMetadata = null);

public static class GroundMotionCompatibilityRules
{
    public static GroundMotionCompatibility GetCompatibility(AnalysisType analysis, GroundMotionKind kind)
    {
        if (!Enum.IsDefined(analysis)) throw new ArgumentOutOfRangeException(nameof(analysis));
        if (!Enum.IsDefined(kind)) throw new ArgumentOutOfRangeException(nameof(kind));
        if (kind == GroundMotionKind.ResponseSpectrum) return GroundMotionCompatibility.Incompatible;
        return analysis switch
        {
            AnalysisType.Deterministic or AnalysisType.MonteCarlo => kind == GroundMotionKind.TimeHistory
                ? GroundMotionCompatibility.Compatible : GroundMotionCompatibility.Incompatible,
            AnalysisType.Stochastic or AnalysisType.Fuzzy or AnalysisType.Possrel => GroundMotionCompatibility.Compatible,
            AnalysisType.StochasticRvt => GroundMotionCompatibility.Unknown,
            _ => throw new ArgumentOutOfRangeException(nameof(analysis))
        };
    }
}

public sealed class GroundMotionDataset : INotifyPropertyChanged
{
    private string name;
    private string motionFilePath;
    private string? expectedRevisionId;
    private readonly ObservableCollection<GroundMotionRepresentation> representations = new();
    private bool isModified = true;
    private ProjectState? owner;

    public GroundMotionDataset(string identifier, string name, string motionFilePath)
    {
        ValidateIdentifier(identifier, "dataset");
        ValidateName(name);
        ValidatePath(motionFilePath);
        Identifier = identifier;
        this.name = name;
        this.motionFilePath = motionFilePath;
        Representations = new ReadOnlyObservableCollection<GroundMotionRepresentation>(representations);
    }

    public string Identifier { get; }
    public string Name
    {
        get => name;
        set { ValidateName(value); if (name == value) return; name = value; MarkChanged(nameof(Name)); }
    }
    public string MotionFilePath
    {
        get => motionFilePath;
        set
        {
            ValidatePath(value);
            if (motionFilePath == value) return;
            motionFilePath = value;
            expectedRevisionId = null;
            OnPropertyChanged(nameof(ExpectedRevisionId));
            var updated = representations.Select(r => r with
            {
                Validation = GroundMotionValidationState.Unknown,
                ValidationMessage = null,
                IsOutdated = r.Role == GroundMotionRole.Derived
            }).ToArray();
            ReplaceRepresentations(updated);
            MarkChanged(nameof(MotionFilePath));
            OnPropertyChanged(nameof(Representations));
            OnPropertyChanged(nameof(Authoritative));
            InputChanged?.Invoke(this, new GroundMotionInputChangedEventArgs(true, Array.Empty<string>()));
        }
    }
    public ReadOnlyObservableCollection<GroundMotionRepresentation> Representations { get; }
    public GroundMotionRepresentation? Authoritative => representations.FirstOrDefault(r => r.Role == GroundMotionRole.Authoritative);
    public bool IsComplete => Authoritative is not null;
    public bool IsModified => isModified;
    public string? ExpectedRevisionId => expectedRevisionId;
    public event PropertyChangedEventHandler? PropertyChanged;
    internal event EventHandler<GroundMotionInputChangedEventArgs>? InputChanged;

    public GroundMotionFileState GetFileState(string? projectDirectory)
    {
        if (projectDirectory is null) return GroundMotionFileState.Unknown;
        return File.Exists(Path.GetFullPath(motionFilePath, projectDirectory)) ? GroundMotionFileState.Present : GroundMotionFileState.Missing;
    }

    public void SetRepresentations(IEnumerable<GroundMotionRepresentation> items)
    {
        ArgumentNullException.ThrowIfNull(items);
        var next = items.ToList();
        ValidateRepresentations(next, checkConsistency: false);
        var old = representations.ToDictionary(r => r.Identifier, StringComparer.Ordinal);
        var updated = next.ToDictionary(r => r.Identifier, StringComparer.Ordinal);
        var changed = old.Keys.Union(updated.Keys, StringComparer.Ordinal)
            .Where(id => !old.TryGetValue(id, out var before) || !updated.TryGetValue(id, out var after) || before != after)
            .ToHashSet(StringComparer.Ordinal);
        if (changed.Count == 0 && representations.Select(r => r.Identifier).SequenceEqual(next.Select(r => r.Identifier))) return;
        string? previousAuthority = Authoritative?.Identifier;
        string? newAuthority = next.FirstOrDefault(r => r.Role == GroundMotionRole.Authoritative)?.Identifier;
        bool authorityChanged = previousAuthority != newAuthority || (previousAuthority is not null && changed.Contains(previousAuthority));
        var staleSources = changed.Where(old.ContainsKey).ToHashSet(StringComparer.Ordinal);
        if (authorityChanged)
            foreach (var rep in next.Where(r => r.Role == GroundMotionRole.Derived && old.ContainsKey(r.Identifier)))
                staleSources.Add(rep.SourceRepresentationId!);
        bool progress;
        do
        {
            progress = false;
            for (int i = 0; i < next.Count; i++)
            {
                var rep = next[i];
                if (rep.Role != GroundMotionRole.Derived || !staleSources.Contains(rep.SourceRepresentationId!)) continue;
                if (!rep.IsOutdated) next[i] = rep with { IsOutdated = true };
                changed.Add(rep.Identifier);
                if (staleSources.Add(rep.Identifier)) progress = true;
            }
        } while (progress);
        ValidateRepresentations(next);
        ReplaceRepresentations(next);
        MarkChanged(nameof(Representations));
        OnPropertyChanged(nameof(Authoritative));
        OnPropertyChanged(nameof(IsComplete));
        var affected = changed.Where(id =>
            (old.TryGetValue(id, out var before) && before.Role != GroundMotionRole.ExternalComparison) ||
            (updated.TryGetValue(id, out var after) && after.Role != GroundMotionRole.ExternalComparison)).ToArray();
        if (authorityChanged || affected.Length != 0)
            InputChanged?.Invoke(this, new GroundMotionInputChangedEventArgs(authorityChanged, affected));
    }

    public void NotifyRepresentationModified(string identifier)
    {
        var item = representations.FirstOrDefault(r => r.Identifier == identifier)
            ?? throw new ArgumentException("Unknown representation.", nameof(identifier));
        var next = representations.ToList();
        int index = next.FindIndex(r => r.Identifier == identifier);
        next[index] = item with { Validation = GroundMotionValidationState.Unknown, ValidationMessage = null };
        var affected = new HashSet<string>(StringComparer.Ordinal) { identifier };
        bool progress;
        do
        {
            progress = false;
            for (int i = 0; i < next.Count; i++)
            {
                var rep = next[i];
                if (rep.Role != GroundMotionRole.Derived || !affected.Contains(rep.SourceRepresentationId!)) continue;
                if (!rep.IsOutdated) next[i] = rep with { IsOutdated = true };
                if (affected.Add(rep.Identifier)) progress = true;
            }
        } while (progress);
        ReplaceRepresentations(next);
        MarkChanged(nameof(Representations));
        if (item.Role == GroundMotionRole.Authoritative) OnPropertyChanged(nameof(Authoritative));
        if (item.Role != GroundMotionRole.ExternalComparison || affected.Count > 1)
            InputChanged?.Invoke(this, new GroundMotionInputChangedEventArgs(item.Role == GroundMotionRole.Authoritative, affected.ToArray()));
    }

    internal void RestoreRepresentations(IEnumerable<GroundMotionRepresentation> items)
    {
        var restored = items.ToList();
        ValidateRepresentations(restored);
        ReplaceRepresentations(restored);
    }
    internal void Attach(ProjectState project)
    {
        if (owner is not null) throw new InvalidOperationException("Ground motion dataset already belongs to a project.");
        owner = project;
    }
    internal void Detach(ProjectState project)
    {
        if (!ReferenceEquals(owner, project)) throw new InvalidOperationException("Ground motion dataset belongs to another project.");
        owner = null;
    }
    internal void MarkSaved() { if (!isModified) return; isModified = false; OnPropertyChanged(nameof(IsModified)); }
    internal void RebasePath(string path)
    {
        if (motionFilePath == path) return;
        motionFilePath = path;
        OnPropertyChanged(nameof(MotionFilePath));
    }
    internal void SetExpectedRevision(string? revision)
    {
        if (revision is not null) ValidateIdentifier(revision, "revision");
        if (expectedRevisionId == revision) return;
        expectedRevisionId = revision;
        MarkChanged(nameof(ExpectedRevisionId));
    }
    private void ReplaceRepresentations(IEnumerable<GroundMotionRepresentation> items)
    {
        representations.Clear();
        foreach (var item in items) representations.Add(item);
    }
    private void MarkChanged(string property)
    {
        isModified = true;
        OnPropertyChanged(property);
        OnPropertyChanged(nameof(IsModified));
    }
    private void OnPropertyChanged(string name) => PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(name));

    internal static void ValidateIdentifier(string? value, string description)
    {
        if (string.IsNullOrWhiteSpace(value) || value != value.Trim() || value.Any(char.IsControl))
            throw new InvalidDataException($"Invalid ground motion {description} identifier.");
    }
    private static void ValidateName(string? value)
    {
        if (string.IsNullOrWhiteSpace(value)) throw new InvalidDataException("Ground motion dataset name is required.");
    }
    internal static void ValidatePath(string? path)
    {
        if (string.IsNullOrWhiteSpace(path) || Path.IsPathRooted(path) || !string.Equals(Path.GetExtension(path), ".mot", StringComparison.OrdinalIgnoreCase))
            throw new InvalidDataException("Ground motion file must be a relative .mot path.");
    }
    internal static void ValidateRepresentations(IReadOnlyCollection<GroundMotionRepresentation> items, bool checkConsistency = true)
    {
        if (items.Count > 0 && items.Count(r => r is not null && r.Role == GroundMotionRole.Authoritative) != 1)
            throw new InvalidDataException("A populated ground motion dataset must have exactly one authoritative representation.");
        var byId = new Dictionary<string, GroundMotionRepresentation>(StringComparer.Ordinal);
        foreach (var rep in items)
        {
            if (rep is null) throw new InvalidDataException("Ground motion representation must not be null.");
            ValidateIdentifier(rep.Identifier, "representation");
            if (!byId.TryAdd(rep.Identifier, rep)) throw new InvalidDataException("Duplicate ground motion representation identifier.");
            if (!Enum.IsDefined(rep.Kind) || !Enum.IsDefined(rep.Role) || !Enum.IsDefined(rep.Validation))
                throw new InvalidDataException("Invalid ground motion representation metadata.");
            if (rep.Role == GroundMotionRole.Derived)
            {
                ValidateIdentifier(rep.SourceRepresentationId, "source representation");
                if (string.IsNullOrWhiteSpace(rep.ProcessingMetadata)) throw new InvalidDataException("Derived representations require processing metadata.");
            }
            else if (rep.SourceRepresentationId is not null || rep.IsOutdated)
                throw new InvalidDataException("Only derived representations may have a source or be outdated.");
            if (rep.Validation == GroundMotionValidationState.Invalid && string.IsNullOrWhiteSpace(rep.ValidationMessage))
                throw new InvalidDataException("Invalid representations require a validation message.");
            ValidateMetadata(rep);
        }
        foreach (var rep in items.Where(r => r.Role == GroundMotionRole.Derived))
        {
            var visited = new HashSet<string>(StringComparer.Ordinal) { rep.Identifier };
            var cursor = rep;
            while (cursor.SourceRepresentationId is { } source)
            {
                if (!visited.Add(source) || !byId.TryGetValue(source, out cursor!))
                    throw new InvalidDataException("Ground motion derivation has a cycle or missing source.");
                if (checkConsistency && !rep.IsOutdated && (cursor.Role == GroundMotionRole.ExternalComparison || cursor.IsOutdated))
                    throw new InvalidDataException("A current derived representation cannot depend on an outdated or comparison source.");
            }
        }
    }
    private static void ValidateMetadata(GroundMotionRepresentation rep)
    {
        var m = rep.DataMetadata;
        if (rep.Kind == GroundMotionKind.ResponseSpectrum && rep.Validation == GroundMotionValidationState.Valid && m?.DampingRatio is null)
            throw new InvalidDataException("A validated response spectrum requires a damping ratio.");
        if (m is null) return;
        if (m.SampleCount is < 2 || m.RealizationCount is < 1 ||
            (m.SampleInterval.HasValue && (!double.IsFinite(m.SampleInterval.Value) || m.SampleInterval <= 0)) ||
            (m.MinimumAbscissa.HasValue && !double.IsFinite(m.MinimumAbscissa.Value)) ||
            (m.MaximumAbscissa.HasValue && !double.IsFinite(m.MaximumAbscissa.Value)) ||
            (m.MinimumAbscissa.HasValue && m.MaximumAbscissa.HasValue && m.MinimumAbscissa >= m.MaximumAbscissa) ||
            (rep.Kind != GroundMotionKind.TimeHistory && (m.MinimumAbscissa < 0 || m.MaximumAbscissa < 0)) ||
            (m.DampingRatio.HasValue && (!double.IsFinite(m.DampingRatio.Value) || m.DampingRatio < 0 || m.DampingRatio > 1)) ||
            (m.DampingRatio.HasValue && rep.Kind != GroundMotionKind.ResponseSpectrum))
            throw new InvalidDataException("Invalid ground motion numerical metadata.");
    }
}

internal sealed class GroundMotionInputChangedEventArgs(bool all, IReadOnlyCollection<string> identifiers) : EventArgs
{
    public bool All { get; } = all;
    public IReadOnlyCollection<string> Identifiers { get; } = identifiers;
}
