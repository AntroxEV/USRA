using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Runtime.CompilerServices;

namespace USRA.Desktop;

public enum AnalysisType
{
    Deterministic,
    MonteCarlo,
    StochasticRvt,
    Stochastic,
    Fuzzy,
    Possrel
}

public sealed class AnalysisCase : INotifyPropertyChanged
{
    private readonly ProjectState project;
    private string name;
    private int? resultSoilProfileRevision;
    private int? resultGroundMotionRevision;
    private int groundMotionRevision;
    private string? groundMotionDatasetId;
    private string? groundMotionRepresentationId;
    private BedrockBoundary boundary = BedrockBoundary.Elastic;

    public AnalysisCase(ProjectState project, string name, AnalysisType analysisType)
        : this(project, name, analysisType, project.NextCaseIdentifier())
    {
    }

    internal AnalysisCase(ProjectState project, string name, AnalysisType analysisType, string identifier)
    {
        this.project = project;
        this.name = name;
        Identifier = identifier;
        AnalysisType = analysisType;
        SynchronizeLayers();
    }

    public string Identifier { get; }
    public string DisplayName => $"{Identifier}: {Name}";
    public SoilProfile SoilProfile => project.SoilProfile;
    public ObservableCollection<CaseLayerSettings> LayerSettings { get; } = new();
    public BedrockBoundary Boundary
    {
        get => boundary;
        set
        {
            if (!Enum.IsDefined(value)) throw new ArgumentOutOfRangeException(nameof(value));
            if (boundary == value) return;
            boundary = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(BedrockValidationMessage));
        }
    }
    public string BedrockValidationMessage => Boundary == BedrockBoundary.Elastic &&
        (SoilProfile.Bedrock.Material is not { } material || !SoilProfile.Materials.Contains(material) ||
         !double.IsFinite(material.ReferenceVelocity) || material.ReferenceVelocity <= 0 ||
         !double.IsFinite(material.Density) || material.Density <= 0 || !double.IsFinite(material.Damping) || material.Damping < 0)
        ? "Elastic boundary requires a valid physical bedrock material in Soil Profile." : string.Empty;

    public string Name
    {
        get => name;
        set
        {
            if (name == value) return;
            name = value;
            OnPropertyChanged();
            OnPropertyChanged(nameof(DisplayName));
        }
    }

    public AnalysisType AnalysisType { get; }

    public string AnalysisTypeName => AnalysisType switch
    {
        AnalysisType.Deterministic => "Deterministic",
        AnalysisType.MonteCarlo => "Monte Carlo",
        AnalysisType.StochasticRvt => "Stochastic / RVT",
        AnalysisType.Stochastic => "Stochastic",
        AnalysisType.Fuzzy => "Fuzzy",
        AnalysisType.Possrel => "POSSREL",
        _ => throw new InvalidOperationException("Unknown analysis type.")
    };

    public string? GroundMotionDatasetId => groundMotionDatasetId;
    public string? GroundMotionRepresentationId => groundMotionRepresentationId;
    public GroundMotionDataset? GroundMotionDataset => project.GroundMotions.FirstOrDefault(d => d.Identifier == groundMotionDatasetId);
    public GroundMotionRepresentation? GroundMotionRepresentation => GroundMotionDataset?.Representations.FirstOrDefault(r => r.Identifier == groundMotionRepresentationId);
    public int GroundMotionRevision => groundMotionRevision;

    public GroundMotionInputState GetGroundMotionState()
    {
        if (groundMotionDatasetId is null) return GroundMotionInputState.Unassigned;
        var dataset = GroundMotionDataset;
        if (dataset is null) return GroundMotionInputState.Missing;
        var state = dataset.IsModified ? GroundMotionInputState.Modified : GroundMotionInputState.None;
        state |= dataset.GetFileState(project.ProjectDirectory) switch
        {
            GroundMotionFileState.Missing => GroundMotionInputState.Missing,
            GroundMotionFileState.Unknown => GroundMotionInputState.Unknown,
            _ => GroundMotionInputState.None
        };
        var representation = GroundMotionRepresentation;
        if (representation is null) return state | GroundMotionInputState.Missing;
        if (representation.IsOutdated) state |= GroundMotionInputState.Outdated;
        state |= representation.Validation switch
        {
            GroundMotionValidationState.Invalid => GroundMotionInputState.Invalid,
            GroundMotionValidationState.Unknown => GroundMotionInputState.Unknown,
            _ => GroundMotionInputState.None
        };
        var compatibility = GroundMotionCompatibilityRules.GetCompatibility(AnalysisType, representation.Kind);
        if (representation.Role == GroundMotionRole.ExternalComparison || compatibility == GroundMotionCompatibility.Incompatible)
            state |= GroundMotionInputState.Incompatible;
        else if (compatibility == GroundMotionCompatibility.Unknown) state |= GroundMotionInputState.Unknown;
        return state;
    }

    public void SetGroundMotion(string? datasetId, string? representationId)
    {
        if ((datasetId is null) != (representationId is null)) throw new ArgumentException("Both ground motion references must be set or cleared.");
        if (datasetId is not null)
        {
            var dataset = project.GroundMotions.FirstOrDefault(d => d.Identifier == datasetId)
                ?? throw new ArgumentException("Unknown ground motion dataset.", nameof(datasetId));
            var representation = dataset.Representations.FirstOrDefault(r => r.Identifier == representationId)
                ?? throw new ArgumentException("Unknown ground motion representation.", nameof(representationId));
            if (representation.Role == GroundMotionRole.ExternalComparison ||
                GroundMotionCompatibilityRules.GetCompatibility(AnalysisType, representation.Kind) == GroundMotionCompatibility.Incompatible)
                throw new ArgumentException("Representation is not compatible with this case.", nameof(representationId));
        }
        if (groundMotionDatasetId == datasetId && groundMotionRepresentationId == representationId) return;
        groundMotionDatasetId = datasetId;
        groundMotionRepresentationId = representationId;
        OnPropertyChanged(nameof(GroundMotionDatasetId));
        OnPropertyChanged(nameof(GroundMotionRepresentationId));
        GroundMotionInputChanged();
    }

    internal void RestoreGroundMotion(string? datasetId, string? representationId)
    {
        groundMotionDatasetId = datasetId;
        groundMotionRepresentationId = representationId;
    }

    internal void OnGroundMotionChanged(GroundMotionDataset dataset, GroundMotionInputChangedEventArgs e)
    {
        if (groundMotionDatasetId != dataset.Identifier) return;
        OnPropertyChanged(nameof(GroundMotionDataset));
        OnPropertyChanged(nameof(GroundMotionRepresentation));
        if (e.All || (groundMotionRepresentationId is not null && e.Identifiers.Contains(groundMotionRepresentationId)))
            GroundMotionInputChanged();
    }

    private void GroundMotionInputChanged()
    {
        groundMotionRevision = checked(groundMotionRevision + 1);
        OnPropertyChanged(nameof(GroundMotionDataset));
        OnPropertyChanged(nameof(GroundMotionRepresentation));
        OnPropertyChanged(nameof(GroundMotionRevision));
        OnPropertyChanged(nameof(IsResultOutOfDate));
    }

    public int? ResultSoilProfileRevision => resultSoilProfileRevision;
    public int? ResultGroundMotionRevision => resultGroundMotionRevision;
    public bool IsResultOutOfDate => resultSoilProfileRevision.HasValue &&
        (resultSoilProfileRevision.Value != project.SoilProfileRevision || resultGroundMotionRevision != groundMotionRevision);

    // Capture both revisions at analysis start and supply them when the result completes.
    public void RecordResultSoilProfileRevision(int revision) => RecordResultRevisions(revision, groundMotionRevision);

    public void RecordResultRevisions(int soilRevision, int motionRevision)
    {
        if (soilRevision < 0 || soilRevision > project.SoilProfileRevision) throw new ArgumentOutOfRangeException(nameof(soilRevision));
        if (motionRevision < 0 || motionRevision > groundMotionRevision) throw new ArgumentOutOfRangeException(nameof(motionRevision));
        resultSoilProfileRevision = soilRevision;
        resultGroundMotionRevision = motionRevision;
        OnPropertyChanged(nameof(ResultSoilProfileRevision));
        OnPropertyChanged(nameof(ResultGroundMotionRevision));
        OnPropertyChanged(nameof(IsResultOutOfDate));
    }

    internal void OnSoilProfileChanged()
    {
        SynchronizeLayers();
        OnPropertyChanged(nameof(IsResultOutOfDate));
        OnPropertyChanged(nameof(BedrockValidationMessage));
    }

    internal void SynchronizeLayers()
    {
        foreach (var setting in LayerSettings.ToArray())
            if (!SoilProfile.Layers.Any(layer => layer.Identifier == setting.Layer.Identifier))
            {
                setting.PropertyChanged -= SettingChanged;
                LayerSettings.Remove(setting);
            }
        for (int i = 0; i < SoilProfile.Layers.Count; i++)
        {
            var layer = SoilProfile.Layers[i];
            var setting = LayerSettings.FirstOrDefault(s => s.Layer.Identifier == layer.Identifier);
            if (setting is null)
            {
                setting = new CaseLayerSettings(layer);
                setting.PropertyChanged += SettingChanged;
                LayerSettings.Insert(i, setting);
            }
            else
            {
                setting.UpdateLayer(layer);
                int current = LayerSettings.IndexOf(setting);
                if (current != i) LayerSettings.Move(current, i);
            }
        }
        OnPropertyChanged(nameof(LayerSettings));
    }

    private void SettingChanged(object? sender, PropertyChangedEventArgs e) => OnPropertyChanged(nameof(LayerSettings));
    public event PropertyChangedEventHandler? PropertyChanged;

    private void OnPropertyChanged([CallerMemberName] string? propertyName = null) =>
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(propertyName));
}

public sealed class ProjectState : INotifyPropertyChanged
{
    private int nextCaseId = 1;
    private string name = string.Empty;
    private string description = string.Empty;
    private readonly HashSet<AnalysisCase> observedCases = new();
    private readonly ObservableCollection<GroundMotionDataset> groundMotions = new();
    public ProjectState() : this(new SoilProfile()) { }

    internal ProjectState(SoilProfile soilProfile)
    {
        SoilProfile = soilProfile;
        GroundMotions = new ReadOnlyObservableCollection<GroundMotionDataset>(groundMotions);
        SoilProfile.PhysicalChanged += (_, _) => SoilProfileChanged();
        Cases.CollectionChanged += CasesChanged;
    }
    public string Name
    {
        get => name;
        set { if (name != value) { name = value; PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(Name))); } }
    }
    public string Description
    {
        get => description;
        set { if (description != value) { description = value; PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(Description))); } }
    }
    public ObservableCollection<AnalysisCase> Cases { get; } = new();
    public ObservableCollection<GeotechnicalDataset> GeotechnicalDatasets { get; } = new();
    public ObservableCollection<ExternalDatasetReference> ExternalDatasets { get; } = new();
    public ReadOnlyObservableCollection<GroundMotionDataset> GroundMotions { get; }
    public SoilProfile SoilProfile { get; }
    public int SoilProfileRevision { get; private set; }
    private string? projectDirectory;
    public string? ProjectDirectory
    {
        get => projectDirectory;
        internal set
        {
            if (projectDirectory == value) return;
            projectDirectory = value;
            PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(ProjectDirectory)));
        }
    }

    public void AddGroundMotion(GroundMotionDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (groundMotions.Any(d => d.Identifier == dataset.Identifier)) throw new InvalidOperationException("Duplicate ground motion dataset identifier.");
        dataset.Attach(this);
        dataset.InputChanged += GroundMotionInputChanged;
        groundMotions.Add(dataset);
    }
    public void RemoveGroundMotion(GroundMotionDataset dataset)
    {
        if (!groundMotions.Contains(dataset)) throw new InvalidOperationException("Ground motion dataset is not in this project.");
        if (Cases.Any(c => c.GroundMotionDatasetId == dataset.Identifier)) throw new InvalidOperationException("Clear case assignments before removing this ground motion dataset.");
        dataset.InputChanged -= GroundMotionInputChanged;
        dataset.Detach(this);
        groundMotions.Remove(dataset);
    }
    private void GroundMotionInputChanged(object? sender, GroundMotionInputChangedEventArgs e)
    {
        if (sender is not GroundMotionDataset dataset) return;
        foreach (var analysisCase in Cases) analysisCase.OnGroundMotionChanged(dataset, e);
        VisualizationChanged?.Invoke(this, EventArgs.Empty);
    }
    internal int NextCaseNumber { get => nextCaseId; set => nextCaseId = value; }
    internal string NextCaseIdentifier()
    {
        string identifier;
        do { identifier = $"Case {nextCaseId}"; nextCaseId = checked(nextCaseId + 1); }
        while (Cases.Any(item => item.Identifier == identifier));
        return identifier;
    }
    public event EventHandler? VisualizationChanged;

    private void CasesChanged(object? sender, System.Collections.Specialized.NotifyCollectionChangedEventArgs e)
    {
        foreach (var removed in observedCases.Except(Cases).ToArray())
        {
            removed.PropertyChanged -= CaseChanged;
            observedCases.Remove(removed);
        }
        foreach (var added in Cases)
            if (observedCases.Add(added))
            {
                added.SynchronizeLayers();
                added.PropertyChanged += CaseChanged;
            }
        VisualizationChanged?.Invoke(this, EventArgs.Empty);
    }
    private void CaseChanged(object? sender, PropertyChangedEventArgs e) => VisualizationChanged?.Invoke(this, EventArgs.Empty);

    public void SoilProfileChanged()
    {
        SoilProfileRevision = checked(SoilProfileRevision + 1);
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(SoilProfileRevision)));
        foreach (AnalysisCase analysisCase in Cases)
            analysisCase.OnSoilProfileChanged();
        VisualizationChanged?.Invoke(this, EventArgs.Empty);
    }

    public event PropertyChangedEventHandler? PropertyChanged;
}
