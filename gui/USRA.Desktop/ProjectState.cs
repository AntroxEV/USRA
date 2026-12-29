using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Runtime.CompilerServices;

namespace USRA.Desktop;

public enum AnalysisType
{
    Deterministic,
    MonteCarlo,
    StochasticRvt
}

public sealed class AnalysisCase : INotifyPropertyChanged
{
    private readonly ProjectState project;
    private string name;
    private int? resultSoilProfileRevision;
    private BedrockBoundary boundary = BedrockBoundary.Elastic;

    public AnalysisCase(ProjectState project, string name, AnalysisType analysisType)
    {
        this.project = project;
        this.name = name;
        Identifier = project.NextCaseIdentifier();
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
        _ => throw new InvalidOperationException("Unknown analysis type.")
    };

    public int? ResultSoilProfileRevision => resultSoilProfileRevision;
    public bool IsResultOutOfDate => resultSoilProfileRevision.HasValue &&
                                     resultSoilProfileRevision.Value != project.SoilProfileRevision;

    // Called when a future analysis completes using the revision captured at its start.
    public void RecordResultSoilProfileRevision(int revision)
    {
        if (revision < 0 || revision > project.SoilProfileRevision)
            throw new ArgumentOutOfRangeException(nameof(revision));

        resultSoilProfileRevision = revision;
        OnPropertyChanged(nameof(ResultSoilProfileRevision));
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
    private readonly HashSet<AnalysisCase> observedCases = new();
    public ProjectState()
    {
        SoilProfile.PhysicalChanged += (_, _) => SoilProfileChanged();
        Cases.CollectionChanged += CasesChanged;
    }
    public ObservableCollection<AnalysisCase> Cases { get; } = new();
    public ObservableCollection<GeotechnicalDataset> GeotechnicalDatasets { get; } = new();
    public SoilProfile SoilProfile { get; } = new();
    public int SoilProfileRevision { get; private set; }
    internal string NextCaseIdentifier() => $"Case {nextCaseId++}";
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
