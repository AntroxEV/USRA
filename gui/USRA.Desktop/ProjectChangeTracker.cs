using System.Collections.Specialized;
using System.ComponentModel;

namespace USRA.Desktop;

internal sealed class ProjectChangeTracker : IDisposable
{
    private readonly ProjectState project;
    private readonly HashSet<SoilMaterial> materials = new();
    private readonly HashSet<AnalysisCase> cases = new();
    private readonly HashSet<CaseLayerSettings> settings = new();
    private readonly HashSet<GroundMotionDataset> groundMotions = new();

    public ProjectChangeTracker(ProjectState project)
    {
        this.project = project;
        project.PropertyChanged += ProjectChanged;
        project.SoilProfile.PhysicalChanged += Changed;
        project.SoilProfile.Materials.CollectionChanged += MaterialsChanged;
        project.Cases.CollectionChanged += CasesChanged;
        project.ExternalDatasets.CollectionChanged += CollectionChanged;
        project.GeotechnicalDatasets.CollectionChanged += CollectionChanged;
        ((INotifyCollectionChanged)project.GroundMotions).CollectionChanged += GroundMotionsChanged;
        UpdateMaterials();
        UpdateCases();
        UpdateGroundMotions();
    }

    public bool IsDirty { get; private set; }
    public event EventHandler? DirtyChanged;

    public void MarkSaved()
    {
        if (!IsDirty) return;
        IsDirty = false;
        DirtyChanged?.Invoke(this, EventArgs.Empty);
    }

    private void MarkDirty()
    {
        if (IsDirty) return;
        IsDirty = true;
        DirtyChanged?.Invoke(this, EventArgs.Empty);
    }

    private void ProjectChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(ProjectState.Name) or nameof(ProjectState.Description)) MarkDirty();
    }

    private void Changed(object? sender, EventArgs e) => MarkDirty();
    private void CollectionChanged(object? sender, NotifyCollectionChangedEventArgs e) => MarkDirty();
    private void MaterialsChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        UpdateMaterials();
        MarkDirty();
    }
    private void CasesChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        UpdateCases();
        MarkDirty();
    }
    private void MaterialChanged(object? sender, PropertyChangedEventArgs e) => MarkDirty();
    private void CaseChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(AnalysisCase.Name) or nameof(AnalysisCase.Boundary) or
            nameof(AnalysisCase.GroundMotionDatasetId) or nameof(AnalysisCase.GroundMotionRepresentationId)) MarkDirty();
    }
    private void GroundMotionsChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        UpdateGroundMotions();
        MarkDirty();
    }
    private void GroundMotionChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(GroundMotionDataset.Name) or nameof(GroundMotionDataset.MotionFilePath) or nameof(GroundMotionDataset.Representations) or nameof(GroundMotionDataset.ExpectedRevisionId)) MarkDirty();
    }
    private void SettingsChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        UpdateSettings();
        MarkDirty();
    }
    private void SettingChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(CaseLayerSettings.Model) or nameof(CaseLayerSettings.PressureDependent) or nameof(CaseLayerSettings.Sublayers))
            MarkDirty();
    }

    private void UpdateGroundMotions()
    {
        foreach (var removed in groundMotions.Except(project.GroundMotions).ToArray())
        {
            removed.PropertyChanged -= GroundMotionChanged;
            groundMotions.Remove(removed);
        }
        foreach (var dataset in project.GroundMotions)
            if (groundMotions.Add(dataset)) dataset.PropertyChanged += GroundMotionChanged;
    }
    private void UpdateMaterials()
    {
        foreach (var removed in materials.Except(project.SoilProfile.Materials).ToArray())
        {
            removed.PropertyChanged -= MaterialChanged;
            materials.Remove(removed);
        }
        foreach (var material in project.SoilProfile.Materials)
            if (materials.Add(material)) material.PropertyChanged += MaterialChanged;
    }
    private void UpdateCases()
    {
        foreach (var removed in cases.Except(project.Cases).ToArray())
        {
            removed.PropertyChanged -= CaseChanged;
            removed.LayerSettings.CollectionChanged -= SettingsChanged;
            cases.Remove(removed);
        }
        foreach (var analysisCase in project.Cases)
            if (cases.Add(analysisCase))
            {
                analysisCase.PropertyChanged += CaseChanged;
                analysisCase.LayerSettings.CollectionChanged += SettingsChanged;
            }
        UpdateSettings();
    }
    private void UpdateSettings()
    {
        var current = cases.SelectMany(analysisCase => analysisCase.LayerSettings).ToHashSet();
        foreach (var removed in settings.Except(current).ToArray())
        {
            removed.PropertyChanged -= SettingChanged;
            settings.Remove(removed);
        }
        foreach (var setting in current)
            if (settings.Add(setting)) setting.PropertyChanged += SettingChanged;
    }

    public void Dispose()
    {
        project.PropertyChanged -= ProjectChanged;
        project.SoilProfile.PhysicalChanged -= Changed;
        project.SoilProfile.Materials.CollectionChanged -= MaterialsChanged;
        project.Cases.CollectionChanged -= CasesChanged;
        project.ExternalDatasets.CollectionChanged -= CollectionChanged;
        project.GeotechnicalDatasets.CollectionChanged -= CollectionChanged;
        ((INotifyCollectionChanged)project.GroundMotions).CollectionChanged -= GroundMotionsChanged;
        foreach (var dataset in groundMotions) dataset.PropertyChanged -= GroundMotionChanged;
        foreach (var material in materials) material.PropertyChanged -= MaterialChanged;
        foreach (var analysisCase in cases)
        {
            analysisCase.PropertyChanged -= CaseChanged;
            analysisCase.LayerSettings.CollectionChanged -= SettingsChanged;
        }
        foreach (var setting in settings) setting.PropertyChanged -= SettingChanged;
        materials.Clear();
        cases.Clear();
        settings.Clear();
        groundMotions.Clear();
    }
}
