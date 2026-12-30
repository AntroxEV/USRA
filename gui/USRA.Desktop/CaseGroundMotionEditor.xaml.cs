using System.Collections.Specialized;
using System.ComponentModel;
using System.IO;
using System.Windows;
using System.Windows.Controls;

namespace USRA.Desktop;

public partial class CaseGroundMotionEditor : UserControl
{
    public static readonly DependencyProperty ProjectProperty = DependencyProperty.Register(nameof(Project), typeof(ProjectState),
        typeof(CaseGroundMotionEditor), new PropertyMetadata(null, ProjectChanged));
    private readonly HashSet<GroundMotionDataset> observed = new();
    private AnalysisCase? analysisCase;
    private bool updating;
    public ProjectState? Project { get => (ProjectState?)GetValue(ProjectProperty); set => SetValue(ProjectProperty, value); }
    public event EventHandler? OpenLibraryRequested;

    public CaseGroundMotionEditor()
    {
        InitializeComponent();
        DataContextChanged += (_, e) =>
        {
            if (analysisCase is not null) analysisCase.PropertyChanged -= CaseChanged;
            analysisCase = e.NewValue as AnalysisCase;
            if (analysisCase is not null) analysisCase.PropertyChanged += CaseChanged;
            Refresh(resetChoices: true);
        };
        Refresh(resetChoices: true);
    }
    private static void ProjectChanged(DependencyObject d, DependencyPropertyChangedEventArgs e)
    {
        var editor = (CaseGroundMotionEditor)d;
        if (e.OldValue is ProjectState oldProject)
        {
            ((INotifyCollectionChanged)oldProject.GroundMotions).CollectionChanged -= editor.DatasetsChanged;
            oldProject.PropertyChanged -= editor.ProjectPropertyChanged;
        }
        foreach (var dataset in editor.observed) dataset.PropertyChanged -= editor.DatasetChanged;
        editor.observed.Clear();
        if (e.NewValue is ProjectState newProject)
        {
            ((INotifyCollectionChanged)newProject.GroundMotions).CollectionChanged += editor.DatasetsChanged;
            newProject.PropertyChanged += editor.ProjectPropertyChanged;
        }
        editor.UpdateSubscriptions();
        editor.Refresh(resetChoices: true);
    }
    private void DatasetsChanged(object? sender, NotifyCollectionChangedEventArgs e) { UpdateSubscriptions(); Refresh(false); }
    private void DatasetChanged(object? sender, PropertyChangedEventArgs e) => Refresh(false);
    private void ProjectPropertyChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(ProjectState.ProjectDirectory)) Refresh(false);
    }
    private void CaseChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(AnalysisCase.GroundMotionDatasetId) or nameof(AnalysisCase.GroundMotionRepresentationId) or nameof(AnalysisCase.Name) or nameof(AnalysisCase.GroundMotionRepresentation))
            Refresh(e.PropertyName is nameof(AnalysisCase.GroundMotionDatasetId) or nameof(AnalysisCase.GroundMotionRepresentationId));
    }
    private void UpdateSubscriptions()
    {
        var current = Project?.GroundMotions.ToHashSet() ?? new HashSet<GroundMotionDataset>();
        foreach (var removed in observed.Except(current).ToArray()) { removed.PropertyChanged -= DatasetChanged; observed.Remove(removed); }
        foreach (var dataset in current) if (observed.Add(dataset)) dataset.PropertyChanged += DatasetChanged;
    }
    private void Refresh(bool resetChoices)
    {
        if (DatasetBox is null || RepresentationBox is null || CaseText is null) return;
        string? selectedDataset = resetChoices ? analysisCase?.GroundMotionDatasetId : (DatasetBox.SelectedItem as GroundMotionDataset)?.Identifier;
        string? selectedRep = resetChoices ? analysisCase?.GroundMotionRepresentationId : (RepresentationBox.SelectedItem as ComboBoxItem)?.Tag as string;
        updating = true;
        DatasetBox.ItemsSource = Project?.GroundMotions;
        DatasetBox.SelectedItem = Project?.GroundMotions.FirstOrDefault(d => d.Identifier == selectedDataset);
        FillRepresentations(selectedRep);
        updating = false;
        CaseText.Text = analysisCase is null ? "Select an analysis case." : $"Settings for {analysisCase.DisplayName} ({analysisCase.AnalysisTypeName})";
        CompatibilityText.Text = analysisCase?.AnalysisType switch
        {
            AnalysisType.Deterministic or AnalysisType.MonteCarlo => "Compatible input: acceleration time history. Response spectra and PSDs are not case inputs for this method.",
            AnalysisType.Stochastic or AnalysisType.Fuzzy or AnalysisType.Possrel => "Compatible inputs: acceleration time history and PSD. Ground motion itself is not fuzzified.",
            AnalysisType.StochasticRvt => "Compatibility for the legacy Stochastic / RVT method is unconfirmed; available inputs are labelled accordingly.",
            _ => "Select an analysis case to see input compatibility."
        };
        var current = analysisCase?.GroundMotionDataset;
        var rep = analysisCase?.GroundMotionRepresentation;
        CurrentText.Text = analysisCase is null ? "No case selected." : analysisCase.GroundMotionDatasetId is null ? "No dataset assigned to this case." :
            $"Dataset: {current?.Name ?? analysisCase.GroundMotionDatasetId}\nRepresentation: {(rep is null ? $"Missing ({analysisCase.GroundMotionRepresentationId})" : GroundMotionDisplay.Summary(rep))}\nInput state: {analysisCase.GetGroundMotionState()}";
        ClearButton.IsEnabled = analysisCase?.GroundMotionDatasetId is not null;
        RefreshSelection();
    }
    private void FillRepresentations(string? selectedId)
    {
        RepresentationBox.Items.Clear();
        if (analysisCase is not null && DatasetBox.SelectedItem is GroundMotionDataset dataset)
            foreach (var rep in dataset.Representations.Where(r => r.Role != GroundMotionRole.ExternalComparison &&
                GroundMotionCompatibilityRules.GetCompatibility(analysisCase.AnalysisType, r.Kind) != GroundMotionCompatibility.Incompatible))
            {
                var compatibility = GroundMotionCompatibilityRules.GetCompatibility(analysisCase.AnalysisType, rep.Kind);
                RepresentationBox.Items.Add(new ComboBoxItem { Content = GroundMotionDisplay.Summary(rep) +
                    (compatibility == GroundMotionCompatibility.Unknown ? " — compatibility unconfirmed" : ""), Tag = rep.Identifier });
            }
        RepresentationBox.SelectedItem = RepresentationBox.Items.OfType<ComboBoxItem>().FirstOrDefault(i => Equals(i.Tag, selectedId));
    }
    private void Dataset_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (updating || RepresentationBox is null) return;
        updating = true;
        FillRepresentations(null);
        updating = false;
        RefreshSelection();
    }
    private void Representation_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (!updating) RefreshSelection();
    }
    private void RefreshSelection()
    {
        if (ChoicesText is null || ApplyButton is null || SelectedInfo is null) return;
        var dataset = DatasetBox.SelectedItem as GroundMotionDataset;
        string? id = (RepresentationBox.SelectedItem as ComboBoxItem)?.Tag as string;
        var rep = dataset?.Representations.FirstOrDefault(r => r.Identifier == id);
        ApplyButton.IsEnabled = analysisCase is not null && dataset is not null && rep is not null;
        ChoicesText.Text = Project?.GroundMotions.Count == 0 ? "The library is empty. Create a dataset in the Ground Motion Library." :
            dataset is null ? "Select a dataset; the current case assignment will not change until you choose Assign to case." :
            RepresentationBox.Items.Count == 0 ? "No compatible or unconfirmed representations are available in this dataset." :
            "Comparison inputs are excluded. Outdated, invalid and unconfirmed inputs are labelled.";
        SelectedInfo.Text = rep is null || dataset is null ? "" : GroundMotionDisplay.Details(dataset, rep);
    }
    private void Apply_Click(object sender, RoutedEventArgs e)
    {
        if (Project is not { } project || analysisCase is null || DatasetBox.SelectedItem is not GroundMotionDataset dataset || (RepresentationBox.SelectedItem as ComboBoxItem)?.Tag is not string id) return;
        try
        {
            MotionFileService.ReadForProject(project, dataset, id);
            analysisCase.SetGroundMotion(dataset.Identifier, id);
            ErrorText.Text = "";
            Refresh(true);
        }
        catch (Exception ex) when (ex is IOException or InvalidOperationException or ArgumentException)
        { ErrorText.Text = $"Cannot assign numerical input: {ex.Message}"; Refresh(false); }
    }
    private void Clear_Click(object sender, RoutedEventArgs e)
    {
        if (analysisCase is null) return;
        analysisCase.SetGroundMotion(null, null);
        ErrorText.Text = "";
        Refresh(true);
    }
    private void Library_Click(object sender, RoutedEventArgs e) => OpenLibraryRequested?.Invoke(this, EventArgs.Empty);
}
