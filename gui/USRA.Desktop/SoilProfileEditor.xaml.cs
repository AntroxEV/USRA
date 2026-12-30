using System.Windows;
using System.Windows.Controls;

namespace USRA.Desktop;

public partial class SoilProfileEditor : UserControl
{
    public static readonly DependencyProperty ProjectProperty = DependencyProperty.Register(
        nameof(Project), typeof(ProjectState), typeof(SoilProfileEditor), new PropertyMetadata(null, ProjectChanged));

    public SoilProfileEditor() => InitializeComponent();
    public ProjectState? Project { get => (ProjectState?)GetValue(ProjectProperty); set => SetValue(ProjectProperty, value); }
    private SoilProfile Profile => (SoilProfile)DataContext;
    internal bool CommitEdits() => LayerGrid.CommitEdit(DataGridEditingUnit.Cell, true) &&
                                   LayerGrid.CommitEdit(DataGridEditingUnit.Row, true);

    internal void ClearCaseSelection()
    {
        DisplayCase.SelectedItem = null;
        CompareCases.UnselectAll();
        Plot.ShowCase(null);
        ComparisonPlot.ShowCases(null, Array.Empty<AnalysisCase>());
    }

    private static void ProjectChanged(DependencyObject d, DependencyPropertyChangedEventArgs e)
    {
        var editor = (SoilProfileEditor)d;
        if (e.OldValue is ProjectState oldProject) oldProject.VisualizationChanged -= editor.ProjectVisualizationChanged;
        if (e.NewValue is ProjectState newProject) newProject.VisualizationChanged += editor.ProjectVisualizationChanged;
        editor.UpdateDisplay();
    }

    private void ProjectVisualizationChanged(object? sender, EventArgs e) => UpdateDisplay();
    private void Display_SelectionChanged(object sender, SelectionChangedEventArgs e) => UpdateDisplay();

    private void UpdateDisplay()
    {
        if (DisplayMode is null || DisplayCase is null || CompareCases is null || Plot is null ||
            ComparisonPlot is null || DisplayNotice is null || CompareSelector is null || ComparisonPanel is null) return;
        int mode = DisplayMode.SelectedIndex;
        DisplayCase.Visibility = mode == 1 ? Visibility.Visible : Visibility.Collapsed;
        CompareSelector.Visibility = mode == 2 ? Visibility.Visible : Visibility.Collapsed;
        ComparisonPanel.Visibility = mode == 2 ? Visibility.Visible : Visibility.Collapsed;
        if (mode == 1 && DisplayCase.SelectedItem is null && DisplayCase.Items.Count > 0) DisplayCase.SelectedIndex = 0;
        var selected = mode == 1 ? DisplayCase.SelectedItem as AnalysisCase : null;
        var compared = mode == 2 ? CompareCases.SelectedItems.OfType<AnalysisCase>().ToArray() : Array.Empty<AnalysisCase>();
        Plot.ShowCase(selected);
        ComparisonPlot.ShowCases(Project?.SoilProfile, compared);
        var displayed = selected is null ? compared : new[] { selected };
        var notices = new List<string>();
        if (mode == 1 && selected is null) notices.Add("No analysis case selected.");
        if (displayed.Any(c => c.LayerSettings.Any(s => s.PressureDependent)))
            notices.Add("Pressure-dependent computed velocity is not available; the graph shows reference Vs only.");
        if (displayed.Any(c => c.LayerSettings.Any(s => !s.TrySublayers(out _))))
            notices.Add("Invalid sublayer counts are not drawn; correct them in Analysis.");
        DisplayNotice.Text = string.Join(" ", notices);
    }

    private void Add_Click(object sender, RoutedEventArgs e)
    {
        var layer = Profile.CreateLayer();
        Profile.Layers.Add(layer);
        Select(layer);
    }

    private void Insert_Click(object sender, RoutedEventArgs e)
    {
        int index = Profile.Layers.IndexOf(Profile.SelectedLayer!);
        if (index < 0) return;
        var layer = Profile.CreateLayer();
        Profile.Layers.Insert(index, layer);
        Select(layer);
    }

    private void Remove_Click(object sender, RoutedEventArgs e)
    {
        int index = Profile.Layers.IndexOf(Profile.SelectedLayer!);
        if (index < 0) return;
        Profile.Layers.RemoveAt(index);
        Profile.SelectedLayer = Profile.Layers.Count == 0 ? null : Profile.Layers[Math.Min(index, Profile.Layers.Count - 1)];
    }

    private void MoveUp_Click(object sender, RoutedEventArgs e) => Move(-1);
    private void MoveDown_Click(object sender, RoutedEventArgs e) => Move(1);

    private void Move(int offset)
    {
        var selected = Profile.SelectedLayer;
        int index = Profile.Layers.IndexOf(selected!);
        int destination = index + offset;
        if (index < 0 || destination < 0 || destination >= Profile.Layers.Count) return;
        Profile.Layers.Move(index, destination);
        Select(selected!);
    }

    private void Clear_Click(object sender, RoutedEventArgs e)
    {
        if (Profile.Layers.Count == 0) return;
        if (MessageBox.Show(Window.GetWindow(this), "Remove all soil layers? Bedrock properties will be retained.",
                            "Clear soil profile", MessageBoxButton.YesNo, MessageBoxImage.Warning) != MessageBoxResult.Yes) return;
        Profile.Layers.Clear();
    }

    private void LayerGrid_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (LayerGrid.SelectedItem is SoilLayer layer) LayerGrid.ScrollIntoView(layer);
    }

    private void Select(SoilLayer layer)
    {
        Profile.SelectedLayer = layer;
        LayerGrid.ScrollIntoView(layer);
    }
}
