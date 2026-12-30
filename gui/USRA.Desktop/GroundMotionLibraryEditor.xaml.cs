using System.Collections.Specialized;
using System.ComponentModel;
using System.Globalization;
using System.IO;
using System.Windows;
using System.Windows.Controls;
using Microsoft.Win32;

namespace USRA.Desktop;

public partial class GroundMotionLibraryEditor : UserControl
{
    private GroundMotionDataset? observed;
    private MotionNumericalRepresentation? plotted;
    private IReadOnlyList<MotionNumericalRepresentation> loadedRepresentations = [];
    private bool updating;
    internal Func<string, string?>? RenameOverride { get; set; }
    internal Func<string, bool>? ConfirmOverride { get; set; }
    internal Func<string?>? ImportPathOverride { get; set; }
    private ProjectState? Project => DataContext as ProjectState;
    private GroundMotionDataset? Selected => DatasetList.SelectedItem as GroundMotionDataset;
    private GroundMotionRepresentation? SelectedRepresentation => (RepresentationList.SelectedItem as ListBoxItem)?.Tag as GroundMotionRepresentation;

    public GroundMotionLibraryEditor()
    {
        InitializeComponent();
        DataContextChanged += (_, e) =>
        {
            if (e.OldValue is ProjectState oldProject)
            {
                ((INotifyCollectionChanged)oldProject.GroundMotions).CollectionChanged -= DatasetsChanged;
                oldProject.PropertyChanged -= ProjectChanged;
            }
            Observe(null);
            DatasetList.ItemsSource = Project?.GroundMotions;
            DatasetList.SelectedItem = null;
            if (Project is { } project)
            {
                ((INotifyCollectionChanged)project.GroundMotions).CollectionChanged += DatasetsChanged;
                project.PropertyChanged += ProjectChanged;
            }
            Refresh();
        };
        Refresh();
    }

    private void DatasetsChanged(object? sender, NotifyCollectionChangedEventArgs e) => Refresh();
    private void ProjectChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(ProjectState.ProjectDirectory)) Refresh();
    }

    private void Observe(GroundMotionDataset? dataset)
    {
        if (observed is not null) observed.PropertyChanged -= DatasetChanged;
        observed = dataset;
        if (observed is not null) observed.PropertyChanged += DatasetChanged;
    }
    private void DatasetChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName is nameof(GroundMotionDataset.MotionFilePath) or nameof(GroundMotionDataset.ExpectedRevisionId) or nameof(GroundMotionDataset.Representations)) ClearPlot();
        Refresh();
    }
    private void Dataset_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (DatasetList is null || RepresentationList is null) return;
        ClearPlot();
        Observe(Selected);
        Refresh();
    }
    private void Representation_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (!updating)
        {
            ClearPlot();
            RefreshDetails();
        }
    }
    private void ClearPlot()
    {
        plotted = null;
        loadedRepresentations = [];
        NumericalPlot?.Show(null);
        if (PlotLegend is not null) PlotLegend.Text = "";
        if (NumericalStatus is not null) NumericalStatus.Text = "Select Validate and plot to inspect numerical contents.";
    }
    private void Refresh()
    {
        if (DatasetList is null || RepresentationList is null || DatasetInfo is null) return;
        var dataset = Selected;
        string? selectedId = SelectedRepresentation?.Identifier;
        updating = true;
        RepresentationList.Items.Clear();
        if (dataset is not null)
            foreach (var rep in dataset.Representations)
                RepresentationList.Items.Add(new ListBoxItem { Content = GroundMotionDisplay.Summary(rep), Tag = rep });
        RepresentationList.SelectedItem = RepresentationList.Items.OfType<ListBoxItem>().FirstOrDefault(i => (i.Tag as GroundMotionRepresentation)?.Identifier == selectedId)
            ?? RepresentationList.Items.OfType<ListBoxItem>().FirstOrDefault();
        updating = false;
        DatasetTitle.Text = dataset?.Name ?? "Select a dataset";
        EmptyText.Visibility = Project?.GroundMotions.Count == 0 ? Visibility.Visible : Visibility.Collapsed;
        RenameButton.IsEnabled = DeleteButton.IsEnabled = DefineButton.IsEnabled = KindBox.IsEnabled = dataset is not null;
        DatasetInfo.Text = dataset is null ? "Select or create a dataset to inspect its representations." :
            $"ID: {dataset.Identifier}\nMotion file reference: {dataset.MotionFilePath}\nFile status: {dataset.GetFileState(Project?.ProjectDirectory)}\n" +
            (dataset.IsComplete ? "A representation is defined; numerical contents have not been loaded." : "No authoritative representation has been defined.");
        RefreshDetails();
    }
    private void RefreshDetails()
    {
        if (RepresentationInfo is null || PromoteButton is null) return;
        var rep = SelectedRepresentation;
        PromoteButton.IsEnabled = rep?.Role == GroundMotionRole.ExternalComparison;
        RepresentationInfo.Text = Selected is null ? "" : rep is null
            ? "No representations available. Define an authoritative type above."
            : GroundMotionDisplay.Details(Selected, rep) + (rep.Role == GroundMotionRole.Derived
                ? "\nDerived representations retain their source and cannot be promoted in this stage."
                : "");
    }
    private void New_Click(object sender, RoutedEventArgs e)
    {
        if (Project is not { } project) return;
        string id = Guid.NewGuid().ToString("N");
        var dataset = new GroundMotionDataset(id, "New ground motion", $@"motions\{id}.mot");
        project.AddGroundMotion(dataset);
        DatasetList.SelectedItem = dataset;
        ErrorText.Text = "";
    }
    private void Rename_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is not { } dataset) return;
        string? name;
        if (RenameOverride is not null) name = RenameOverride(dataset.Name);
        else
        {
            var dialog = new GroundMotionNameDialog(dataset.Name) { Owner = Window.GetWindow(this) };
            name = dialog.ShowDialog() == true ? dialog.DatasetName : null;
        }
        if (name is null) return;
        if (string.IsNullOrWhiteSpace(name)) { ErrorText.Text = "Enter a dataset name."; return; }
        dataset.Name = name.Trim();
        ErrorText.Text = "";
    }
    private bool Confirm(string message) => ConfirmOverride?.Invoke(message) ??
        MessageBox.Show(Window.GetWindow(this), message, "Ground Motion Library", MessageBoxButton.YesNo, MessageBoxImage.Warning, MessageBoxResult.No) == MessageBoxResult.Yes;
    private void Delete_Click(object sender, RoutedEventArgs e)
    {
        if (Project is not { } project || Selected is not { } dataset) return;
        var users = project.Cases.Where(c => c.GroundMotionDatasetId == dataset.Identifier).Select(c => c.DisplayName).ToArray();
        if (users.Length > 0) { ErrorText.Text = $"Clear this dataset from these cases before deleting: {string.Join(", ", users)}."; return; }
        if (!Confirm($"Delete '{dataset.Name}' from the project? The referenced file will not be deleted.")) return;
        project.RemoveGroundMotion(dataset);
        ErrorText.Text = "";
        Refresh();
    }
    private void Define_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is not { } dataset || KindBox.SelectedItem is not ComboBoxItem { Tag: string tag } || !Enum.TryParse<GroundMotionKind>(tag, out var kind)) return;
        if (dataset.Authoritative?.Kind == kind) { ErrorText.Text = "This is already the authoritative type."; return; }
        if (dataset.IsComplete && !Confirm("Define a new authoritative representation? The previous source is retained for comparison and derived data become outdated. Case inputs may need reassignment.")) return;
        var rep = new GroundMotionRepresentation(Guid.NewGuid().ToString("N"), kind, GroundMotionRole.Authoritative);
        SetAuthority(dataset, rep);
    }
    private void Promote_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is not { } dataset || SelectedRepresentation is not { Role: GroundMotionRole.ExternalComparison } rep) return;
        if (!Confirm("Use this representation as the authoritative source? Existing derived data become outdated and case inputs may need reassignment.")) return;
        SetAuthority(dataset, rep);
    }
    private void SetAuthority(GroundMotionDataset dataset, GroundMotionRepresentation replacement)
    {
        var entries = dataset.Representations.Select(rep => rep.Identifier == replacement.Identifier
            ? rep with { Role = GroundMotionRole.Authoritative }
            : rep.Role == GroundMotionRole.Authoritative ? rep with { Role = GroundMotionRole.ExternalComparison } : rep).ToList();
        if (!entries.Any(rep => rep.Identifier == replacement.Identifier)) entries.Add(replacement);
        try
        {
            dataset.SetRepresentations(entries);
            ErrorText.Text = "";
            Refresh();
        }
        catch (InvalidDataException ex) { ErrorText.Text = ex.Message; }
    }

    private void Import_Click(object sender, RoutedEventArgs e)
    {
        if (Project is not { } project || Selected is not { } dataset) return;
        try
        {
            if (project.ProjectDirectory is null) throw new InvalidOperationException("Save the project before importing numerical data.");
            if (UnitBox.SelectedIndex < 0) throw new InvalidDataException("Select the acceleration unit explicitly.");
            var kind = Enum.Parse<GroundMotionKind>((string)((ComboBoxItem)KindBox.SelectedItem).Tag);
            MotionSpectrumType? spectrumType = null;
            double? damping = null;
            if (kind == GroundMotionKind.ResponseSpectrum)
            {
                if (SpectrumTypeBox.SelectedIndex < 0 || !double.TryParse(DampingBox.Text, NumberStyles.Float, CultureInfo.CurrentCulture, out double parsed))
                    throw new InvalidDataException("Select the spectrum type and enter its dimensionless damping ratio.");
                spectrumType = (MotionSpectrumType)SpectrumTypeBox.SelectedIndex;
                damping = parsed;
            }
            bool authoritative = RoleBox.SelectedIndex == 0;
            if (!authoritative && dataset.Authoritative is null) throw new InvalidDataException("Define an authoritative representation before importing a comparison.");
            if (authoritative && dataset.Authoritative is not null && !Confirm("Replace the authoritative representation? The previous source will remain as a comparison and derived data become outdated.")) return;
            string? path;
            if (ImportPathOverride is not null) path = ImportPathOverride();
            else
            {
                var dialog = new OpenFileDialog { Filter = "Motion text files|*.csv;*.txt;*.dat;*.at2|All files|*.*", CheckFileExists = true };
                path = dialog.ShowDialog(Window.GetWindow(this)) == true ? dialog.FileName : null;
            }
            if (path is null) return;
            string id = Guid.NewGuid().ToString("N");
            var numerical = MotionImport.Read(path, id, new(kind, (MotionImportFormat)FormatBox.SelectedIndex, (MotionAccelerationUnit)UnitBox.SelectedIndex, spectrumType, damping));
            var existing = new List<MotionNumericalRepresentation>();
            try { existing.AddRange(MotionFileService.ReadForProject(project, dataset).Representations); }
            catch (MotionFileException ex) when (ex.Problem == MotionFileProblem.Missing && dataset.ExpectedRevisionId is null)
            {
                if (dataset.IsComplete && !Confirm("The referenced numerical file is missing. Import without its numerical contents?")) return;
            }
            var metadata = new GroundMotionRepresentation(id, kind, authoritative ? GroundMotionRole.Authoritative : GroundMotionRole.ExternalComparison,
                ExternalSource: Path.GetFullPath(path),
                ProcessingMetadata: $"Imported {(MotionImportFormat)FormatBox.SelectedIndex}; input acceleration unit: {(MotionAccelerationUnit)UnitBox.SelectedIndex}.",
                Validation: GroundMotionValidationState.Valid,
                DataMetadata: new(kind == GroundMotionKind.PowerSpectralDensity ? "Hz" : "s", kind == GroundMotionKind.PowerSpectralDensity ? "(m/s^2)^2/Hz" : "m/s^2",
                    numerical.Abscissa.Length, numerical.Acceleration?.GetLength(1), MinimumAbscissa: numerical.Abscissa[0], MaximumAbscissa: numerical.Abscissa[^1], DampingRatio: numerical.DampingRatio));
            var entries = dataset.Representations.Select(rep => authoritative && rep.Role == GroundMotionRole.Authoritative ? rep with { Role = GroundMotionRole.ExternalComparison } :
                authoritative && rep.Role == GroundMotionRole.Derived ? rep with { IsOutdated = true } : rep).ToList();
            entries.Add(metadata);
            existing.Add(numerical);
            string directory = Path.GetDirectoryName(Path.GetFullPath(dataset.MotionFilePath, project.ProjectDirectory))!;
            Directory.CreateDirectory(directory);
            MotionFileService.PublishRevision(project, dataset, existing, entries);
            dataset.SetRepresentations(dataset.Representations.Select(rep => rep.Identifier == id ? rep with { Validation = GroundMotionValidationState.Valid } : rep).ToList());
            Refresh();
            RepresentationList.SelectedItem = RepresentationList.Items.OfType<ListBoxItem>().FirstOrDefault(item => (item.Tag as GroundMotionRepresentation)?.Identifier == id);
            ErrorText.Text = "";
            Inspect_Click(sender, e);
        }
        catch (Exception ex) when (ex is InvalidDataException or IOException or UnauthorizedAccessException or ArgumentException or InvalidOperationException)
        { ErrorText.Text = $"Import failed: {ex.Message}"; }
    }

    private void Inspect_Click(object sender, RoutedEventArgs e)
    {
        if (Project is not { } project || Selected is not { } dataset || SelectedRepresentation is not { } rep) return;
        try
        {
            var file = MotionFileService.ReadForProject(project, dataset, rep.Identifier);
            plotted = file.Representations.Single(r => r.Identifier == rep.Identifier);
            loadedRepresentations = file.Representations;
            RealizationBox.Items.Clear();
            int count = plotted.Acceleration?.GetLength(1) ?? 1;
            for (int i = 0; i < count; i++) RealizationBox.Items.Add((i + 1).ToString(CultureInfo.CurrentCulture));
            RealizationBox.SelectedIndex = 0;
            UpdatePlot();
            NumericalStatus.Text = $"Validated revision {file.RevisionId}; {plotted.Abscissa.Length} samples; {count} realisation(s)." +
                (plotted.Kind == GroundMotionKind.ResponseSpectrum ? $" Spectrum type: {plotted.SpectrumType}; damping: {plotted.DampingRatio:G}." : "") +
                (rep.IsOutdated ? " Outdated." : "") +
                (dataset.ExpectedRevisionId is null ? " Legacy project: no expected revision recorded." : "");
            ErrorText.Text = "";
        }
        catch (Exception ex) when (ex is IOException or UnauthorizedAccessException or ArgumentException or InvalidOperationException)
        {
            plotted = null;
            loadedRepresentations = [];
            NumericalPlot.Show(null);
            PlotLegend.Text = "";
            NumericalStatus.Text = $"Numerical data unavailable: {ex.Message}";
        }
    }

    private void Realization_SelectionChanged(object sender, SelectionChangedEventArgs e) => UpdatePlot();
    private void Overlay_Changed(object sender, RoutedEventArgs e) => UpdatePlot();
    private void UpdatePlot()
    {
        if (plotted is null || RealizationBox is null || NumericalPlot is null) return;
        var matching = OverlayBox?.IsChecked == true ? loadedRepresentations.Where(r => r.Identifier != plotted.Identifier && r.Kind == plotted.Kind &&
            (r.Kind != GroundMotionKind.ResponseSpectrum || (r.SpectrumType == plotted.SpectrumType && r.DampingRatio == plotted.DampingRatio))).ToArray() : [];
        NumericalPlot.Show(plotted, Math.Max(0, RealizationBox.SelectedIndex), matching);
        PlotLegend.Text = $"Blue: {plotted.Identifier}" + (matching.Length == 0 ? "" :
            $"; orange overlays (first realisation for histories): {string.Join(", ", matching.Select(r => r.Identifier))}");
    }
}
