using System.Globalization;
using System.IO;
using System.Runtime.ExceptionServices;
using System.Threading;
using System.Windows;
using System.Windows.Automation;
using System.Windows.Controls;
using System.Windows.Media;
using System.Windows.Media.Imaging;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

[Collection("WPF windows")]
public class GroundMotionGuiTests
{
    [Fact]
    public void ImportAndPlotEnsembleAndRejectMalformedReplacement()
    {
        RunOnSta(() =>
        {
            string root = Path.Combine(Path.GetTempPath(), $"usra-gui-import-{Guid.NewGuid():N}");
            Directory.CreateDirectory(root);
            var window = CreateWindow();
            try
            {
                var library = Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor");
                Click(library, "NewButton");
                window.SaveProjectFile(Path.Combine(root, "project.usra"));
                string source = Path.Combine(root, "history.csv");
                File.WriteAllText(source, "0,1,2\n0.1,3,4\n");
                library.ImportPathOverride = () => source;
                library.ConfirmOverride = _ => true;
                Find<ComboBox>(library, "UnitBox").SelectedIndex = 0;
                Click(library, "ImportButton");
                var dataset = Assert.Single(((ProjectState)window.DataContext).GroundMotions);
                Assert.NotNull(dataset.ExpectedRevisionId);
                Assert.Equal(GroundMotionValidationState.Valid, dataset.Authoritative!.Validation);
                Assert.Contains("MetresPerSecondSquared", dataset.Authoritative.ProcessingMetadata);
                Assert.Contains("Validated", Find<TextBlock>(library, "NumericalStatus").Text);
                Assert.Equal(2, Find<ComboBox>(library, "RealizationBox").Items.Count);
                Find<ComboBox>(library, "RealizationBox").SelectedIndex = 1;
                Assert.Equal(1, Find<MotionPlot>(library, "NumericalPlot").Realization);
                string previous = dataset.MotionFilePath;
                Find<ComboBox>(library, "RoleBox").SelectedIndex = 1;
                Click(library, "ImportButton");
                Assert.Equal(2, dataset.Representations.Count);
                Assert.True(File.Exists(Path.GetFullPath(previous, root)));
                Find<CheckBox>(library, "OverlayBox").IsChecked = true;
                var plot = Find<MotionPlot>(library, "NumericalPlot");
                Assert.Equal(1, plot.OverlayCount);
                Assert.Contains("orange overlays", Find<TextBlock>(library, "PlotLegend").Text);
                plot.Measure(new Size(500, 260));
                plot.Arrange(new Rect(0, 0, 500, 260));
                new RenderTargetBitmap(500, 260, 96, 96, PixelFormats.Pbgra32).Render(plot);
                string prior = dataset.MotionFilePath;
                File.WriteAllText(source, "0,1\n0,bad\n");
                Click(library, "ImportButton");
                Assert.Equal(prior, dataset.MotionFilePath);
                Assert.Equal(2, dataset.Representations.Count);
                Assert.Contains("Import failed", Find<TextBlock>(library, "ErrorText").Text);
                File.Copy(Path.GetFullPath(previous, root), Path.GetFullPath(prior, root), true);
                Click(library, "InspectButton");
                Assert.Contains("does not match", Find<TextBlock>(library, "NumericalStatus").Text);
                File.WriteAllText(source, "0,1\n1,2\n");
                Click(library, "ImportButton");
                Assert.Contains("does not match", Find<TextBlock>(library, "ErrorText").Text);
                Assert.Equal(prior, dataset.MotionFilePath);
                var project = (ProjectState)window.DataContext;
                var analysisCase = new AnalysisCase(project, "Unavailable", AnalysisType.Deterministic);
                var caseEditor = new CaseGroundMotionEditor { Project = project, DataContext = analysisCase };
                Find<ComboBox>(caseEditor, "DatasetBox").SelectedItem = dataset;
                Find<ComboBox>(caseEditor, "RepresentationBox").SelectedIndex = 0;
                Click(caseEditor, "ApplyButton");
                Assert.Null(analysisCase.GroundMotionDatasetId);
                Assert.Contains("does not match", Find<TextBlock>(caseEditor, "ErrorText").Text);
            }
            finally { window.Close(); Directory.Delete(root, true); }
        });
    }

    [Fact]
    public void PlotsRenderAllKindsWithConstantAndExtremeRanges()
    {
        RunOnSta(() =>
        {
            MotionNumericalRepresentation[] representations =
            [
                new("history", GroundMotionKind.TimeHistory, [-1e308, 1e308], Acceleration: new double[,] { { -1e308 }, { 1e308 } }),
                new("psd", GroundMotionKind.PowerSpectralDensity, [0, 1e308], Ordinate: [1e308, 1e308]),
                new("spectrum", GroundMotionKind.ResponseSpectrum, [0, 1], Ordinate: [0, 2], DampingRatio: 0.05, SpectrumType: MotionSpectrumType.PseudoAcceleration)
            ];
            foreach (var representation in representations)
            {
                MotionFileService.Validate(new("dataset", "revision", [representation]));
                var plot = new MotionPlot();
                plot.Show(representation);
                plot.Measure(new Size(500, 260));
                plot.Arrange(new Rect(0, 0, 500, 260));
                var bitmap = new RenderTargetBitmap(500, 260, 96, 96, PixelFormats.Pbgra32);
                bitmap.Render(plot);
                var pixels = new byte[500 * 260 * 4];
                bitmap.CopyPixels(pixels, 500 * 4, 0);
                Assert.Contains(Enumerable.Range(0, pixels.Length / 4), i => pixels[i * 4] > pixels[i * 4 + 2] + 20 && pixels[i * 4] > pixels[i * 4 + 1] + 5);
            }
        });
    }

    [Fact]
    public void SpectrumOverlaysRequireMatchingDampingAndType()
    {
        RunOnSta(() =>
        {
            string root = Path.Combine(Path.GetTempPath(), $"usra-gui-spectrum-{Guid.NewGuid():N}");
            Directory.CreateDirectory(root);
            var window = CreateWindow();
            try
            {
                var library = Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor");
                Click(library, "NewButton");
                window.SaveProjectFile(Path.Combine(root, "project.usra"));
                string source = Path.Combine(root, "spectrum.txt");
                File.WriteAllText(source, "0 1\n1 2\n");
                library.ImportPathOverride = () => source;
                library.ConfirmOverride = _ => true;
                Find<ComboBox>(library, "KindBox").SelectedIndex = 2;
                Find<ComboBox>(library, "UnitBox").SelectedIndex = 0;
                Find<ComboBox>(library, "SpectrumTypeBox").SelectedIndex = 0;
                Find<TextBox>(library, "DampingBox").Text = 0.05.ToString(CultureInfo.CurrentCulture);
                Click(library, "ImportButton");
                Find<ComboBox>(library, "RoleBox").SelectedIndex = 1;
                Click(library, "ImportButton");
                Find<ComboBox>(library, "SpectrumTypeBox").SelectedIndex = 1;
                Click(library, "ImportButton");
                Find<CheckBox>(library, "OverlayBox").IsChecked = true;
                Assert.Contains("AbsoluteAcceleration", Find<TextBlock>(library, "NumericalStatus").Text);
                Assert.Equal(0, Find<MotionPlot>(library, "NumericalPlot").OverlayCount);
                Find<ComboBox>(library, "SpectrumTypeBox").SelectedIndex = 0;
                Find<TextBox>(library, "DampingBox").Text = 0.1.ToString(CultureInfo.CurrentCulture);
                Click(library, "ImportButton");
                Assert.Equal(0, Find<MotionPlot>(library, "NumericalPlot").OverlayCount);
                var representations = Find<ListBox>(library, "RepresentationList");
                representations.SelectedIndex = 0;
                Click(library, "InspectButton");
                Assert.Contains("PseudoAcceleration", Find<TextBlock>(library, "NumericalStatus").Text);
                Assert.Equal(1, Find<MotionPlot>(library, "NumericalPlot").OverlayCount);
            }
            finally { window.Close(); Directory.Delete(root, true); }
        });
    }

    [Fact]
    public void LibraryActionsAreTrackedAndDoNotCreateMotionFiles()
    {
        RunOnSta(() =>
        {
            var window = CreateWindow();
            string path = TempPath();
            try
            {
                var library = Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor");
                var project = (ProjectState)window.DataContext;
                Assert.Equal(Visibility.Visible, Find<TextBlock>(library, "EmptyText").Visibility);
                Click(library, "NewButton");
                var dataset = Assert.Single(project.GroundMotions);
                Assert.True(window.IsDirty);
                Assert.False(dataset.IsComplete);
                Assert.Equal(Visibility.Collapsed, Find<TextBlock>(library, "EmptyText").Visibility);
                library.RenameOverride = _ => null;
                Click(library, "RenameButton");
                Assert.Equal("New ground motion", dataset.Name);
                library.RenameOverride = _ => "  Earthquake  ";
                Click(library, "RenameButton");
                Assert.Equal("Earthquake", dataset.Name);
                Find<ComboBox>(library, "KindBox").SelectedIndex = 1;
                Click(library, "DefineButton");
                Assert.Equal(GroundMotionKind.PowerSpectralDensity, dataset.Authoritative!.Kind);
                Assert.Equal(GroundMotionValidationState.Unknown, dataset.Authoritative.Validation);
                Assert.Contains("File status: Unknown", Find<TextBlock>(library, "DatasetInfo").Text);
                window.SaveProjectFile(path);
                Assert.False(window.IsDirty);
                Assert.Contains("File status: Missing", Find<TextBlock>(library, "DatasetInfo").Text);
                Assert.False(File.Exists(Path.GetFullPath(dataset.MotionFilePath, Path.GetDirectoryName(path)!)));
                library.ConfirmOverride = _ => false;
                Click(library, "DeleteButton");
                Assert.Single(project.GroundMotions);
                Assert.False(window.IsDirty);
                library.ConfirmOverride = _ => true;
                Click(library, "DeleteButton");
                Assert.Empty(project.GroundMotions);
                Assert.True(window.IsDirty);
                Assert.Equal(Visibility.Visible, Find<TextBlock>(library, "EmptyText").Visibility);
            }
            finally { window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void CaseAssignmentsAreExplicitSharedAndRespectCompatibility()
    {
        RunOnSta(() =>
        {
            var project = new ProjectState();
            var first = new AnalysisCase(project, "First", AnalysisType.Deterministic);
            var second = new AnalysisCase(project, "Second", AnalysisType.Stochastic);
            project.Cases.Add(first); project.Cases.Add(second);
            var dataset = Dataset(); project.AddGroundMotion(dataset);
            string root = Path.Combine(Path.GetTempPath(), $"usra-case-{Guid.NewGuid():N}");
            Directory.CreateDirectory(Path.Combine(root, "motions"));
            try
            {
            ProjectPersistence.Save(Path.Combine(root, "project.usra"), project);
            MotionFileService.PublishRevision(project, dataset, [
                new("history", GroundMotionKind.TimeHistory, [0, 1], Acceleration: new double[,] { { 1 }, { 2 } }),
                new("psd", GroundMotionKind.PowerSpectralDensity, [0, 1], Ordinate: [1, 2])]);
            using var tracker = new ProjectChangeTracker(project);
            var editor = new CaseGroundMotionEditor { Project = project, DataContext = first };
            var datasets = Find<ComboBox>(editor, "DatasetBox");
            var reps = Find<ComboBox>(editor, "RepresentationBox");
            datasets.SelectedItem = dataset;
            Assert.False(tracker.IsDirty);
            Assert.Single(reps.Items);
            Assert.Equal("history", ((ComboBoxItem)reps.Items[0]).Tag);
            reps.SelectedIndex = 0;
            Assert.False(tracker.IsDirty);
            Click(editor, "ApplyButton");
            Assert.Equal("history", first.GroundMotionRepresentationId);
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            editor.DataContext = second;
            datasets.SelectedItem = dataset;
            Assert.Equal(2, reps.Items.Count);
            reps.SelectedItem = reps.Items.OfType<ComboBoxItem>().Single(x => Equals(x.Tag, "psd"));
            Click(editor, "ApplyButton");
            Assert.Same(first.GroundMotionDataset, second.GroundMotionDataset);
            Assert.Equal("psd", second.GroundMotionRepresentationId);
            Assert.True(tracker.IsDirty);
            var legacy = new AnalysisCase(project, "Legacy", AnalysisType.StochasticRvt);
            project.Cases.Add(legacy);
            editor.DataContext = legacy;
            datasets.SelectedItem = dataset;
            Assert.Equal(2, reps.Items.Count);
            Assert.All(reps.Items.OfType<ComboBoxItem>(), item => Assert.Contains("unconfirmed", item.Content.ToString()));
            Assert.Contains("solver", Find<TextBlock>(editor, "CompatibilityText").Parent is StackPanel parent ? string.Join(" ", parent.Children.OfType<TextBlock>().Select(t => t.Text)) : "");
            }
            finally { Directory.Delete(root, true); }
        });
    }

    [Fact]
    public void AuthorityChangePreservesDataAndStalesSharedCasesAndResults()
    {
        RunOnSta(() =>
        {
            var window = CreateWindow();
            try
            {
                var project = (ProjectState)window.DataContext;
                var dataset = Dataset(); project.AddGroundMotion(dataset);
                var first = project.Cases[0]; first.SetGroundMotion(dataset.Identifier, "history");
                var second = new AnalysisCase(project, "Second", AnalysisType.Stochastic);
                project.Cases.Add(second); second.SetGroundMotion(dataset.Identifier, "psd");
                first.RecordResultRevisions(project.SoilProfileRevision, first.GroundMotionRevision);
                second.RecordResultRevisions(project.SoilProfileRevision, second.GroundMotionRevision);
                var library = Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor");
                library.ConfirmOverride = _ => true;
                Find<ListBox>(library, "DatasetList").SelectedItem = dataset;
                var list = Find<ListBox>(library, "RepresentationList");
                list.SelectedItem = list.Items.OfType<ListBoxItem>().Single(i => ((GroundMotionRepresentation)i.Tag).Identifier == "psd");
                Assert.False(Find<Button>(library, "PromoteButton").IsEnabled);
                Assert.Contains("derived from: target", Find<TextBlock>(library, "RepresentationInfo").Text, StringComparison.OrdinalIgnoreCase);
                Find<ComboBox>(library, "KindBox").SelectedIndex = 0;
                Click(library, "DefineButton");
                Assert.Equal(GroundMotionKind.TimeHistory, dataset.Authoritative!.Kind);
                Assert.True(dataset.Representations.Single(r => r.Identifier == "psd").IsOutdated);
                Assert.True(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
                Assert.Equal(GroundMotionRole.ExternalComparison, dataset.Representations.Single(r => r.Identifier == "target").Role);
                Assert.True(first.IsResultOutOfDate); Assert.True(second.IsResultOutOfDate);
                list.SelectedItem = list.Items.OfType<ListBoxItem>().Single(i => ((GroundMotionRepresentation)i.Tag).Identifier == "psd");
                Assert.Contains("target, External comparison", Find<TextBlock>(library, "RepresentationInfo").Text);
                list.SelectedItem = list.Items.OfType<ListBoxItem>().Single(i => ((GroundMotionRepresentation)i.Tag).Identifier == "comparison");
                Assert.Contains("comparison.csv", Find<TextBlock>(library, "RepresentationInfo").Text);
                Assert.True(Find<Button>(library, "PromoteButton").IsEnabled);
                Click(library, "PromoteButton");
                Assert.Equal("comparison", dataset.Authoritative!.Identifier);
                Assert.Equal("comparison.csv", dataset.Authoritative.ExternalSource);
                Click(library, "DeleteButton");
                Assert.Single(project.GroundMotions);
                Assert.Contains("before deleting", Find<TextBlock>(library, "ErrorText").Text);
            }
            finally { window.Close(); }
        });
    }

    [Fact]
    public void NavigationSaveOpenAndProjectReplacementKeepSelectionsSeparate()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var project = (ProjectState)window.DataContext;
                var dataset = Dataset(); project.AddGroundMotion(dataset);
                project.Cases[0].SetGroundMotion(dataset.Identifier, "history");
                var navigation = Find<ListBox>(window, "Navigation");
                navigation.SelectedItem = navigation.Items.OfType<ListBoxItem>().Single(i => AutomationProperties.GetName(i) == "Ground Motion");
                var editor = Find<CaseGroundMotionEditor>(window, "MotionCaseEditor");
                Assert.Equal(Visibility.Visible, editor.Visibility);
                Click(editor, "LibraryButton");
                Assert.Equal("Ground Motion Library", AutomationProperties.GetName((ListBoxItem)navigation.SelectedItem));
                window.SaveProjectFile(path);
                Assert.Contains("Missing", Find<TextBlock>(editor, "CurrentText").Text);
                Assert.False(window.IsDirty);
                window.OpenProjectFile(path);
                var loaded = (ProjectState)window.DataContext;
                Assert.Equal("history", loaded.Cases[0].GroundMotionRepresentationId);
                Assert.Equal(GroundMotionFileState.Missing, loaded.GroundMotions[0].GetFileState(loaded.ProjectDirectory));
                Assert.False(window.IsDirty);
                dataset.Name = "Old project";
                Assert.False(window.IsDirty);
                var library = Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor");
                Assert.Same(loaded.GroundMotions, Find<ListBox>(library, "DatasetList").ItemsSource);
                loaded.GroundMotions[0].Name = "New project";
                Assert.True(window.IsDirty);
            }
            finally { window.Close(); File.Delete(path); }
        });
    }

    [Theory]
    [InlineData(AnalysisType.Deterministic, 1, false)]
    [InlineData(AnalysisType.MonteCarlo, 1, false)]
    [InlineData(AnalysisType.Stochastic, 2, false)]
    [InlineData(AnalysisType.Fuzzy, 2, false)]
    [InlineData(AnalysisType.Possrel, 2, false)]
    [InlineData(AnalysisType.StochasticRvt, 2, true)]
    public void ChoicesReflectEachAnalysisMethod(AnalysisType type, int expectedCount, bool unconfirmed)
    {
        RunOnSta(() =>
        {
            var project = new ProjectState();
            var analysisCase = new AnalysisCase(project, "Case", type);
            project.Cases.Add(analysisCase);
            var dataset = Dataset(); project.AddGroundMotion(dataset);
            var editor = new CaseGroundMotionEditor { Project = project, DataContext = analysisCase };
            Find<ComboBox>(editor, "DatasetBox").SelectedItem = dataset;
            var choices = Find<ComboBox>(editor, "RepresentationBox").Items.OfType<ComboBoxItem>().ToArray();
            Assert.Equal(expectedCount, choices.Length);
            Assert.All(choices, item => Assert.Equal(unconfirmed, item.Content.ToString()!.Contains("unconfirmed")));
            Assert.DoesNotContain(choices, item => Equals(item.Tag, "target") || Equals(item.Tag, "comparison"));
        });
    }

    [Fact]
    public void MissingRepresentationRemainsAssignedUntilExplicitlyCleared()
    {
        RunOnSta(() =>
        {
            var project = new ProjectState();
            var analysisCase = new AnalysisCase(project, "Case", AnalysisType.Deterministic);
            project.Cases.Add(analysisCase);
            var dataset = Dataset(); project.AddGroundMotion(dataset);
            analysisCase.SetGroundMotion(dataset.Identifier, "history");
            var editor = new CaseGroundMotionEditor { Project = project, DataContext = analysisCase };
            dataset.SetRepresentations(dataset.Representations.Where(r => r.Identifier != "history").ToArray());
            using var tracker = new ProjectChangeTracker(project);
            Assert.Contains("Missing (history)", Find<TextBlock>(editor, "CurrentText").Text);
            Assert.Equal("history", analysisCase.GroundMotionRepresentationId);
            Assert.False(tracker.IsDirty);
            Click(editor, "ClearButton");
            Assert.Null(analysisCase.GroundMotionRepresentationId);
            Assert.True(tracker.IsDirty);
        });
    }

    [Fact]
    public void NewDatasetHonorsCancelledSaveAsDuringNewProject()
    {
        RunOnSta(() =>
        {
            var window = CreateWindow();
            try
            {
                var original = (ProjectState)window.DataContext;
                Click(Find<GroundMotionLibraryEditor>(window, "MotionLibraryEditor"), "NewButton");
                Assert.Contains("*", window.Title);
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                window.SavePathOverride = () => null;
                Assert.False(window.TryNewProject());
                Assert.Same(original, window.DataContext);
                Assert.Single(original.GroundMotions);
                Assert.True(window.IsDirty);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); }
        });
    }

    private static GroundMotionDataset Dataset()
    {
        var dataset = new GroundMotionDataset("event", "Event", @"motions\event.mot");
        dataset.SetRepresentations(new[] {
            new GroundMotionRepresentation("target", GroundMotionKind.ResponseSpectrum, GroundMotionRole.Authoritative, ExternalSource: "target.csv"),
            new GroundMotionRepresentation("psd", GroundMotionKind.PowerSpectralDensity, GroundMotionRole.Derived, "target", ProcessingMetadata: "planned"),
            new GroundMotionRepresentation("history", GroundMotionKind.TimeHistory, GroundMotionRole.Derived, "psd", ProcessingMetadata: "planned"),
            new GroundMotionRepresentation("comparison", GroundMotionKind.TimeHistory, GroundMotionRole.ExternalComparison, ExternalSource: "comparison.csv")
        });
        return dataset;
    }
    private static T Find<T>(FrameworkElement parent, string name) where T : class =>
        Assert.IsType<T>(parent.FindName(name));
    private static void Click(FrameworkElement parent, string name) => Find<Button>(parent, name).RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
    private static string TempPath() => Path.Combine(Path.GetTempPath(), $"usra-{Guid.NewGuid():N}.usra");
    private static MainWindow CreateWindow()
    {
        var window = new MainWindow { ShowInTaskbar = false, ShowActivated = false, WindowState = WindowState.Minimized };
        window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
        window.ShowMessageOverride = (_, _, _) => { };
        window.Show();
        return window;
    }
    private static void RunOnSta(Action action)
    {
        Exception? error = null;
        var thread = new Thread(() => { try { action(); } catch (Exception ex) { error = ex; } });
        thread.SetApartmentState(ApartmentState.STA);
        thread.Start(); thread.Join();
        if (error is not null) ExceptionDispatchInfo.Capture(error).Throw();
    }
}
