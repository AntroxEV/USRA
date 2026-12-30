using System.IO;
using System.Runtime.ExceptionServices;
using System.Threading;
using System.Windows;
using System.Windows.Controls;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

[Collection("WPF windows")]
public class ProjectLifecycleTests
{
    [Fact]
    public void MaterialChangesAndCatalogueChangesAreTracked()
    {
        RunOnSta(() =>
        {
            var project = CreateProject();
            using var tracker = new ProjectChangeTracker(project);
            var material = new SoilMaterial("custom", "Custom", 1800, 200, 0.05, "#123456", isBuiltIn: false);
            project.SoilProfile.Materials.Add(material);
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            material.Apply("Custom", 1800, 200, 0.05, "#123456", null, null);
            Assert.False(tracker.IsDirty);
            material.Apply("Changed", 1850, 250, 0.04, "#234567", new(100, 0.2), "curve");
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.SoilProfile.RemoveMaterial(material);
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            material.Apply("Removed", 1850, 250, 0.04, "#234567", null, null);
            Assert.False(tracker.IsDirty);
        });
    }

    [Fact]
    public void ProfileBedrockAndCaseSettingsAreTrackedWithoutSelectionChanges()
    {
        RunOnSta(() =>
        {
            var project = CreateProject();
            var profile = project.SoilProfile;
            using var tracker = new ProjectChangeTracker(project);
            var layer = profile.CreateLayer();
            profile.Layers.Add(layer);
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            profile.SelectedLayer = layer;
            Assert.False(tracker.IsDirty);
            layer.Thickness = "7";
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            profile.Bedrock.Material = profile.Materials[0];
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Cases[0].Boundary = BedrockBoundary.Rigid;
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Cases[0].LayerSettings[0].Sublayers = "4";
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Cases[0].LayerSettings[0].Model = LayerAnalysisModel.EquivalentLinear;
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Cases[0].LayerSettings[0].PressureDependent = true;
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Cases[0].RecordResultSoilProfileRevision(project.SoilProfileRevision);
            Assert.False(tracker.IsDirty);
            var removed = project.Cases[0];
            project.Cases.Remove(removed);
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            removed.Name = "Removed case";
            removed.LayerSettings[0].Sublayers = "8";
            Assert.False(tracker.IsDirty);
        });
    }

    [Fact]
    public void MetadataAndDatasetReferencesAreTracked()
    {
        RunOnSta(() =>
        {
            var project = CreateProject();
            using var tracker = new ProjectChangeTracker(project);
            project.Name = "Site";
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.Description = "Description";
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.ExternalDatasets.Add(new("data", "motion", "file.dat"));
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.ExternalDatasets[0] = new("data", "motion", "other.dat");
            Assert.True(tracker.IsDirty);
            tracker.MarkSaved();
            project.GeotechnicalDatasets.Add(new("geo", "Survey", null));
            Assert.True(tracker.IsDirty);
        });
    }

    [Fact]
    public void SaveResetsDirtyAndFailedSaveRetainsItAndThePath()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var project = (ProjectState)window.DataContext;
                Assert.False(window.IsDirty);
                project.Name = "Site";
                Assert.True(window.IsDirty);
                Assert.Contains("*", window.Title);
                window.SaveProjectFile(path);
                Assert.False(window.IsDirty);
                Assert.DoesNotContain("*", window.Title);
                project.Description = "Changed";
                Assert.Throws<ArgumentException>(() => window.SaveProjectFile(path + ".txt"));
                Assert.True(window.IsDirty);
                Assert.Contains("*", window.Title);
                Assert.Equal("", ProjectPersistence.Load(path).Description);
            }
            finally { window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void SaveDontSaveAndCancelControlReplacementAndOpenFailurePreservesProject()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                int prompts = 0;
                window.ConfirmUnsavedOverride = _ => { prompts++; return MessageBoxResult.Cancel; };
                Assert.True(window.TryNewProject());
                Assert.Equal(0, prompts);
                var original = (ProjectState)window.DataContext;
                original.Name = "Unsaved";
                Assert.False(window.TryNewProject());
                Assert.Same(original, window.DataContext);
                Assert.True(window.IsDirty);
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
                Assert.False(window.TryOpenProjectFile(path));
                Assert.Same(original, window.DataContext);
                Assert.True(window.IsDirty);
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                window.SavePathOverride = () => path;
                Assert.True(window.TryNewProject());
                Assert.Equal("Unsaved", ProjectPersistence.Load(path).Name);
                Assert.False(window.IsDirty);
                var fresh = (ProjectState)window.DataContext;
                fresh.Name = "Discard me";
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
                Assert.True(window.TryOpenProjectFile(path));
                Assert.Equal("Unsaved", ((ProjectState)window.DataContext).Name);
                Assert.False(window.IsDirty);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void CancelledSaveAsAndFailedSaveAbortNewOpenAndClose()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var original = (ProjectState)window.DataContext;
                original.Name = "Unsaved";
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                window.SavePathOverride = () => null;
                Assert.False(window.TryNewProject());
                Assert.False(window.TryOpenProjectFile(path));
                window.Close();
                Assert.True(window.IsVisible);
                Assert.Same(original, window.DataContext);
                Assert.True(window.IsDirty);
                int errors = 0;
                window.ShowMessageOverride = (_, _, _) => errors++;
                window.SavePathOverride = () => path + ".txt";
                Assert.False(window.TryNewProject());
                Assert.Equal(1, errors);
                Assert.True(window.IsDirty);
                Assert.Same(original, window.DataContext);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void UnappliedDraftIsNotDirtyAndMustBeExplicitlyDiscardedOrResolved()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var project = (ProjectState)window.DataContext;
                var editor = (SoilMaterialsEditor)window.FindName("MaterialsEditor");
                FindButton(editor, "New").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.True(editor.HasDraft);
                Assert.False(window.IsDirty);
                Assert.DoesNotContain("*", window.Title);
                ((TextBox)editor.FindName("NameBox")).Text = "";
                FindButton(editor, "Apply").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.True(editor.HasDraft);
                Assert.False(window.IsDirty);
                bool? sawDraft = null;
                window.ConfirmUnsavedOverride = draft => { sawDraft = draft; return MessageBoxResult.Cancel; };
                Assert.False(window.TryNewProject());
                Assert.True(sawDraft);
                Assert.False(window.TryOpenProjectFile(path));
                window.Close();
                Assert.True(window.IsVisible);
                int messages = 0;
                window.ShowMessageOverride = (_, _, _) => messages++;
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                Assert.False(window.TryNewProject());
                Assert.Equal(1, messages);
                Assert.True(editor.HasDraft);
                Assert.Equal(4, project.SoilProfile.Materials.Count);
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
                Assert.False(window.TryOpenProjectFile(path));
                Assert.True(editor.HasDraft);
                Assert.Same(project, window.DataContext);
                Assert.True(window.TryNewProject());
                Assert.False(editor.HasDraft);
                Assert.False(window.IsDirty);
                FindButton(editor, "New").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                FindButton(editor, "Apply").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.False(editor.HasDraft);
                Assert.True(window.IsDirty);
                Assert.Equal(5, ((ProjectState)window.DataContext).SoilProfile.Materials.Count);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void FailedSaveToExistingPathBlocksEveryPendingOperation()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var project = (ProjectState)window.DataContext;
                var layer = project.SoilProfile.CreateLayer();
                project.SoilProfile.Layers.Add(layer);
                window.SaveProjectFile(path);
                layer.Thickness = "invalid";
                int errors = 0;
                window.ShowMessageOverride = (_, _, _) => errors++;
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                Assert.False(window.TryNewProject());
                Assert.False(window.TryOpenProjectFile(path));
                window.Close();
                Assert.True(window.IsVisible);
                Assert.Equal(3, errors);
                Assert.True(window.IsDirty);
                Assert.Same(project, window.DataContext);
                Assert.Equal("5", ProjectPersistence.Load(path).SoilProfile.Layers[0].Thickness);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void GuiSelectionsDoNotDirtyOrPromptOnClose()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            bool closed = false;
            try
            {
                var project = (ProjectState)window.DataContext;
                project.SoilProfile.Layers.Add(project.SoilProfile.CreateLayer());
                project.Cases.Add(new AnalysisCase(project, "Second", AnalysisType.MonteCarlo));
                window.SaveProjectFile(path);
                ((ListBox)window.FindName("CaseList")).SelectedIndex = 1;
                var profileEditor = (SoilProfileEditor)window.FindName("ProfileEditor");
                ((ComboBox)profileEditor.FindName("DisplayMode")).SelectedIndex = 1;
                ((ComboBox)profileEditor.FindName("DisplayCase")).SelectedIndex = 1;
                project.SoilProfile.SelectedLayer = project.SoilProfile.Layers[0];
                var materialEditor = (SoilMaterialsEditor)window.FindName("MaterialsEditor");
                ((ListBox)materialEditor.FindName("MaterialList")).SelectedIndex = 1;
                Assert.False(window.IsDirty);
                int prompts = 0;
                window.ConfirmUnsavedOverride = _ => { prompts++; return MessageBoxResult.Cancel; };
                window.Close();
                closed = true;
                Assert.False(window.IsVisible);
                Assert.Equal(0, prompts);
            }
            finally { if (!closed) { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); } File.Delete(path); }
        });
    }

    [Fact]
    public void SaveOnClosePersistsBeforeClosing()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            bool closed = false;
            try
            {
                ((ProjectState)window.DataContext).Name = "Saved on close";
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.Yes;
                window.SavePathOverride = () => path;
                window.Close();
                closed = !window.IsVisible;
                Assert.True(closed);
                Assert.Equal("Saved on close", ProjectPersistence.Load(path).Name);
            }
            finally { if (!closed) { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); } File.Delete(path); }
        });
    }

    [Fact]
    public void GroundMotionChangesParticipateInSaveOpenAndProjectReplacement()
    {
        RunOnSta(() =>
        {
            string path = TempPath();
            var window = CreateWindow();
            try
            {
                var original = (ProjectState)window.DataContext;
                var dataset = new GroundMotionDataset("event", "Event", @"motions\event.mot");
                dataset.SetRepresentations(new[]
                {
                    new GroundMotionRepresentation("history", GroundMotionKind.TimeHistory, GroundMotionRole.Authoritative)
                });
                original.AddGroundMotion(dataset);
                original.Cases[0].SetGroundMotion("event", "history");
                Assert.True(window.IsDirty);
                window.SaveProjectFile(path);
                Assert.False(window.IsDirty);
                dataset.NotifyRepresentationModified("history");
                Assert.True(window.IsDirty);
                Assert.Contains("*", window.Title);
                Assert.Throws<ArgumentException>(() => window.SaveProjectFile(path + ".txt"));
                Assert.True(window.IsDirty);
                window.SaveProjectFile(path);
                Assert.False(window.IsDirty);
                window.OpenProjectFile(path);
                var loaded = (ProjectState)window.DataContext;
                Assert.NotSame(original, loaded);
                Assert.Equal("event", loaded.Cases[0].GroundMotionDatasetId);
                Assert.Same(Assert.Single(loaded.GroundMotions), loaded.Cases[0].GroundMotionDataset);
                Assert.False(window.IsDirty);
                dataset.Name = "Old dataset";
                Assert.False(window.IsDirty);
                loaded.GroundMotions[0].Name = "New name";
                Assert.True(window.IsDirty);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); File.Delete(path); }
        });
    }

    [Fact]
    public void ReplacedProjectAndRemovedItemsNoLongerNotifyTheActiveDocument()
    {
        RunOnSta(() =>
        {
            var window = CreateWindow();
            try
            {
                var old = (ProjectState)window.DataContext;
                var oldMaterial = new SoilMaterial("custom", "Custom", 1800, 200, 0.05, "#123456", isBuiltIn: false);
                old.SoilProfile.Materials.Add(oldMaterial);
                var oldCase = old.Cases[0];
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
                Assert.True(window.TryNewProject());
                Assert.False(window.IsDirty);
                old.Name = "Old";
                oldMaterial.Apply("Changed", 1800, 200, 0.05, "#123456", null, null);
                oldCase.Name = "Old case";
                old.ExternalDatasets.Add(new("old", "motion", "old.dat"));
                Assert.False(window.IsDirty);
                Assert.DoesNotContain("*", window.Title);
                ((ProjectState)window.DataContext).Description = "Active";
                Assert.True(window.IsDirty);
            }
            finally { window.ConfirmUnsavedOverride = _ => MessageBoxResult.No; window.Close(); }
        });
    }

    private static ProjectState CreateProject()
    {
        var project = new ProjectState();
        project.Cases.Add(new AnalysisCase(project, "Case 1", AnalysisType.Deterministic));
        return project;
    }
    private static string TempPath() => Path.Combine(Path.GetTempPath(), $"usra-{Guid.NewGuid():N}.usra");
    private static MainWindow CreateWindow()
    {
        var window = new MainWindow { ShowInTaskbar = false, ShowActivated = false, WindowState = WindowState.Minimized };
        window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
        window.ShowMessageOverride = (_, _, _) => { };
        window.Show();
        return window;
    }
    private static Button FindButton(DependencyObject root, string content)
    {
        if (root is Button button && Equals(button.Content, content)) return button;
        foreach (object child in LogicalTreeHelper.GetChildren(root))
            if (child is DependencyObject element && FindButtonOrNull(element, content) is { } found) return found;
        throw new InvalidOperationException($"Button '{content}' not found.");
    }
    private static Button? FindButtonOrNull(DependencyObject root, string content)
    {
        if (root is Button button && Equals(button.Content, content)) return button;
        foreach (object child in LogicalTreeHelper.GetChildren(root))
            if (child is DependencyObject element && FindButtonOrNull(element, content) is { } found) return found;
        return null;
    }
    private static void RunOnSta(Action action)
    {
        Exception? error = null;
        var thread = new Thread(() =>
        {
            try { action(); }
            catch (Exception ex) { error = ex; }
        });
        thread.SetApartmentState(ApartmentState.STA);
        thread.Start();
        thread.Join();
        if (error is not null) ExceptionDispatchInfo.Capture(error).Throw();
    }
}
