using System.IO;
using System.Runtime.ExceptionServices;
using System.Threading;
using System.Windows;
using System.Windows.Controls;
using System.Windows.Threading;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

[Collection("WPF windows")]
public class ProjectFileOperationsTests
{
    [Fact]
    public void SaveOpenAndNewRebindEditorsAndPreserveSharedReferences()
    {
        RunOnSta(() =>
        {
            string path = Path.Combine(Path.GetTempPath(), $"usra-{Guid.NewGuid():N}.usra");
            var window = new MainWindow { ShowInTaskbar = false, ShowActivated = false, WindowState = WindowState.Minimized };
            try
            {
                window.Show();
                PumpDispatcher();
                var original = Assert.IsType<ProjectState>(window.DataContext);
                original.Name = "Original site";
                var material = new SoilMaterial("custom", "Custom", 1850, 250, 0.05, "#123456", isBuiltIn: false);
                original.SoilProfile.Materials.Add(material);
                for (int i = 0; i < 2; i++)
                {
                    var layer = original.SoilProfile.CreateLayer();
                    layer.Material = material;
                    original.SoilProfile.Layers.Add(layer);
                }
                original.Cases[0].Boundary = BedrockBoundary.Rigid;
                original.Cases[0].LayerSettings[0].Sublayers = "3";
                window.SaveProjectFile(path);
                Assert.Contains(Path.GetFileName(path), window.Title);
                original.Name = "Saved via toolbar";
                FindButton(window, "Save").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.Equal("Saved via toolbar", ProjectPersistence.Load(path).Name);
                var oldMaterialsEditor = Assert.IsType<SoilMaterialsEditor>(window.FindName("MaterialsEditor"));
                FindButton(oldMaterialsEditor, "New").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.True(oldMaterialsEditor.HasDraft);
                var oldProfileEditor = Assert.IsType<SoilProfileEditor>(window.FindName("ProfileEditor"));
                var displayMode = Assert.IsType<ComboBox>(oldProfileEditor.FindName("DisplayMode"));
                displayMode.SelectedIndex = 1;
                var displayCase = Assert.IsType<ComboBox>(oldProfileEditor.FindName("DisplayCase"));
                Assert.Same(original.Cases[0], displayCase.SelectedItem);

                window.NewProject();
                PumpDispatcher();
                var fresh = Assert.IsType<ProjectState>(window.DataContext);
                Assert.NotSame(original, fresh);
                Assert.Empty(fresh.SoilProfile.Layers);
                Assert.Equal(4, fresh.SoilProfile.Materials.Count);
                Assert.Equal(AnalysisType.Deterministic, Assert.Single(fresh.Cases).AnalysisType);
                Assert.Contains("Untitled project", window.Title);
                Assert.DoesNotContain(Path.GetFileName(path), window.Title);
                Assert.False(oldMaterialsEditor.HasDraft);
                Assert.Same(fresh.Cases[0], displayCase.SelectedItem);

                window.OpenProjectFile(path);
                PumpDispatcher();
                var loaded = Assert.IsType<ProjectState>(window.DataContext);
                Assert.NotSame(fresh, loaded);
                Assert.Equal("Saved via toolbar", loaded.Name);
                Assert.Equal(2, loaded.SoilProfile.Layers.Count);
                var loadedMaterial = Assert.Single(loaded.SoilProfile.Materials, m => m.Identifier == "custom");
                Assert.Same(loadedMaterial, loaded.SoilProfile.Layers[0].Material);
                Assert.Same(loadedMaterial, loaded.SoilProfile.Layers[1].Material);
                Assert.Equal(BedrockBoundary.Rigid, Assert.Single(loaded.Cases).Boundary);
                Assert.Equal("3", loaded.Cases[0].LayerSettings[0].Sublayers);

                var profileEditor = Assert.IsType<SoilProfileEditor>(window.FindName("ProfileEditor"));
                var materialsEditor = Assert.IsType<SoilMaterialsEditor>(window.FindName("MaterialsEditor"));
                var analysisEditor = Assert.IsType<AnalysisEditor>(window.FindName("AnalysisEditor"));
                var caseList = Assert.IsType<ListBox>(window.FindName("CaseList"));
                Assert.Same(loaded, profileEditor.Project);
                Assert.Same(loaded.SoilProfile, profileEditor.DataContext);
                Assert.Same(loaded, materialsEditor.DataContext);
                Assert.Same(loaded.Cases[0], caseList.SelectedItem);
                Assert.Same(loaded.Cases[0], analysisEditor.DataContext);
                Assert.Same(loaded.Cases[0], displayCase.SelectedItem);
                var plot = Assert.IsType<SoilProfilePlot>(profileEditor.FindName("Plot"));
                Assert.Same(loaded.SoilProfile, plot.Profile);
                var materialList = Assert.IsType<ListBox>(materialsEditor.FindName("MaterialList"));
                Assert.Same(loaded.SoilProfile.Materials[0], materialList.SelectedItem);

                original.Name = "Old project changed";
                fresh.Name = "Old fresh project changed";
                Assert.Contains("Saved via toolbar", window.Title);
                loaded.Name = "Active project changed";
                Assert.Contains("Active project changed", window.Title);
            }
            finally
            {
                window.ConfirmUnsavedOverride = _ => MessageBoxResult.No;
                window.Close();
                File.Delete(path);
            }
        });
    }

    [Fact]
    public void FailedOpenAndSaveAsLeaveActiveProjectAndPathUnchanged()
    {
        RunOnSta(() =>
        {
            string path = Path.Combine(Path.GetTempPath(), $"usra-{Guid.NewGuid():N}.usra");
            string invalid = Path.Combine(Path.GetTempPath(), $"usra-invalid-{Guid.NewGuid():N}.usra");
            string saveAs = Path.Combine(Path.GetTempPath(), $"usra-save-as-{Guid.NewGuid():N}.usra");
            var window = new MainWindow { ShowInTaskbar = false, ShowActivated = false, WindowState = WindowState.Minimized };
            try
            {
                window.Show();
                PumpDispatcher();
                var project = Assert.IsType<ProjectState>(window.DataContext);
                project.Name = "Keep this project";
                window.SaveProjectFile(path);
                File.WriteAllText(invalid, "{ invalid JSON");
                Assert.Throws<InvalidDataException>(() => window.OpenProjectFile(invalid));
                Assert.Same(project, window.DataContext);
                Assert.Same(project.Cases[0], Assert.IsType<ListBox>(window.FindName("CaseList")).SelectedItem);
                Assert.Contains(Path.GetFileName(path), window.Title);

                Assert.Throws<ArgumentException>(() => window.SaveProjectFile(path + ".txt"));
                Assert.Contains(Path.GetFileName(path), window.Title);
                project.Name = "Still saved to original";
                FindButton(window, "Save").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.Equal("Still saved to original", ProjectPersistence.Load(path).Name);
                window.SaveProjectFile(saveAs);
                Assert.Contains(Path.GetFileName(saveAs), window.Title);
                project.Name = "Saved to new path";
                FindButton(window, "Save").RaiseEvent(new RoutedEventArgs(Button.ClickEvent));
                Assert.Equal("Saved to new path", ProjectPersistence.Load(saveAs).Name);
                Assert.Equal("Still saved to original", ProjectPersistence.Load(path).Name);
            }
            finally
            {
                window.Close();
                File.Delete(path);
                File.Delete(invalid);
                File.Delete(saveAs);
            }
        });
    }

    private static Button FindButton(DependencyObject root, string content)
    {
        if (root is Button button && Equals(button.Content, content)) return button;
        foreach (object child in LogicalTreeHelper.GetChildren(root))
        {
            if (child is not DependencyObject element) continue;
            var found = FindButtonOrNull(element, content);
            if (found is not null) return found;
        }
        throw new InvalidOperationException($"Button '{content}' not found.");
    }

    private static Button? FindButtonOrNull(DependencyObject root, string content)
    {
        if (root is Button button && Equals(button.Content, content)) return button;
        foreach (object child in LogicalTreeHelper.GetChildren(root))
            if (child is DependencyObject element && FindButtonOrNull(element, content) is { } found) return found;
        return null;
    }

    private static void PumpDispatcher()
    {
        var frame = new DispatcherFrame();
        Dispatcher.CurrentDispatcher.BeginInvoke(DispatcherPriority.ApplicationIdle, new Action(() => frame.Continue = false));
        Dispatcher.PushFrame(frame);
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
