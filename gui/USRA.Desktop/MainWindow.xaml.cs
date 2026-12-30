using System.ComponentModel;
using System.IO;
using System.Security;
using System.Windows;
using System.Windows.Automation;
using System.Windows.Controls;
using System.Windows.Threading;
using Microsoft.Win32;

namespace USRA.Desktop;

public partial class MainWindow : Window
{
    private const string ProjectFilter = "USRA project (*.usra)|*.usra";
    private ProjectState project = null!;
    private ProjectChangeTracker? changeTracker;
    private string? projectPath;
    private AnalysisCase? activeCase;

    internal Func<bool, MessageBoxResult>? ConfirmUnsavedOverride { get; set; }
    internal Func<string?>? SavePathOverride { get; set; }
    internal Action<string, string, MessageBoxImage>? ShowMessageOverride { get; set; }
    internal bool IsDirty => changeTracker?.IsDirty == true;

    public MainWindow()
    {
        InitializeComponent();
        NewProject();
    }

    internal void NewProject()
    {
        var newProject = new ProjectState();
        newProject.Cases.Add(new AnalysisCase(newProject, "Case 1", AnalysisType.Deterministic));
        SetProject(newProject, null);
    }

    internal void OpenProjectFile(string path)
    {
        var loaded = ProjectPersistence.Load(path);
        SetProject(loaded, path);
    }

    internal void SaveProjectFile(string path)
    {
        ProjectPersistence.Save(path, project);
        projectPath = path;
        changeTracker!.MarkSaved();
        UpdateTitle();
    }

    private void SetProject(ProjectState newProject, string? path)
    {
        if (project is not null) project.PropertyChanged -= Project_PropertyChanged;
        if (changeTracker is not null)
        {
            changeTracker.DirtyChanged -= ChangeTracker_DirtyChanged;
            changeTracker.Dispose();
        }
        CaseList.SelectedItem = null;
        ProfileEditor.ClearCaseSelection();
        project = newProject;
        projectPath = path;
        changeTracker = new ProjectChangeTracker(project);
        changeTracker.DirtyChanged += ChangeTracker_DirtyChanged;
        project.PropertyChanged += Project_PropertyChanged;
        DataContext = project;
        CaseList.ItemsSource = project.Cases;
        CaseList.SelectedItem = project.Cases.FirstOrDefault();
        UpdateTitle();
        UpdateWorkspace();
    }

    private void Project_PropertyChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(ProjectState.Name)) UpdateTitle();
    }

    private void ChangeTracker_DirtyChanged(object? sender, EventArgs e) => UpdateTitle();

    private void UpdateTitle()
    {
        string name = string.IsNullOrWhiteSpace(project.Name) ? "Untitled project" : project.Name;
        string file = projectPath is null ? "" : $" ({Path.GetFileName(projectPath)})";
        Title = $"{name}{file}{(IsDirty ? "*" : "")} - USRA";
    }

    private bool ConfirmUnsavedChanges()
    {
        bool hasDraft = MaterialsEditor.HasDraft;
        if (!IsDirty && !hasDraft) return true;
        string message = "Save changes to the current project?";
        if (hasDraft) message += "\n\nA material draft is open. Apply or cancel it before saving. Choose Don't Save to discard it.";
        MessageBoxResult result;
        if (ConfirmUnsavedOverride is not null) result = ConfirmUnsavedOverride(hasDraft);
        else
        {
            var dialog = new UnsavedChangesDialog(this, message);
            dialog.ShowDialog();
            result = dialog.Choice;
        }
        return result switch
        {
            MessageBoxResult.Yes => SaveProject(),
            MessageBoxResult.No => true,
            _ => false
        };
    }

    internal bool TryNewProject()
    {
        if (!ConfirmUnsavedChanges()) return false;
        NewProject();
        return true;
    }

    internal bool TryOpenProjectFile(string path)
    {
        if (!ConfirmUnsavedChanges()) return false;
        try { OpenProjectFile(path); return true; }
        catch (Exception ex) when (IsFileOperationError(ex))
        {
            ShowMessage($"Could not open the project:\n{ex.Message}", "Open project", MessageBoxImage.Error);
            return false;
        }
    }

    private void NewProject_Click(object sender, RoutedEventArgs e) => TryNewProject();

    private void OpenProject_Click(object sender, RoutedEventArgs e)
    {
        var dialog = new OpenFileDialog { Filter = ProjectFilter, DefaultExt = ProjectPersistence.FileExtension, CheckFileExists = true };
        if (dialog.ShowDialog(this) == true) TryOpenProjectFile(dialog.FileName);
    }

    private bool SaveProject()
    {
        if (!PrepareToSave()) return false;
        return projectPath is null ? SaveAs() : SaveWithErrorHandling(projectPath);
    }

    private void SaveProject_Click(object sender, RoutedEventArgs e) => SaveProject();

    private void SaveProjectAs_Click(object sender, RoutedEventArgs e)
    {
        if (PrepareToSave()) SaveAs();
    }

    private bool PrepareToSave()
    {
        if (MaterialsEditor.HasDraft)
        {
            ShowMessage("Apply or cancel the material draft before saving the project.", "Save project", MessageBoxImage.Information);
            return false;
        }
        if (!ProfileEditor.CommitEdits() || !AnalysisEditor.CommitEdits())
        {
            ShowMessage("Correct invalid edits in the Soil Profile or Analysis editor before saving.", "Save project", MessageBoxImage.Warning);
            return false;
        }
        return true;
    }

    private bool SaveAs()
    {
        string? path;
        if (SavePathOverride is not null) path = SavePathOverride();
        else
        {
            var dialog = new SaveFileDialog
            {
                Filter = ProjectFilter, DefaultExt = ProjectPersistence.FileExtension, AddExtension = true,
                OverwritePrompt = true, FileName = projectPath is null ? "" : Path.GetFileName(projectPath)
            };
            path = dialog.ShowDialog(this) == true ? dialog.FileName : null;
        }
        return path is not null && SaveWithErrorHandling(path);
    }

    private bool SaveWithErrorHandling(string path)
    {
        try { SaveProjectFile(path); return true; }
        catch (Exception ex) when (IsFileOperationError(ex))
        {
            ShowMessage($"Could not save the project:\n{ex.Message}", "Save project", MessageBoxImage.Error);
            return false;
        }
    }

    private void ShowMessage(string message, string title, MessageBoxImage image)
    {
        if (ShowMessageOverride is not null) ShowMessageOverride(message, title, image);
        else MessageBox.Show(this, message, title, MessageBoxButton.OK, image);
    }

    private static bool IsFileOperationError(Exception ex) =>
        ex is InvalidDataException or IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException or SecurityException;

    protected override void OnClosing(CancelEventArgs e)
    {
        base.OnClosing(e);
        if (!e.Cancel && !ConfirmUnsavedChanges()) e.Cancel = true;
    }

    protected override void OnClosed(EventArgs e)
    {
        project.PropertyChanged -= Project_PropertyChanged;
        if (changeTracker is not null)
        {
            changeTracker.DirtyChanged -= ChangeTracker_DirtyChanged;
            changeTracker.Dispose();
        }
        if (activeCase is not null) activeCase.PropertyChanged -= ActiveCase_PropertyChanged;
        MotionCaseEditor.DataContext = null;
        MotionCaseEditor.Project = null;
        MotionLibraryEditor.DataContext = null;
        base.OnClosed(e);
    }

    private void Navigation_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (sender is not ListBox list || list.SelectedItem is null || Navigation is null || UtilityNavigation is null)
            return;

        if (list == Navigation)
            UtilityNavigation.SelectedItem = null;
        else
            Navigation.SelectedItem = null;

        UpdateWorkspace();
    }

    private void CaseList_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (activeCase is not null)
            activeCase.PropertyChanged -= ActiveCase_PropertyChanged;

        activeCase = CaseList.SelectedItem as AnalysisCase;
        if (activeCase is not null)
            activeCase.PropertyChanged += ActiveCase_PropertyChanged;

        UpdateWorkspace();
    }

    private void ActiveCase_PropertyChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(AnalysisCase.Name))
            UpdateWorkspace();
    }

    private void UpdateWorkspace()
    {
        if (WorkspaceTitle is null || WorkspaceDescription is null || Navigation is null || UtilityNavigation is null ||
            MotionLibraryEditor is null || MotionCaseEditor is null)
            return;

        var selected = (Navigation.SelectedItem ?? UtilityNavigation.SelectedItem) as ListBoxItem;
        if (selected is null) return;

        string workspace = AutomationProperties.GetName(selected);
        WorkspaceTitle.Text = workspace;
        string description = selected.Tag as string ?? string.Empty;
        if (activeCase is not null && workspace is "Ground Motion" or "Analysis" or "Results")
            description += $" Active case: {activeCase.Name} ({activeCase.AnalysisTypeName}).";
        WorkspaceDescription.Text = description;
        WorkspacePreview.Visibility = workspace is "Soil Profile" or "Soil Materials" or "Analysis" or "Ground Motion" or "Ground Motion Library" ? Visibility.Collapsed : Visibility.Visible;
        ProfileEditor.Visibility = workspace == "Soil Profile" ? Visibility.Visible : Visibility.Collapsed;
        MaterialsEditor.Visibility = workspace == "Soil Materials" ? Visibility.Visible : Visibility.Collapsed;
        AnalysisEditor.Visibility = workspace == "Analysis" ? Visibility.Visible : Visibility.Collapsed;
        MotionLibraryEditor.Visibility = workspace == "Ground Motion Library" ? Visibility.Visible : Visibility.Collapsed;
        MotionCaseEditor.Visibility = workspace == "Ground Motion" ? Visibility.Visible : Visibility.Collapsed;
        HelpPanel.Visibility = workspace == "Help" ? Visibility.Visible : Visibility.Collapsed;
        PreviewDescription.Text = workspace switch
        {
            "Help" => "Choose a topic to learn more.",
            "Uncertainty" => "A future workspace will manage probability distributions, fuzzy membership functions, material-property uncertainty, correlations and links to geotechnical datasets. Definitions will be independent of materials.",
            _ => "This workspace will be available in a future update."
        };
    }

    private void MotionCaseEditor_OpenLibraryRequested(object? sender, EventArgs e) =>
        Navigation.SelectedItem = GroundMotionLibraryNavigation;

    private void NewCase_Click(object sender, RoutedEventArgs e)
    {
        var dialog = new CaseDialog { Owner = this };
        if (dialog.ShowDialog() != true) return;

        var analysisCase = new AnalysisCase(project, dialog.CaseName, dialog.SelectedAnalysisType);
        project.Cases.Add(analysisCase);
        CaseList.SelectedItem = analysisCase;
        Dispatcher.BeginInvoke(DispatcherPriority.Loaded, () => CaseList.ScrollIntoView(analysisCase));
    }

    private void CaseContextMenu_Opening(object sender, ContextMenuEventArgs e)
    {
        if (sender is not ListBoxItem { DataContext: AnalysisCase analysisCase, ContextMenu: { } menu }) return;

        menu.Items.Clear();
        var rename = new MenuItem { Header = "Rename" };
        rename.Click += (_, _) => RenameCase(analysisCase);
        var remove = new MenuItem { Header = "Remove" };
        remove.Click += (_, _) => RemoveCase(analysisCase);
        menu.Items.Add(rename);
        menu.Items.Add(remove);
    }

    private void RenameCase(AnalysisCase analysisCase)
    {
        var dialog = new CaseDialog(analysisCase) { Owner = this };
        if (dialog.ShowDialog() == true)
            analysisCase.Name = dialog.CaseName;
    }

    private void RemoveCase(AnalysisCase analysisCase)
    {
        if (project.Cases.Count == 1)
        {
            MessageBox.Show(this, "A project must have at least one analysis case.", "Remove Case",
                            MessageBoxButton.OK, MessageBoxImage.Information);
            return;
        }

        if (MessageBox.Show(this, $"Remove '{analysisCase.Name}'?", "Remove Case",
                            MessageBoxButton.YesNo, MessageBoxImage.Warning) != MessageBoxResult.Yes)
            return;

        int index = project.Cases.IndexOf(analysisCase);
        if (analysisCase == activeCase)
            CaseList.SelectedItem = project.Cases[index == 0 ? 1 : index - 1];
        project.Cases.Remove(analysisCase);
    }

    private void References_Click(object sender, RoutedEventArgs e) =>
        HelpDescription.Text = "References will be available in a future update.";

    private void About_Click(object sender, RoutedEventArgs e) =>
        HelpDescription.Text = "USRA - Uncertainty Site Response Analysis. Additional information will be available in a future update.";
}