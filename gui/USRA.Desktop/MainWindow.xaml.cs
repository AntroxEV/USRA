using System.ComponentModel;
using System.Windows;
using System.Windows.Automation;
using System.Windows.Controls;
using System.Windows.Threading;

namespace USRA.Desktop;

public partial class MainWindow : Window
{
    private readonly ProjectState project = new();
    private AnalysisCase? activeCase;

    public MainWindow()
    {
        InitializeComponent();
        DataContext = project;
        var initialCase = new AnalysisCase(project, "Case 1", AnalysisType.Deterministic);
        project.Cases.Add(initialCase);
        CaseList.SelectedItem = initialCase;
        UpdateWorkspace();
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
        if (WorkspaceTitle is null || WorkspaceDescription is null || Navigation is null || UtilityNavigation is null)
            return;

        var selected = (Navigation.SelectedItem ?? UtilityNavigation.SelectedItem) as ListBoxItem;
        if (selected is null) return;

        string workspace = AutomationProperties.GetName(selected);
        WorkspaceTitle.Text = workspace;
        string description = selected.Tag as string ?? string.Empty;
        if (activeCase is not null && workspace is "Ground Motion" or "Analysis" or "Results")
            description += $" Active case: {activeCase.Name} ({activeCase.AnalysisTypeName}).";
        WorkspaceDescription.Text = description;
        WorkspacePreview.Visibility = workspace is "Soil Profile" or "Soil Materials" or "Analysis" ? Visibility.Collapsed : Visibility.Visible;
        ProfileEditor.Visibility = workspace == "Soil Profile" ? Visibility.Visible : Visibility.Collapsed;
        MaterialsEditor.Visibility = workspace == "Soil Materials" ? Visibility.Visible : Visibility.Collapsed;
        AnalysisEditor.Visibility = workspace == "Analysis" ? Visibility.Visible : Visibility.Collapsed;
        HelpPanel.Visibility = workspace == "Help" ? Visibility.Visible : Visibility.Collapsed;
        PreviewDescription.Text = workspace switch
        {
            "Help" => "Choose a topic to learn more.",
            "Uncertainty" => "A future workspace will manage probability distributions, fuzzy membership functions, material-property uncertainty, correlations and links to geotechnical datasets. Definitions will be independent of materials.",
            _ => "This workspace will be available in a future update."
        };
    }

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