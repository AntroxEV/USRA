using System.Windows;

namespace USRA.Desktop;

public partial class CaseDialog : Window
{
    public CaseDialog(AnalysisCase? existingCase = null)
    {
        InitializeComponent();
        if (existingCase is null)
        {
            TypeBox.SelectedIndex = 0;
        }
        else
        {
            Title = "Rename Case";
            ConfirmButton.Content = "Rename";
            NameBox.Text = existingCase.Name;
            TypeBox.SelectedValue = existingCase.AnalysisType;
            TypeBox.IsEnabled = false;
        }

        Loaded += (_, _) => { NameBox.Focus(); NameBox.SelectAll(); };
    }

    public string CaseName => NameBox.Text.Trim();
    public AnalysisType SelectedAnalysisType => (AnalysisType)TypeBox.SelectedValue;

    private void Confirm_Click(object sender, RoutedEventArgs e)
    {
        if (string.IsNullOrWhiteSpace(NameBox.Text))
        {
            MessageBox.Show(this, "Enter a case name.", Title, MessageBoxButton.OK, MessageBoxImage.Warning);
            NameBox.Focus();
            return;
        }

        DialogResult = true;
    }
}
