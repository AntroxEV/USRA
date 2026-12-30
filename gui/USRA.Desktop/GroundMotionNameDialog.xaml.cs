using System.Windows;

namespace USRA.Desktop;

public partial class GroundMotionNameDialog : Window
{
    public GroundMotionNameDialog(string name)
    {
        InitializeComponent();
        NameBox.Text = name;
        Loaded += (_, _) => { NameBox.Focus(); NameBox.SelectAll(); };
    }
    public string DatasetName => NameBox.Text.Trim();
    private void Confirm_Click(object sender, RoutedEventArgs e)
    {
        if (string.IsNullOrWhiteSpace(DatasetName)) { ErrorText.Text = "Enter a dataset name."; return; }
        DialogResult = true;
    }
}
