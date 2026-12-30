using System.Windows.Controls;

namespace USRA.Desktop;

public partial class AnalysisEditor : UserControl
{
    public AnalysisEditor() => InitializeComponent();
    internal bool CommitEdits() => SettingsGrid.CommitEdit(DataGridEditingUnit.Cell, true) &&
                                   SettingsGrid.CommitEdit(DataGridEditingUnit.Row, true);
}
