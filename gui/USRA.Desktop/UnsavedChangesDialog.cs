using System.Windows;
using System.Windows.Controls;

namespace USRA.Desktop;

internal sealed class UnsavedChangesDialog : Window
{
    public MessageBoxResult Choice { get; private set; } = MessageBoxResult.Cancel;

    public UnsavedChangesDialog(Window owner, string message)
    {
        Owner = owner;
        Title = "Unsaved changes";
        WindowStartupLocation = WindowStartupLocation.CenterOwner;
        SizeToContent = SizeToContent.WidthAndHeight;
        ResizeMode = ResizeMode.NoResize;
        ShowInTaskbar = false;

        var panel = new StackPanel { Margin = new Thickness(20), MaxWidth = 460 };
        panel.Children.Add(new TextBlock { Text = message, TextWrapping = TextWrapping.Wrap, Margin = new Thickness(0, 0, 0, 20) });
        var buttons = new StackPanel { Orientation = Orientation.Horizontal, HorizontalAlignment = HorizontalAlignment.Right };
        AddButton(buttons, "Save", MessageBoxResult.Yes);
        AddButton(buttons, "Don't Save", MessageBoxResult.No);
        AddButton(buttons, "Cancel", MessageBoxResult.Cancel, isCancel: true);
        panel.Children.Add(buttons);
        Content = panel;
    }

    private void AddButton(Panel panel, string text, MessageBoxResult result, bool isCancel = false)
    {
        var button = new Button { Content = text, MinWidth = 85, Padding = new Thickness(10, 5, 10, 5), Margin = new Thickness(8, 0, 0, 0), IsCancel = isCancel };
        button.Click += (_, _) => { Choice = result; DialogResult = true; };
        panel.Children.Add(button);
    }
}
