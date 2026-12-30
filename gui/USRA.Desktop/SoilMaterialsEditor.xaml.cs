using System.Globalization;
using System.Text.RegularExpressions;
using System.Windows;
using System.Windows.Controls;

namespace USRA.Desktop;

public partial class SoilMaterialsEditor : UserControl
{
    private readonly CurveCatalogue catalogue = new();
    private bool editing;
    private bool creating;
    private string? draftCurve;
    private SoilMaterial? Selected => MaterialList.SelectedItem as SoilMaterial;
    private ProjectState Project => (ProjectState)DataContext;
    internal bool HasDraft => editing;

    public SoilMaterialsEditor()
    {
        InitializeComponent();
        CurveList.ItemsSource = catalogue.Curves;
        CurveErrors.Text = string.Join(Environment.NewLine, catalogue.Errors);
        DensityBox.TextChanged += (_, _) => UpdateModulus();
        VelocityBox.TextChanged += (_, _) => UpdateModulus();
        DataContextChanged += (_, _) =>
        {
            editing = false;
            creating = false;
            MaterialList.GetBindingExpression(ItemsControl.ItemsSourceProperty)?.UpdateTarget();
            MaterialList.SelectedItem = (DataContext as ProjectState)?.SoilProfile.Materials.FirstOrDefault();
            LoadSelected();
        };
        Refresh();
    }

    private void Material_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (!editing) LoadSelected();
    }
    private void LoadSelected()
    {
        var material = Selected;
        NameBox.Text = material?.Name ?? "";
        DensityBox.Text = Format(material?.Density);
        VelocityBox.Text = Format(material?.ReferenceVelocity);
        DampingBox.Text = Format(material?.Damping);
        ColorBox.Text = material?.Color ?? "#899AAA";
        PressureBox.IsChecked = material?.PressureVelocity is not null;
        PressureReferenceBox.Text = Format(material?.PressureVelocity?.ReferencePressure);
        ExponentBox.Text = Format(material?.PressureVelocity?.Exponent);
        draftCurve = material?.ConstitutiveRelationship;
        ErrorText.Text = "";
        Refresh();
    }
    private static string Format(double? value) => value?.ToString("G", CultureInfo.CurrentCulture) ?? "";
    private void New_Click(object sender, RoutedEventArgs e)
    {
        creating = true; editing = true;
        NameBox.Text = "New material"; DensityBox.Text = "1800"; VelocityBox.Text = "200"; DampingBox.Text = "0.05";
        ColorBox.Text = "#899AAA"; PressureBox.IsChecked = false; PressureReferenceBox.Text = ""; ExponentBox.Text = ""; draftCurve = null;
        ErrorText.Text = ""; Refresh();
    }
    private void Duplicate_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is null) return;
        LoadSelected(); creating = true; editing = true; NameBox.Text += " copy"; Refresh();
    }
    private void Edit_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is null || Selected.IsBuiltIn) return;
        LoadSelected(); creating = false; editing = true; Refresh();
    }
    private void Cancel_Click(object sender, RoutedEventArgs e) { editing = false; creating = false; LoadSelected(); }
    private void Remove_Click(object sender, RoutedEventArgs e)
    {
        if (Selected is not { IsBuiltIn: false } material) return;
        if (Project.SoilProfile.IsMaterialInUse(material.Identifier))
        {
            MessageBox.Show(Window.GetWindow(this), "Reassign every layer and bedrock using this material before removing it.", "Remove material", MessageBoxButton.OK, MessageBoxImage.Information);
            return;
        }
        if (MessageBox.Show(Window.GetWindow(this), $"Remove '{material.Name}'?", "Remove material", MessageBoxButton.YesNo, MessageBoxImage.Warning) != MessageBoxResult.Yes) return;
        Project.SoilProfile.RemoveMaterial(material);
        MaterialList.SelectedItem = Project.SoilProfile.Materials.FirstOrDefault();
        LoadSelected();
    }
    private void Apply_Click(object sender, RoutedEventArgs e)
    {
        if (!editing) return;
        string name = NameBox.Text.Trim();
        if (name.Length == 0) { ErrorText.Text = "Enter a material name."; return; }
        if (!ProfileProperties.TryNumber(DensityBox.Text, false, out double density) ||
            !ProfileProperties.TryNumber(VelocityBox.Text, false, out double velocity) ||
            !ProfileProperties.TryNumber(DampingBox.Text, true, out double damping) || damping > 1 ||
            !double.IsFinite(density * velocity * velocity))
        {
            ErrorText.Text = "Enter positive finite density and Vs and a damping ratio between 0 and 1; the derived modulus must be finite."; return;
        }
        string color = ColorBox.Text.Trim();
        if (!Regex.IsMatch(color, "^#[0-9a-fA-F]{6}$")) { ErrorText.Text = "Enter a colour in #RRGGBB format."; return; }
        PressureVelocityParameters? pressure = null;
        if (PressureBox.IsChecked == true)
        {
            if (!ProfileProperties.TryNumber(PressureReferenceBox.Text, false, out double reference) ||
                !ProfileProperties.TryNumber(ExponentBox.Text, true, out double exponent))
            {
                ErrorText.Text = "Enter a positive reference pressure and a non-negative finite exponent."; return;
            }
            pressure = new(reference, exponent);
        }
        if (creating)
        {
            var material = new SoilMaterial(Guid.NewGuid().ToString("N"), name, density, velocity, damping, color, pressure, draftCurve, isBuiltIn: false);
            Project.SoilProfile.Materials.Add(material);
            editing = false; creating = false;
            MaterialList.SelectedItem = material;
        }
        else
        {
            if (Selected is not { IsBuiltIn: false } material) { ErrorText.Text = "Select a user-defined material to edit."; return; }
            material.Apply(name, density, velocity, damping, color, pressure, draftCurve);
            editing = false;
        }
        LoadSelected();
    }
    private void Pressure_Changed(object sender, RoutedEventArgs e)
    {
        if (PressureFields is not null && PressureBox is not null) PressureFields.IsEnabled = PressureBox.IsChecked == true;
    }
    private void Curve_SelectionChanged(object sender, SelectionChangedEventArgs e)
    {
        if (CurveGraph is null || CurveSource is null) return;
        var curve = CurveList.SelectedItem as ConstitutiveCurve;
        CurveGraph.Curve = curve;
        CurveSource.Text = curve is null ? "" : $"Source: {curve.Source}";
        Refresh();
    }
    private void AssignCurve_Click(object sender, RoutedEventArgs e)
    {
        if (editing && CurveList.SelectedItem is ConstitutiveCurve curve) { draftCurve = curve.Identifier; Refresh(); }
    }
    private void ClearCurve_Click(object sender, RoutedEventArgs e) { if (editing) { draftCurve = null; Refresh(); } }
    private void UpdateModulus()
    {
        if (ModulusText is null || DensityBox is null || VelocityBox is null) return;
        if (ProfileProperties.TryNumber(DensityBox.Text, false, out var density) && ProfileProperties.TryNumber(VelocityBox.Text, false, out var velocity) &&
            double.IsFinite(density * velocity * velocity))
            ModulusText.Text = $"Reference Gmax: {density * velocity * velocity / 1e6:N3} MPa";
        else ModulusText.Text = "Reference Gmax: unavailable";
    }
    private void Refresh()
    {
        if (MaterialList is null || Form is null || CurveList is null || AssignCurveButton is null || StatusText is null) return;
        MaterialList.IsEnabled = !editing;
        NewButton.IsEnabled = !editing;
        DuplicateButton.IsEnabled = !editing && Selected is not null;
        EditButton.IsEnabled = !editing && Selected is { IsBuiltIn: false };
        RemoveButton.IsEnabled = !editing && Selected is { IsBuiltIn: false };
        Form.IsEnabled = editing;
        ApplyButton.IsEnabled = CancelButton.IsEnabled = editing;
        AssignCurveButton.IsEnabled = editing && CurveList.SelectedItem is ConstitutiveCurve;
        ClearCurveButton.IsEnabled = editing;
        StatusText.Text = editing ? (creating ? "New user-defined material (draft)" : "Editing shared material (draft)") : Selected?.Kind ?? "Select a material";
        IdentifierText.Text = editing && creating ? "Identifier: assigned on Apply" : $"Identifier: {Selected?.Identifier ?? "—"}";
        string curveName = draftCurve is null ? "None (linear elastic)" : catalogue.Curves.FirstOrDefault(c => c.Identifier == draftCurve)?.Name ?? $"Unavailable: {draftCurve}";
        AssignedCurveText.Text = $"{(editing ? "Draft" : "Assigned")} cyclic curve: {curveName}";
        CurveAssignment.Text = AssignedCurveText.Text;
        UpdateModulus();
    }
}
