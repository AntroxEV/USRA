using System.ComponentModel;
using System.Globalization;
using System.Runtime.CompilerServices;
using System.Windows;

namespace USRA.Desktop;

public enum LayerAnalysisModel { Linear, EquivalentLinear }
public enum BedrockBoundary { Elastic, Rigid }

public sealed class CaseLayerSettings : INotifyPropertyChanged, IDataErrorInfo
{
    private LayerAnalysisModel model;
    private bool pressureDependent;
    private string sublayers = "1";
    private SoilLayer layer;

    public CaseLayerSettings(SoilLayer layer)
    {
        this.layer = layer;
        PropertyChangedEventManager.AddHandler(layer, LayerChanged, string.Empty);
    }

    public SoilLayer Layer => layer;
    internal void UpdateLayer(SoilLayer replacement)
    {
        if (ReferenceEquals(layer, replacement)) return;
        PropertyChangedEventManager.RemoveHandler(layer, LayerChanged, string.Empty);
        layer = replacement;
        PropertyChangedEventManager.AddHandler(layer, LayerChanged, string.Empty);
        if (!CanUsePressureDependence) PressureDependent = false;
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(Layer)));
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(CanUsePressureDependence)));
    }
    public LayerAnalysisModel Model
    {
        get => model;
        set
        {
            if (!Enum.IsDefined(value)) throw new ArgumentOutOfRangeException(nameof(value));
            Set(ref model, value);
        }
    }
    public bool CanUsePressureDependence => Layer.Material?.SupportsPressureVelocity == true;
    public bool PressureDependent
    {
        get => pressureDependent;
        set => Set(ref pressureDependent, value && CanUsePressureDependence);
    }
    public string Sublayers { get => sublayers; set => Set(ref sublayers, value); }
    public bool TrySublayers(out int count) => int.TryParse(Sublayers, NumberStyles.Integer, CultureInfo.CurrentCulture, out count) && count > 0;
    public string this[string columnName] => columnName == nameof(Sublayers) && !TrySublayers(out _)
        ? "Enter a positive whole number of sublayers." : string.Empty;
    public string Error => string.Empty;
    public event PropertyChangedEventHandler? PropertyChanged;

    private void LayerChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName != nameof(SoilLayer.Material)) return;
        if (!CanUsePressureDependence) PressureDependent = false;
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(CanUsePressureDependence)));
    }
    private void Set<T>(ref T field, T value, [CallerMemberName] string? name = null)
    {
        if (EqualityComparer<T>.Default.Equals(field, value)) return;
        field = value;
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(name));
    }
}
