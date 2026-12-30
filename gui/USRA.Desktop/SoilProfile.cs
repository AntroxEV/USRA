using System.Collections.ObjectModel;
using System.Collections.Specialized;
using System.ComponentModel;
using System.Globalization;
using System.Runtime.CompilerServices;

namespace USRA.Desktop;

// Temporary GUI representations, independent of the Python domain models.
public sealed record PressureVelocityParameters(double ReferencePressure, double Exponent);
public sealed class SoilMaterial : INotifyPropertyChanged
{
    public SoilMaterial(string identifier, string name, double density, double referenceVelocity, double damping,
                        string color, PressureVelocityParameters? pressureVelocity = null, string? constitutiveRelationship = null,
                        bool isBuiltIn = true)
    {
        Identifier = identifier;
        IsBuiltIn = isBuiltIn;
        Name = name;
        Density = density;
        ReferenceVelocity = referenceVelocity;
        Damping = damping;
        Color = color;
        PressureVelocity = pressureVelocity;
        ConstitutiveRelationship = constitutiveRelationship;
    }
    public string Identifier { get; }
    public bool IsBuiltIn { get; }
    public string Kind => IsBuiltIn ? "Demonstration (read-only)" : "User-defined";
    public string Name { get; private set; }
    public double Density { get; private set; }
    public double ReferenceVelocity { get; private set; }
    public double Damping { get; private set; }
    public string Color { get; private set; }
    public PressureVelocityParameters? PressureVelocity { get; private set; }
    public string? ConstitutiveRelationship { get; private set; }
    public string CurveDisplay => ConstitutiveRelationship ?? "None (linear elastic)";
    public double ReferenceModulusMpa => Density * ReferenceVelocity * ReferenceVelocity / 1e6;
    public bool SupportsPressureVelocity => PressureVelocity is not null;
    public event PropertyChangedEventHandler? PropertyChanged;

    internal void Apply(string name, double density, double velocity, double damping, string color,
                        PressureVelocityParameters? pressure, string? curve)
    {
        if (IsBuiltIn) throw new InvalidOperationException("Built-in materials cannot be edited.");
        if (Name == name && Density == density && ReferenceVelocity == velocity && Damping == damping &&
            Color == color && Equals(PressureVelocity, pressure) && ConstitutiveRelationship == curve) return;
        Name = name; Density = density; ReferenceVelocity = velocity; Damping = damping;
        Color = color; PressureVelocity = pressure; ConstitutiveRelationship = curve;
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(string.Empty));
    }
}

public abstract class ProfileProperties : INotifyPropertyChanged, IDataErrorInfo
{
    private readonly ObservableCollection<SoilMaterial>? catalogue;
    private SoilMaterial? material;
    protected ProfileProperties(ObservableCollection<SoilMaterial>? catalogue = null) => this.catalogue = catalogue;
    public string? MaterialIdentifier
    {
        get => material?.Identifier;
        set
        {
            if (value == MaterialIdentifier) return;
            Material = value is null ? null : catalogue?.FirstOrDefault(item => item.Identifier == value)
                ?? throw new InvalidOperationException("The selected material is not in the project catalogue.");
        }
    }
    public SoilMaterial? Material
    {
        get => material;
        set
        {
            if (value is not null && catalogue is not null)
                value = catalogue.FirstOrDefault(item => item.Identifier == value.Identifier)
                    ?? throw new InvalidOperationException("The selected material is not in the project catalogue.");
            if (ReferenceEquals(material, value)) return;
            if (material is not null) PropertyChangedEventManager.RemoveHandler(material, MaterialChanged, string.Empty);
            material = value;
            if (material is not null) PropertyChangedEventManager.AddHandler(material, MaterialChanged, string.Empty);
            Notify(nameof(MaterialIdentifier));
            Notify(nameof(Material));
        }
    }
    private void MaterialChanged(object? sender, PropertyChangedEventArgs e) => Notify(nameof(Material));
    public static bool TryNumber(string? text, bool allowZero, out double result) =>
        double.TryParse(text, NumberStyles.Float, CultureInfo.CurrentCulture, out result) &&
        double.IsFinite(result) && (allowZero ? result >= 0 : result > 0);
    public virtual string this[string columnName] => columnName is nameof(Material) or nameof(MaterialIdentifier) && Material is null ? "Select a material." : string.Empty;
    public string Error => string.Empty;
    public event PropertyChangedEventHandler? PropertyChanged;
    protected void Notify(string? name) => PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(name));
    protected void Set<T>(ref T field, T value, [CallerMemberName] string? name = null)
    {
        if (EqualityComparer<T>.Default.Equals(field, value)) return;
        field = value;
        Notify(name);
    }
}

public sealed class SoilLayer : ProfileProperties
{
    private string thickness = "5";
    public SoilLayer(string identifier, ObservableCollection<SoilMaterial>? catalogue = null) : base(catalogue) => Identifier = identifier;
    public string Identifier { get; }
    public string Thickness { get => thickness; set => Set(ref thickness, value); }
    public override string this[string columnName] => columnName == nameof(Thickness) && !TryNumber(Thickness, false, out _)
        ? "Enter a positive finite thickness." : base[columnName];
}

public sealed class Bedrock(ObservableCollection<SoilMaterial>? catalogue = null) : ProfileProperties(catalogue);

public sealed class SoilProfile : INotifyPropertyChanged
{
    private int nextLayerId = 1;
    private SoilLayer? selectedLayer;
    private readonly HashSet<SoilLayer> observedLayers = new();

    public SoilProfile() : this(true) { }

    internal SoilProfile(bool includeDemonstrationMaterials)
    {
        Materials = new ObservableCollection<SoilMaterial>();
        if (includeDemonstrationMaterials)
        {
            Materials.Add(new("demo-sand", "Sand (demo)", 1800, 200, 0.05, "#D7B978", new(100, 0.25)));
            Materials.Add(new("demo-clay", "Clay (demo)", 1750, 150, 0.05, "#B98D75"));
            Materials.Add(new("demo-silt", "Silt (demo)", 1800, 250, 0.05, "#9AAE94"));
            Materials.Add(new("demo-rock", "Rock (demo)", 2200, 800, 0.02, "#899AAA"));
        }
        Bedrock = new Bedrock(Materials) { MaterialIdentifier = includeDemonstrationMaterials ? "demo-rock" : null };
        Bedrock.PropertyChanged += PropertiesChanged;
        Layers.CollectionChanged += LayersChanged;
    }

    public ObservableCollection<SoilMaterial> Materials { get; }
    public ObservableCollection<SoilLayer> Layers { get; } = new();
    public Bedrock Bedrock { get; }
    public SoilLayer? SelectedLayer
    {
        get => selectedLayer;
        set
        {
            if (selectedLayer == value) return;
            selectedLayer = value;
            PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(SelectedLayer)));
            Changed?.Invoke(this, EventArgs.Empty);
        }
    }
    internal int NextLayerNumber { get => nextLayerId; set => nextLayerId = value; }
    public SoilLayer CreateLayer()
    {
        string identifier;
        do { identifier = $"Layer {nextLayerId}"; nextLayerId = checked(nextLayerId + 1); }
        while (Layers.Any(item => item.Identifier == identifier));
        return new SoilLayer(identifier, Materials) { MaterialIdentifier = Materials.FirstOrDefault()?.Identifier };
    }
    public bool IsMaterialInUse(string identifier) =>
        Bedrock.MaterialIdentifier == identifier || Layers.Any(layer => layer.MaterialIdentifier == identifier);
    public void RemoveMaterial(SoilMaterial material)
    {
        if (material.IsBuiltIn) throw new InvalidOperationException("Demonstration materials cannot be removed.");
        if (IsMaterialInUse(material.Identifier)) throw new InvalidOperationException("Reassign layers and bedrock before removing this material.");
        if (!Materials.Remove(material)) throw new InvalidOperationException("Material is not in this project.");
    }
    public event PropertyChangedEventHandler? PropertyChanged;
    public event EventHandler? Changed;
    public event EventHandler? PhysicalChanged;

    private void LayersChanged(object? sender, NotifyCollectionChangedEventArgs e)
    {
        if (e.Action == NotifyCollectionChangedAction.Reset)
        {
            foreach (var layer in observedLayers) layer.PropertyChanged -= PropertiesChanged;
            observedLayers.Clear();
            SelectedLayer = null;
        }
        else if (e.Action != NotifyCollectionChangedAction.Move)
        {
            if (e.OldItems is not null)
                foreach (SoilLayer layer in e.OldItems)
                    if (observedLayers.Remove(layer)) layer.PropertyChanged -= PropertiesChanged;
            if (e.NewItems is not null)
                foreach (SoilLayer layer in e.NewItems)
                    if (observedLayers.Add(layer)) layer.PropertyChanged += PropertiesChanged;
        }
        PhysicalChanged?.Invoke(this, EventArgs.Empty);
        Changed?.Invoke(this, EventArgs.Empty);
    }
    private void PropertiesChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(ProfileProperties.MaterialIdentifier)) return;
        PhysicalChanged?.Invoke(this, EventArgs.Empty);
        Changed?.Invoke(this, EventArgs.Empty);
    }
}
