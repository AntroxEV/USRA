using System.Globalization;
using System.Windows;
using System.Windows.Input;
using System.Windows.Media;

namespace USRA.Desktop;

public sealed class SoilProfilePlot : FrameworkElement
{
    public static readonly DependencyProperty ProfileProperty = DependencyProperty.Register(
        nameof(Profile), typeof(SoilProfile), typeof(SoilProfilePlot),
        new FrameworkPropertyMetadata(null, FrameworkPropertyMetadataOptions.AffectsRender, ProfileChanged));

    private readonly List<(Rect Bounds, SoilLayer Layer)> hitAreas = new();
    private static readonly Brush Ink = Brush("#334155");
    private static readonly Pen Boundary = new(Brush("#64748B"), 1);
    private static readonly Pen Subdivision = new(Brush("#CBD5E1"), 0.6);
    private static readonly Pen VelocityPen = new(Brush("#256B89"), 2.5);
    private static readonly Pen BedrockPen = new(Brush("#A56339"), 2.5);
    private static readonly Pen SelectedPen = new(Brush("#167C9B"), 3);
    private AnalysisCase? displayCase;

    public SoilProfile? Profile { get => (SoilProfile?)GetValue(ProfileProperty); set => SetValue(ProfileProperty, value); }
    public void ShowCase(AnalysisCase? analysisCase)
    {
        displayCase = analysisCase;
        InvalidateVisual();
    }

    private static void ProfileChanged(DependencyObject d, DependencyPropertyChangedEventArgs e)
    {
        var plot = (SoilProfilePlot)d;
        if (e.OldValue is SoilProfile oldProfile) oldProfile.Changed -= plot.OnProfileChanged;
        if (e.NewValue is SoilProfile newProfile) newProfile.Changed += plot.OnProfileChanged;
        plot.InvalidateVisual();
    }

    private void OnProfileChanged(object? sender, EventArgs e) => InvalidateVisual();

    protected override void OnRender(DrawingContext dc)
    {
        base.OnRender(dc);
        hitAreas.Clear();
        if (Profile is not { } profile || ActualWidth < 300 || ActualHeight < 200) return;

        double left = 54, columnWidth = ActualWidth * 0.30;
        double chartLeft = left + columnWidth + 65, chartRight = ActualWidth - 16;
        double top = 48, bottom = profile.Layers.Count == 0 ? 93 : ActualHeight - 80, height = bottom - top;
        Text(dc, "Stratigraphy", left, 3, 13, true);
        Text(dc, "Velocity Vs [m/s]", chartLeft, 3, 13, true);
        Text(dc, "Depth [m]", 0, 25, 10);

        double total = 0;
        foreach (var layer in profile.Layers)
        {
            if (!ProfileProperties.TryNumber(layer.Thickness, false, out double thickness) || !double.IsFinite(total + thickness))
            {
                Text(dc, "Enter valid layer thicknesses to display the profile.", left, top + 20, 12);
                return;
            }
            total += thickness;
        }

        var velocities = profile.Layers.Select(l => l.Material?.ReferenceVelocity ?? 0).ToList();
        double bedrockVelocity = profile.Bedrock.Material?.ReferenceVelocity ?? 0;
        bool validBedrock = double.IsFinite(bedrockVelocity) && bedrockVelocity > 0;
        double maxVelocity = Math.Max(velocities.DefaultIfEmpty(0).Max(), validBedrock ? bedrockVelocity : 0);
        if (maxVelocity == 0) maxVelocity = 1;
        double VelocityX(double value) => chartLeft + (value / maxVelocity) * (chartRight - chartLeft);

        dc.DrawLine(Boundary, new Point(chartLeft, top), new Point(chartLeft, bottom + 30));
        dc.DrawLine(Boundary, new Point(chartLeft, top), new Point(chartRight, top));
        for (int tick = 0; tick <= 4; tick++)
        {
            double x = chartLeft + (chartRight - chartLeft) * tick / 4;
            dc.DrawLine(Subdivision, new Point(x, top), new Point(x, bottom));
            Text(dc, (maxVelocity * (tick / 4.0)).ToString("G3", CultureInfo.CurrentCulture), x - 10, 25, 10);
        }

        if (profile.Layers.Count == 0)
        {
            Text(dc, "0", 0, bottom - 6, 10);
            Text(dc, "No soil layers", left, top + 10, 12);
        }
        else
        {
            for (int tick = 0; tick <= 4; tick++)
            {
                double y = top + height * tick / 4;
                Text(dc, (total * (tick / 4.0)).ToString("G4", CultureInfo.CurrentCulture), 0, y - 6, 10);
            }
        }

        double depth = 0;
        double? previousX = null;
        for (int i = 0; i < profile.Layers.Count; i++)
        {
            SoilLayer layer = profile.Layers[i];
            ProfileProperties.TryNumber(layer.Thickness, false, out double thickness);
            double y1 = top + (depth / total) * height;
            depth += thickness;
            double y2 = top + (depth / total) * height;
            var rect = new Rect(left, y1, columnWidth, Math.Max(0, y2 - y1));
            hitAreas.Add((rect, layer));
            dc.DrawRectangle(Brush(layer.Material?.Color ?? "#E2E8F0"), Boundary, rect);
            var setting = displayCase?.LayerSettings.FirstOrDefault(s => ReferenceEquals(s.Layer, layer));
            if (setting is not null && setting.TrySublayers(out int count) && count > 1)
            {
                // Bound the number of lines by available pixels when divisions become sub-pixel.
                long stride = Math.Max(1L, (long)Math.Ceiling(count / Math.Max(1.0, y2 - y1)));
                for (long j = stride; j < count; j += stride)
                {
                    double y = y1 + (y2 - y1) * ((double)j / count);
                    dc.DrawLine(Subdivision, new Point(left, y), new Point(left + columnWidth, y));
                    dc.DrawLine(Subdivision, new Point(chartLeft, y), new Point(chartRight, y));
                }
            }
            dc.DrawLine(Boundary, new Point(chartLeft, y1), new Point(chartRight, y1));
            dc.DrawLine(Boundary, new Point(chartLeft, y2), new Point(chartRight, y2));
            if (rect.Height >= 18) Text(dc, layer.Identifier, left + 5, y1 + 2, 11, true, columnWidth - 10);
            if (rect.Height >= 34) Text(dc, layer.Material?.Name ?? "No material", left + 5, y1 + 17, 10, false, columnWidth - 10);
            if (velocities[i] > 0)
            {
                double x = VelocityX(velocities[i]);
                if (previousX.HasValue) dc.DrawLine(VelocityPen, new Point(previousX.Value, y1), new Point(x, y1));
                dc.DrawLine(VelocityPen, new Point(x, y1), new Point(x, y2));
                previousX = x;
            }
            else previousX = null;
            if (layer == profile.SelectedLayer)
            {
                dc.DrawRectangle(null, SelectedPen, rect);
                dc.DrawRectangle(Brush("#22238EAA"), SelectedPen, new Rect(chartLeft, y1, chartRight - chartLeft, Math.Max(0, y2 - y1)));
            }
        }

        dc.DrawRectangle(Brush(profile.Bedrock.Material?.Color ?? "#E2E8F0"), Boundary, new Rect(left, bottom, columnWidth, 30));
        Text(dc, "Bedrock", left + 5, bottom + 7, 11, true, columnWidth - 10);
        if (validBedrock)
        {
            double x = VelocityX(bedrockVelocity);
            if (previousX.HasValue) dc.DrawLine(BedrockPen, new Point(previousX.Value, bottom), new Point(x, bottom));
            dc.DrawLine(BedrockPen, new Point(x, bottom), new Point(x, bottom + 30));
        }
        else Text(dc, "No bedrock material", chartLeft, bottom + 8, 10);
        if (velocities.Any(v => v <= 0)) Text(dc, "Missing material: reference profile has a gap.", chartLeft, bottom + 38, 10);
    }

    protected override void OnMouseLeftButtonDown(MouseButtonEventArgs e)
    {
        base.OnMouseLeftButtonDown(e);
        Point point = e.GetPosition(this);
        foreach (var (bounds, layer) in hitAreas)
            if (bounds.Contains(point) && Profile is not null)
            {
                Profile.SelectedLayer = layer;
                e.Handled = true;
                break;
            }
    }

    private static Brush Brush(string color) => (Brush)new BrushConverter().ConvertFromString(color)!;

    private void Text(DrawingContext dc, string text, double x, double y, double size, bool bold = false, double maxWidth = 0)
    {
        var formatted = new FormattedText(text, CultureInfo.CurrentCulture, FlowDirection.LeftToRight,
            new Typeface(new FontFamily("Segoe UI"), FontStyles.Normal, bold ? FontWeights.SemiBold : FontWeights.Normal, FontStretches.Normal),
            size, Ink, VisualTreeHelper.GetDpi(this).PixelsPerDip);
        if (maxWidth > 0) { formatted.MaxTextWidth = maxWidth; formatted.Trimming = TextTrimming.CharacterEllipsis; }
        dc.DrawText(formatted, new Point(x, y));
    }
}
