using System.Globalization;
using System.Windows;
using System.Windows.Media;

namespace USRA.Desktop;

public sealed class CaseComparisonPlot : FrameworkElement
{
    private SoilProfile? profile;
    private IReadOnlyList<AnalysisCase> cases = Array.Empty<AnalysisCase>();
    private static readonly Brush Ink = (Brush)new BrushConverter().ConvertFromString("#334155")!;
    private static readonly Pen Boundary = new(Ink, 1.2);
    private static readonly Pen Division = new((Brush)new BrushConverter().ConvertFromString("#3B97B3")!, 0.8);

    public void ShowCases(SoilProfile? soilProfile, IReadOnlyList<AnalysisCase> selectedCases)
    {
        profile = soilProfile;
        cases = selectedCases;
        Width = Math.Max(490, 60 + cases.Count * 160);
        InvalidateVisual();
    }

    protected override void OnRender(DrawingContext dc)
    {
        base.OnRender(dc);
        if (profile is null) return;
        if (cases.Count == 0) { Text(dc, "Select cases above to compare their discretisations.", 4, 8, 460); return; }
        if (profile.Layers.Count == 0) { Text(dc, "No soil layers to compare.", 4, 8, 460); return; }
        double total = 0;
        foreach (var layer in profile.Layers)
        {
            if (!ProfileProperties.TryNumber(layer.Thickness, false, out double thickness) || !double.IsFinite(total + thickness))
            {
                Text(dc, "Enter valid layer thicknesses to compare cases.", 4, 8, 460);
                return;
            }
            total += thickness;
        }
        double top = 50, height = ActualHeight - 80;
        Text(dc, "Depth [m]", 0, 0, 60);
        for (int tick = 0; tick <= 4; tick++)
        {
            double y = top + height * tick / 4;
            Text(dc, (total * (tick / 4.0)).ToString("G4", CultureInfo.CurrentCulture), 0, y - 6, 55);
        }
        for (int index = 0; index < cases.Count; index++)
        {
            double x = 60 + index * 160;
            Text(dc, cases[index].DisplayName, x, 0, 150);
            double depth = 0;
            foreach (var layer in profile.Layers)
            {
                ProfileProperties.TryNumber(layer.Thickness, false, out double thickness);
                double y1 = top + depth / total * height;
                depth += thickness;
                double y2 = top + depth / total * height;
                var fill = (Brush)new BrushConverter().ConvertFromString(layer.Material?.Color ?? "#E2E8F0")!;
                dc.DrawRectangle(fill, Boundary, new Rect(x, y1, 145, Math.Max(0, y2 - y1)));
                var setting = cases[index].LayerSettings.FirstOrDefault(s => ReferenceEquals(s.Layer, layer));
                if (setting is not null && setting.TrySublayers(out int count) && count > 1)
                {
                    long stride = Math.Max(1L, (long)Math.Ceiling(count / Math.Max(1.0, y2 - y1)));
                    for (long j = stride; j < count; j += stride)
                    {
                        double y = y1 + (y2 - y1) * ((double)j / count);
                        dc.DrawLine(Division, new Point(x, y), new Point(x + 145, y));
                    }
                }
            }
            Text(dc, "Bedrock", x, top + height + 5, 145);
        }
    }

    private void Text(DrawingContext dc, string text, double x, double y, double width)
    {
        var formatted = new FormattedText(text, CultureInfo.CurrentCulture, FlowDirection.LeftToRight,
            new Typeface("Segoe UI"), 11, Ink, VisualTreeHelper.GetDpi(this).PixelsPerDip)
        { MaxTextWidth = width, MaxTextHeight = 35, Trimming = TextTrimming.CharacterEllipsis };
        dc.DrawText(formatted, new Point(x, y));
    }
}
