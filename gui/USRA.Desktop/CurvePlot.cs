using System.Globalization;
using System.Windows;
using System.Windows.Media;

namespace USRA.Desktop;

public sealed class CurvePlot : FrameworkElement
{
    public static readonly DependencyProperty CurveProperty = DependencyProperty.Register(nameof(Curve), typeof(ConstitutiveCurve), typeof(CurvePlot),
        new FrameworkPropertyMetadata(null, FrameworkPropertyMetadataOptions.AffectsRender));
    public ConstitutiveCurve? Curve { get => (ConstitutiveCurve?)GetValue(CurveProperty); set => SetValue(CurveProperty, value); }
    private static readonly Brush Ink = Brushes.SlateGray;
    private static readonly Pen Axes = new(Brushes.SlateGray, 1);
    private static readonly Pen Line = new((Brush)new BrushConverter().ConvertFromString("#317C98")!, 2);

    protected override void OnRender(DrawingContext dc)
    {
        base.OnRender(dc);
        if (ActualWidth < 200 || ActualHeight < 200) return;
        if (Curve is not { } curve) { Text(dc, "Select a valid curve to preview.", 10, 10); return; }
        double min = Math.Min(curve.Modulus[0].StrainPercent, curve.Damping[0].StrainPercent);
        double max = Math.Max(curve.Modulus[^1].StrainPercent, curve.Damping[^1].StrainPercent);
        double minLog = Math.Floor(Math.Log10(min)), maxLog = Math.Ceiling(Math.Log10(max));
        if (maxLog <= minLog) maxLog = minLog + 1;
        double left = 55, right = ActualWidth - 20, top = 25, graphHeight = (ActualHeight - 100) / 2;
        DrawGraph(dc, curve.Modulus, left, right, top, graphHeight, minLog, maxLog, Math.Max(1, curve.Modulus.Max(p => p.Value)), "G/Gmax [-]");
        DrawGraph(dc, curve.Damping, left, right, top + graphHeight + 45, graphHeight, minLog, maxLog,
                  Math.Max(1, curve.Damping.Max(p => p.Value)), "Damping [%]");
        Text(dc, "Shear strain [%] (log scale)", left, ActualHeight - 18);
    }

    private void DrawGraph(DrawingContext dc, IReadOnlyList<CurvePoint> points, double left, double right, double top,
                           double height, double minLog, double maxLog, double maxY, string title)
    {
        Text(dc, title, left, top - 20);
        dc.DrawLine(Axes, new Point(left, top), new Point(left, top + height));
        dc.DrawLine(Axes, new Point(left, top + height), new Point(right, top + height));
        Text(dc, maxY.ToString("G3", CultureInfo.CurrentCulture), 0, top);
        Text(dc, "0", 35, top + height - 12);
        for (double decade = minLog; decade <= maxLog; decade++)
        {
            double x = left + (decade - minLog) / (maxLog - minLog) * (right - left);
            dc.DrawLine(Axes, new Point(x, top + height), new Point(x, top + height + 4));
            Text(dc, $"1e{decade:0}", x - 10, top + height + 5);
        }
        Point Position(CurvePoint p) => new(left + (Math.Log10(p.StrainPercent) - minLog) / (maxLog - minLog) * (right - left),
                                            top + height * (1 - p.Value / maxY));
        for (int i = 1; i < points.Count; i++) dc.DrawLine(Line, Position(points[i - 1]), Position(points[i]));
        foreach (var point in points) dc.DrawEllipse(Line.Brush, null, Position(point), 2, 2);
    }
    private void Text(DrawingContext dc, string text, double x, double y)
    {
        var formatted = new FormattedText(text, CultureInfo.CurrentCulture, FlowDirection.LeftToRight,
            new Typeface("Segoe UI"), 10, Ink, VisualTreeHelper.GetDpi(this).PixelsPerDip);
        dc.DrawText(formatted, new Point(x, y));
    }
}
