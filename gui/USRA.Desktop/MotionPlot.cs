using System.Globalization;
using System.Windows;
using System.Windows.Media;

namespace USRA.Desktop;

public sealed class MotionPlot : FrameworkElement
{
    private MotionNumericalRepresentation? representation;
    private IReadOnlyList<MotionNumericalRepresentation> overlays = [];
    private int realization;
    internal int OverlayCount => overlays.Count;
    internal int Realization => realization;
    public void Show(MotionNumericalRepresentation? value, int index = 0, IReadOnlyList<MotionNumericalRepresentation>? comparisons = null)
    {
        representation = value;
        realization = index;
        overlays = comparisons ?? [];
        InvalidateVisual();
    }

    protected override void OnRender(DrawingContext dc)
    {
        base.OnRender(dc);
        dc.DrawRectangle(Brushes.White, new Pen(Brushes.LightGray, 1), new Rect(0, 0, ActualWidth, ActualHeight));
        if (representation is not { } rep || ActualWidth < 150 || ActualHeight < 120) return;
        if (rep.Acceleration is { } a && (realization < 0 || realization >= a.GetLength(1))) return;
        var curves = new[] { rep }.Concat(overlays).ToArray();
        double Y(MotionNumericalRepresentation curve, int i) => curve.Acceleration is { } values ? values[i, 0] : curve.Ordinate![i];
        double xmin = curves.Min(curve => curve.Abscissa[0]), xmax = curves.Max(curve => curve.Abscissa[^1]);
        double minimum = double.PositiveInfinity, maximum = double.NegativeInfinity;
        foreach (var curve in curves)
            for (int i = 0; i < curve.Abscissa.Length; i++)
            {
                double value = ReferenceEquals(curve, rep) && rep.Acceleration is { } matrix ? matrix[i, realization] : Y(curve, i);
                minimum = Math.Min(minimum, value); maximum = Math.Max(maximum, value);
            }
        double left = 64, right = ActualWidth - 14, top = 25, bottom = ActualHeight - 38;
        var axis = new Pen(Brushes.SlateGray, 1);
        dc.DrawLine(axis, new(left, top), new(left, bottom));
        dc.DrawLine(axis, new(left, bottom), new(right, bottom));
        string xLabel = rep.Kind switch { GroundMotionKind.TimeHistory => "Time [s]", GroundMotionKind.PowerSpectralDensity => "Frequency [Hz]", _ => "Period [s]" };
        string yLabel = rep.Kind == GroundMotionKind.PowerSpectralDensity ? "PSD [(m/s²)²/Hz]" : "Acceleration [m/s²]";
        Text(dc, yLabel, left, 2); Text(dc, xLabel, left, bottom + 20);
        Text(dc, minimum.ToString("G3", CultureInfo.CurrentCulture), 0, bottom - 12);
        Text(dc, maximum.ToString("G3", CultureInfo.CurrentCulture), 0, top);
        Text(dc, xmin.ToString("G3", CultureInfo.CurrentCulture), left, bottom + 4);
        Text(dc, xmax.ToString("G3", CultureInfo.CurrentCulture), right - 35, bottom + 4);
        for (int curveIndex = 0; curveIndex < curves.Length; curveIndex++)
        {
            var curve = curves[curveIndex];
            var geometry = new StreamGeometry();
            using (var context = geometry.Open())
            {
                for (int i = 0; i < curve.Abscissa.Length; i++)
                {
                    double value = curveIndex == 0 && curve.Acceleration is { } matrix ? matrix[i, realization] : Y(curve, i);
                    var point = new Point(left + Fraction(curve.Abscissa[i], xmin, xmax) * (right - left), bottom - Fraction(value, minimum, maximum) * (bottom - top));
                    if (i == 0) context.BeginFigure(point, false, false); else context.LineTo(point, true, false);
                }
            }
            dc.DrawGeometry(null, new Pen(curveIndex == 0 ? Brushes.SteelBlue : Brushes.DarkOrange, 1.4), geometry);
        }
    }

    private static double Fraction(double value, double minimum, double maximum)
    {
        if (minimum == maximum) return 0.5;
        return double.IsFinite(maximum - minimum) ? (value - minimum) / (maximum - minimum) :
            (value / 2 - minimum / 2) / (maximum / 2 - minimum / 2);
    }

    private void Text(DrawingContext dc, string text, double x, double y)
    {
        var formatted = new FormattedText(text, CultureInfo.CurrentCulture, FlowDirection.LeftToRight,
            new Typeface("Segoe UI"), 10, Brushes.DimGray, VisualTreeHelper.GetDpi(this).PixelsPerDip);
        dc.DrawText(formatted, new Point(x, y));
    }
}
