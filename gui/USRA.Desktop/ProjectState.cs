using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Runtime.CompilerServices;

namespace USRA.Desktop;

public enum AnalysisType
{
    Deterministic,
    MonteCarlo,
    StochasticRvt
}

public sealed class AnalysisCase : INotifyPropertyChanged
{
    private readonly ProjectState project;
    private string name;
    private int? resultSoilProfileRevision;

    public AnalysisCase(ProjectState project, string name, AnalysisType analysisType)
    {
        this.project = project;
        this.name = name;
        AnalysisType = analysisType;
    }

    public string Name
    {
        get => name;
        set
        {
            if (name == value) return;
            name = value;
            OnPropertyChanged();
        }
    }

    public AnalysisType AnalysisType { get; }

    public string AnalysisTypeName => AnalysisType switch
    {
        AnalysisType.Deterministic => "Deterministic",
        AnalysisType.MonteCarlo => "Monte Carlo",
        AnalysisType.StochasticRvt => "Stochastic / RVT",
        _ => throw new InvalidOperationException("Unknown analysis type.")
    };

    public int? ResultSoilProfileRevision => resultSoilProfileRevision;
    public bool IsResultOutOfDate => resultSoilProfileRevision.HasValue &&
                                     resultSoilProfileRevision.Value != project.SoilProfileRevision;

    // Called when a future analysis completes using the revision captured at its start.
    public void RecordResultSoilProfileRevision(int revision)
    {
        if (revision < 0 || revision > project.SoilProfileRevision)
            throw new ArgumentOutOfRangeException(nameof(revision));

        resultSoilProfileRevision = revision;
        OnPropertyChanged(nameof(ResultSoilProfileRevision));
        OnPropertyChanged(nameof(IsResultOutOfDate));
    }

    internal void OnSoilProfileChanged() => OnPropertyChanged(nameof(IsResultOutOfDate));

    public event PropertyChangedEventHandler? PropertyChanged;

    private void OnPropertyChanged([CallerMemberName] string? propertyName = null) =>
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(propertyName));
}

public sealed class ProjectState : INotifyPropertyChanged
{
    public ObservableCollection<AnalysisCase> Cases { get; } = new();
    public int SoilProfileRevision { get; private set; }

    public void SoilProfileChanged()
    {
        SoilProfileRevision = checked(SoilProfileRevision + 1);
        PropertyChanged?.Invoke(this, new PropertyChangedEventArgs(nameof(SoilProfileRevision)));
        foreach (AnalysisCase analysisCase in Cases)
            analysisCase.OnSoilProfileChanged();
    }

    public event PropertyChangedEventHandler? PropertyChanged;
}
