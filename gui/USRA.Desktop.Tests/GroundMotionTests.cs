using System.IO;
using System.Text.Json.Nodes;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

public class GroundMotionTests
{
    private static GroundMotionRepresentation Target => new("target", GroundMotionKind.ResponseSpectrum, GroundMotionRole.Authoritative,
        ExternalSource: @"C:\source\target.csv", Validation: GroundMotionValidationState.Valid,
        DataMetadata: new("s", "g", 10, MinimumAbscissa: 0.1, MaximumAbscissa: 5, DampingRatio: 0.05));
    private static GroundMotionRepresentation Psd => new("psd", GroundMotionKind.PowerSpectralDensity, GroundMotionRole.Derived,
        "target", ProcessingMetadata: "method=planned", DataMetadata: new("Hz", "g2/Hz", 10));
    private static GroundMotionRepresentation History => new("history", GroundMotionKind.TimeHistory, GroundMotionRole.Derived,
        "psd", ProcessingMetadata: "generator=planned", DataMetadata: new("s", "g", 100, 4, 0.01));
    private static GroundMotionRepresentation Comparison => new("comparison", GroundMotionKind.ResponseSpectrum,
        GroundMotionRole.ExternalComparison, ExternalSource: "external.csv", Validation: GroundMotionValidationState.Invalid,
        ValidationMessage: "Invalid samples");

    [Theory]
    [InlineData(AnalysisType.Deterministic, GroundMotionKind.TimeHistory, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.Deterministic, GroundMotionKind.PowerSpectralDensity, GroundMotionCompatibility.Incompatible)]
    [InlineData(AnalysisType.MonteCarlo, GroundMotionKind.TimeHistory, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.MonteCarlo, GroundMotionKind.PowerSpectralDensity, GroundMotionCompatibility.Incompatible)]
    [InlineData(AnalysisType.Stochastic, GroundMotionKind.TimeHistory, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.Stochastic, GroundMotionKind.PowerSpectralDensity, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.Fuzzy, GroundMotionKind.PowerSpectralDensity, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.Possrel, GroundMotionKind.TimeHistory, GroundMotionCompatibility.Compatible)]
    [InlineData(AnalysisType.StochasticRvt, GroundMotionKind.TimeHistory, GroundMotionCompatibility.Unknown)]
    [InlineData(AnalysisType.StochasticRvt, GroundMotionKind.PowerSpectralDensity, GroundMotionCompatibility.Unknown)]
    [InlineData(AnalysisType.Fuzzy, GroundMotionKind.ResponseSpectrum, GroundMotionCompatibility.Incompatible)]
    public void CompatibilityIsExplicit(AnalysisType analysis, GroundMotionKind kind, GroundMotionCompatibility expected) =>
        Assert.Equal(expected, GroundMotionCompatibilityRules.GetCompatibility(analysis, kind));

    [Fact]
    public void RoundTripPreservesSharedReferencesMetadataAndDistinctStatuses()
    {
        var (project, dataset, first, second) = MakeProject();
        dataset.NotifyRepresentationModified("target");
        var json = ProjectPersistence.Serialize(project);
        var document = JsonNode.Parse(json)!;
        Assert.Equal(3, (int)document["schemaVersion"]!);
        Assert.DoesNotContain("acceleration", json, StringComparison.OrdinalIgnoreCase);
        Assert.DoesNotContain("[0.1,", json);
        var loaded = ProjectPersistence.Deserialize(json);
        var saved = Assert.Single(loaded.GroundMotions);
        Assert.False(saved.IsModified);
        Assert.Equal(@"motions\event.mot", saved.MotionFilePath);
        Assert.Equal(Target with { Validation = GroundMotionValidationState.Unknown }, saved.Authoritative);
        Assert.Equal(@"C:\source\target.csv", saved.Authoritative!.ExternalSource);
        Assert.True(saved.Representations.Single(r => r.Identifier == "psd").IsOutdated);
        Assert.True(saved.Representations.Single(r => r.Identifier == "history").IsOutdated);
        var comparison = saved.Representations.Single(r => r.Identifier == "comparison");
        Assert.False(comparison.IsOutdated);
        Assert.Equal(GroundMotionValidationState.Invalid, comparison.Validation);
        Assert.Equal("Invalid samples", comparison.ValidationMessage);
        Assert.Equal(GroundMotionFileState.Unknown, saved.GetFileState(loaded.ProjectDirectory));
        Assert.Same(saved, loaded.Cases[0].GroundMotionDataset);
        Assert.Same(saved, loaded.Cases[1].GroundMotionDataset);
        Assert.Equal("history", loaded.Cases[0].GroundMotionRepresentationId);
        Assert.Equal("psd", loaded.Cases[1].GroundMotionRepresentationId);
        Assert.Equal(first.AnalysisType, loaded.Cases[0].AnalysisType);
        Assert.Equal(second.AnalysisType, loaded.Cases[1].AnalysisType);
    }

    [Fact]
    public void VersionOneLoadsWithEmptyLibraryAndExistingLegacyReferences()
    {
        var (project, _, _, _) = MakeProject();
        var root = JsonNode.Parse(ProjectPersistence.Serialize(project))!.AsObject();
        root["schemaVersion"] = 1;
        root.Remove("groundMotions");
        foreach (var node in root["analysisCases"]!.AsArray())
        {
            node!.AsObject().Remove("groundMotionDatasetId");
            node.AsObject().Remove("groundMotionRepresentationId");
        }
        root["analysisCases"]![1]!["analysisType"] = "stochasticRvt";
        var loaded = ProjectPersistence.Deserialize(root.ToJsonString());
        Assert.Empty(loaded.GroundMotions);
        Assert.Null(loaded.Cases[0].GroundMotionDatasetId);
        Assert.Equal(AnalysisType.StochasticRvt, loaded.Cases[1].AnalysisType);
        Assert.Equal(3, (int)JsonNode.Parse(ProjectPersistence.Serialize(loaded))!["schemaVersion"]!);
    }

    [Fact]
    public void AuthoritativeChangesStaleTransitiveDerivationsAndAffectedResultsOnly()
    {
        var (project, dataset, first, second) = MakeProject();
        var unrelated = new AnalysisCase(project, "Unrelated", AnalysisType.Deterministic);
        project.Cases.Add(unrelated);
        foreach (var analysis in project.Cases) analysis.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        dataset.NotifyRepresentationModified("target");
        Assert.Equal(GroundMotionValidationState.Unknown, dataset.Authoritative!.Validation);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "psd").IsOutdated);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
        Assert.False(dataset.Representations.Single(r => r.Identifier == "comparison").IsOutdated);
        Assert.True(first.IsResultOutOfDate);
        Assert.True(second.IsResultOutOfDate);
        Assert.False(unrelated.IsResultOutOfDate);
        int before = first.GroundMotionRevision;
        dataset.NotifyRepresentationModified("comparison");
        Assert.Equal(before, first.GroundMotionRevision);
    }

    [Fact]
    public void AuthoritativeModificationNotifiesListenersOfReplacement()
    {
        var dataset = MakeDataset();
        var old = dataset.Authoritative;
        var notified = new List<string?>();
        dataset.PropertyChanged += (_, e) => notified.Add(e.PropertyName);
        dataset.NotifyRepresentationModified("target");
        Assert.Contains(nameof(GroundMotionDataset.Authoritative), notified);
        Assert.NotSame(old, dataset.Authoritative);
        Assert.Equal(GroundMotionValidationState.Unknown, dataset.Authoritative!.Validation);
        notified.Clear();
        dataset.NotifyRepresentationModified("comparison");
        Assert.DoesNotContain(nameof(GroundMotionDataset.Authoritative), notified);
    }

    [Fact]
    public void DerivedChangesInvalidateItsDependantsButNotOtherSelectedInputs()
    {
        var (project, dataset, first, second) = MakeProject();
        first.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        second.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        dataset.NotifyRepresentationModified("history");
        Assert.True(first.IsResultOutOfDate);
        Assert.False(second.IsResultOutOfDate);
        first.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        dataset.NotifyRepresentationModified("psd");
        Assert.True(first.IsResultOutOfDate);
        Assert.True(second.IsResultOutOfDate);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
    }

    [Fact]
    public void ReplacingMotionFileStalesDerivationsAndCaseResults()
    {
        var (project, dataset, first, second) = MakeProject();
        first.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        second.RecordResultSoilProfileRevision(project.SoilProfileRevision);
        dataset.MotionFilePath = @"motions\replacement.mot";
        Assert.True(dataset.Representations.Single(r => r.Identifier == "psd").IsOutdated);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
        Assert.False(dataset.Representations.Single(r => r.Identifier == "comparison").IsOutdated);
        Assert.True(first.IsResultOutOfDate);
        Assert.True(second.IsResultOutOfDate);
    }

    [Fact]
    public void CapturedRevisionKeepsResultsStaleIfInputChangesDuringAnalysis()
    {
        var (project, dataset, first, _) = MakeProject();
        int capturedSoil = project.SoilProfileRevision;
        int capturedMotion = first.GroundMotionRevision;
        dataset.NotifyRepresentationModified("target");
        first.RecordResultRevisions(capturedSoil, capturedMotion);
        Assert.True(first.IsResultOutOfDate);
        first.RecordResultRevisions(project.SoilProfileRevision, first.GroundMotionRevision);
        Assert.False(first.IsResultOutOfDate);
        first.SetGroundMotion(null, null);
        Assert.True(first.IsResultOutOfDate);
    }

    [Fact]
    public void SwitchingAuthorityRetainsProvenanceAndMarksExistingDerivationsOutdated()
    {
        var (_, dataset, _, _) = MakeProject();
        var changed = dataset.Representations.Select(r => r.Identifier switch
        {
            "target" => r with { Role = GroundMotionRole.ExternalComparison },
            "comparison" => r with { Role = GroundMotionRole.Authoritative },
            _ => r
        }).ToArray();
        dataset.SetRepresentations(changed);
        Assert.Equal("comparison", dataset.Authoritative!.Identifier);
        Assert.Equal(GroundMotionRole.ExternalComparison, dataset.Representations.Single(r => r.Identifier == "target").Role);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "psd").IsOutdated);
        Assert.True(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
        Assert.Equal("target", dataset.Representations.Single(r => r.Identifier == "psd").SourceRepresentationId);
    }

    [Fact]
    public void ModelRejectsInvalidGraphAndPreservesPreviousState()
    {
        var dataset = MakeDataset();
        var noAuthority = new[] { History };
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(noAuthority));
        var cycle = new[] { Target, Psd with { SourceRepresentationId = "history" }, History };
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(cycle));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target, Psd with { SourceRepresentationId = "missing" } }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target, Target }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target, Psd with { ProcessingMetadata = null } }));
        Assert.Equal(4, dataset.Representations.Count);
        Assert.Equal(Target, dataset.Authoritative);
    }

    [Theory]
    [InlineData("missing-library")]
    [InlineData("duplicate-representation")]
    [InlineData("unknown-source")]
    [InlineData("unknown-kind")]
    [InlineData("missing-damping")]
    [InlineData("missing-case-dataset")]
    [InlineData("incomplete-case-reference")]
    public void InvalidVersionTwoDocumentsAreRejected(string error)
    {
        var (project, _, _, _) = MakeProject();
        var root = JsonNode.Parse(ProjectPersistence.Serialize(project))!.AsObject();
        var reps = root["groundMotions"]![0]!["representations"]!.AsArray();
        switch (error)
        {
            case "missing-library": root.Remove("groundMotions"); break;
            case "duplicate-representation": reps[1]!["identifier"] = "target"; break;
            case "unknown-source": reps[1]!["sourceRepresentationId"] = "missing"; break;
            case "unknown-kind": reps[0]!["kind"] = "unsupported"; break;
            case "missing-damping": reps[0]!["dataMetadata"]!["dampingRatio"] = null; break;
            case "missing-case-dataset": root["analysisCases"]![0]!["groundMotionDatasetId"] = "missing"; break;
            case "incomplete-case-reference": root["analysisCases"]![0]!["groundMotionRepresentationId"] = null; break;
        }
        Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(root.ToJsonString()));
    }

    [Fact]
    public void ValidResponseSpectrumRequiresDampingButUnresolvedMetadataIsPreserved()
    {
        var dataset = MakeDataset();
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { DataMetadata = null } }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { DataMetadata = new("s", "g") } }));
        dataset.SetRepresentations(new[] { Target with { Validation = GroundMotionValidationState.Unknown, DataMetadata = null } });
        Assert.Null(dataset.Authoritative!.DataMetadata);
        Assert.Equal(GroundMotionValidationState.Unknown, dataset.Authoritative.Validation);
    }

    [Fact]
    public void InvalidNumericalMetadataAndPathsAreRejected()
    {
        var dataset = MakeDataset();
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { DataMetadata = new(DampingRatio: 1.1) } }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { DataMetadata = new(MinimumAbscissa: -1) } }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { DataMetadata = new(SampleInterval: double.NaN) } }));
        Assert.Throws<InvalidDataException>(() => dataset.SetRepresentations(new[] { Target with { Validation = GroundMotionValidationState.Invalid } }));
        Assert.Throws<InvalidDataException>(() => new GroundMotionDataset("id", "name", @"C:\absolute\event.mot"));
        Assert.Throws<InvalidDataException>(() => new GroundMotionDataset("id", "name", "event.csv"));
    }

    [Fact]
    public void AssignmentsEnforceCompatibilityAndAllowMissingAfterRepresentationRemoval()
    {
        var (project, dataset, first, _) = MakeProject();
        Assert.Throws<ArgumentException>(() => first.SetGroundMotion(dataset.Identifier, "target"));
        Assert.Throws<ArgumentException>(() => first.SetGroundMotion(dataset.Identifier, "comparison"));
        Assert.Throws<ArgumentException>(() => first.SetGroundMotion(dataset.Identifier, null));
        Assert.Throws<InvalidOperationException>(() => project.RemoveGroundMotion(dataset));
        dataset.SetRepresentations(dataset.Representations.Where(r => r.Identifier != "history").ToArray());
        Assert.Null(first.GroundMotionRepresentation);
        Assert.True(first.GetGroundMotionState().HasFlag(GroundMotionInputState.Missing));
        var restored = ProjectPersistence.Deserialize(ProjectPersistence.Serialize(project));
        Assert.Equal("history", restored.Cases[0].GroundMotionRepresentationId);
        Assert.Null(restored.Cases[0].GroundMotionRepresentation);
    }

    [Fact]
    public void InputStateDistinguishesModifiedOutdatedMissingAndInvalid()
    {
        var (project, dataset, first, _) = MakeProject();
        var initial = first.GetGroundMotionState();
        Assert.True(initial.HasFlag(GroundMotionInputState.Modified));
        Assert.True(initial.HasFlag(GroundMotionInputState.Unknown));
        Assert.False(initial.HasFlag(GroundMotionInputState.Missing));
        dataset.NotifyRepresentationModified("target");
        Assert.True(first.GetGroundMotionState().HasFlag(GroundMotionInputState.Outdated));
        var changed = dataset.Representations.Select(r => r.Identifier == "history"
            ? r with { Validation = GroundMotionValidationState.Invalid, ValidationMessage = "Invalid samples" } : r).ToArray();
        dataset.SetRepresentations(changed);
        var state = first.GetGroundMotionState();
        Assert.True(state.HasFlag(GroundMotionInputState.Invalid));
        Assert.True(state.HasFlag(GroundMotionInputState.Outdated));
        first.SetGroundMotion(null, null);
        Assert.Equal(GroundMotionInputState.Unassigned, first.GetGroundMotionState());
    }

    [Fact]
    public void MutableDatasetsHaveOneProjectOwner()
    {
        var first = new ProjectState();
        var second = new ProjectState();
        var dataset = MakeDataset();
        first.AddGroundMotion(dataset);
        Assert.Throws<InvalidOperationException>(() => second.AddGroundMotion(dataset));
        first.RemoveGroundMotion(dataset);
        second.AddGroundMotion(dataset);
        Assert.Same(dataset, Assert.Single(second.GroundMotions));
    }

    [Fact]
    public void DirtyTrackingObservesCommittedChangesAndCleansUpRemovedDatasets()
    {
        var project = new ProjectState();
        var analysis = new AnalysisCase(project, "Case", AnalysisType.Stochastic);
        project.Cases.Add(analysis);
        using var tracker = new ProjectChangeTracker(project);
        var dataset = MakeDataset();
        project.AddGroundMotion(dataset);
        Assert.True(tracker.IsDirty);
        tracker.MarkSaved();
        analysis.SetGroundMotion(dataset.Identifier, "psd");
        Assert.True(tracker.IsDirty);
        tracker.MarkSaved();
        dataset.Name = "Renamed";
        Assert.True(tracker.IsDirty);
        tracker.MarkSaved();
        dataset.NotifyRepresentationModified("target");
        Assert.True(tracker.IsDirty);
        analysis.SetGroundMotion(null, null);
        project.RemoveGroundMotion(dataset);
        tracker.MarkSaved();
        dataset.Name = "Removed";
        Assert.False(tracker.IsDirty);
    }

    [Fact]
    public void SaveAsRebasesPathsAndFailedSaveKeepsPathsAndModifiedState()
    {
        string root = Path.Combine(Path.GetTempPath(), $"usra-motion-{Guid.NewGuid():N}");
        string firstDir = Path.Combine(root, "first");
        string secondDir = Path.Combine(root, "second");
        Directory.CreateDirectory(firstDir);
        Directory.CreateDirectory(secondDir);
        string firstPath = Path.Combine(firstDir, "first.usra");
        string secondPath = Path.Combine(secondDir, "second.usra");
        var (project, dataset, _, _) = MakeProject();
        string expectedMotion = Path.GetFullPath(dataset.MotionFilePath, firstDir);
        try
        {
            Assert.Equal(GroundMotionFileState.Unknown, dataset.GetFileState(project.ProjectDirectory));
            ProjectPersistence.Save(firstPath, project);
            Assert.False(dataset.IsModified);
            Assert.Equal(GroundMotionFileState.Missing, dataset.GetFileState(project.ProjectDirectory));
            Assert.True(project.Cases[0].GetGroundMotionState().HasFlag(GroundMotionInputState.Missing));
            dataset.Name = "Changed";
            Assert.Throws<ArgumentException>(() => ProjectPersistence.Save(secondPath + ".bad", project));
            Assert.Throws<DirectoryNotFoundException>(() => ProjectPersistence.Save(Path.Combine(secondDir, "missing", "project.usra"), project));
            Assert.True(dataset.IsModified);
            Assert.Equal(firstDir, project.ProjectDirectory);
            Assert.Equal(expectedMotion, Path.GetFullPath(dataset.MotionFilePath, firstDir));
            ProjectPersistence.Save(secondPath, project);
            Assert.False(dataset.IsModified);
            Assert.Equal(expectedMotion, Path.GetFullPath(dataset.MotionFilePath, secondDir));
            Assert.False(dataset.Representations.Single(r => r.Identifier == "psd").IsOutdated);
            Assert.False(dataset.Representations.Single(r => r.Identifier == "history").IsOutdated);
            var loaded = ProjectPersistence.Load(secondPath);
            Assert.Equal(expectedMotion, Path.GetFullPath(loaded.GroundMotions[0].MotionFilePath, loaded.ProjectDirectory!));
            Assert.Equal(GroundMotionFileState.Missing, loaded.GroundMotions[0].GetFileState(loaded.ProjectDirectory));
            Assert.False(File.Exists(expectedMotion));
        }
        finally
        {
            File.Delete(firstPath);
            File.Delete(secondPath);
            Directory.Delete(firstDir);
            Directory.Delete(secondDir);
            Directory.Delete(root);
        }
    }

    [Theory]
    [InlineData(AnalysisType.Stochastic)]
    [InlineData(AnalysisType.Fuzzy)]
    [InlineData(AnalysisType.Possrel)]
    [InlineData(AnalysisType.StochasticRvt)]
    public void NewAndLegacyAnalysisTypesRoundTrip(AnalysisType type)
    {
        var project = new ProjectState();
        project.Cases.Add(new AnalysisCase(project, "Case", type));
        var loaded = ProjectPersistence.Deserialize(ProjectPersistence.Serialize(project));
        Assert.Equal(type, Assert.Single(loaded.Cases).AnalysisType);
    }

    private static GroundMotionDataset MakeDataset()
    {
        var dataset = new GroundMotionDataset("motion", "Event", @"motions\event.mot");
        dataset.SetRepresentations(new[] { Target, Psd, History, Comparison });
        return dataset;
    }
    private static (ProjectState, GroundMotionDataset, AnalysisCase, AnalysisCase) MakeProject()
    {
        var project = new ProjectState();
        var dataset = MakeDataset();
        project.AddGroundMotion(dataset);
        var first = new AnalysisCase(project, "MCS", AnalysisType.MonteCarlo);
        var second = new AnalysisCase(project, "Stochastic", AnalysisType.Stochastic);
        project.Cases.Add(first);
        project.Cases.Add(second);
        first.SetGroundMotion("motion", "history");
        second.SetGroundMotion("motion", "psd");
        return (project, dataset, first, second);
    }
}
