using System.IO;
using PureHDF;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

public sealed class MotionFileTests
{
    private static MotionNumericalRepresentation History => new("history", GroundMotionKind.TimeHistory,
        [0, 0.1, 0.25], Acceleration: new double[,] { { 1, 2 }, { -3, 4 }, { 5, -6 } });
    private static MotionNumericalRepresentation Psd => new("psd", GroundMotionKind.PowerSpectralDensity,
        [0, 1, 2], Ordinate: [0, 2, 1]);
    private static MotionNumericalRepresentation Spectrum => new("spectrum", GroundMotionKind.ResponseSpectrum,
        [0, 0.2, 1], Ordinate: [2, 3, 1], DampingRatio: 0.05, SpectrumType: MotionSpectrumType.PseudoAcceleration);

    [Fact]
    public void PublishRoundTripsAllKindsAndPreservesProjectReferencesAcrossSaveAs()
    {
        using var env = new MotionEnvironment();
        var project = env.Project;
        var dataset = env.Dataset;
        var firstPath = MotionFileService.PublishRevision(project, dataset, [History, Psd, Spectrum]);
        Assert.True(File.Exists(firstPath));
        var file = MotionFileService.Read(firstPath, dataset.Identifier);
        Assert.Equal(dataset.Identifier, file.DatasetId);
        Assert.Equal(32, file.RevisionId.Length);
        Assert.Equal(3, file.Representations.Count);
        var history = file.Representations.Single(r => r.Identifier == "history");
        Assert.Equal(History.Abscissa, history.Abscissa);
        Assert.Equal(2, history.Acceleration!.GetLength(1));
        Assert.Equal(-6, history.Acceleration[2, 1]);
        Assert.Equal(Psd.Ordinate, file.Representations.Single(r => r.Identifier == "psd").Ordinate);
        var spectrum = file.Representations.Single(r => r.Identifier == "spectrum");
        Assert.Equal(Spectrum.Ordinate, spectrum.Ordinate);
        Assert.Equal(0.05, spectrum.DampingRatio);
        Assert.Equal(MotionSpectrumType.PseudoAcceleration, spectrum.SpectrumType);
        using (var hdf = H5File.OpenRead(firstPath))
        {
            var group = hdf.Group("representations/r00000000");
            Assert.Contains(group.Dataset("acceleration").Layout.Class, new[] { H5DataLayoutClass.Compact, H5DataLayoutClass.Contiguous });
            Assert.Equal(H5DataTypeClass.FloatingPoint, group.Dataset("acceleration").Type.Class);
            Assert.Equal(8, group.Dataset("acceleration").Type.Size);
            Assert.Equal(new ulong[] { 3, 2 }, group.Dataset("acceleration").Space.Dimensions);
        }
        ProjectPersistence.Save(env.ProjectPath, project);
        string nextDir = Path.Combine(env.Root, "other");
        Directory.CreateDirectory(nextDir);
        string secondProject = Path.Combine(nextDir, "second.usra");
        ProjectPersistence.Save(secondProject, project);
        var loaded = ProjectPersistence.Load(secondProject);
        Assert.Equal(firstPath, Path.GetFullPath(loaded.GroundMotions[0].MotionFilePath, loaded.ProjectDirectory!));
        Assert.Equal(file.RevisionId, loaded.GroundMotions[0].ExpectedRevisionId);
        Assert.Equal("history", loaded.Cases[0].GroundMotionRepresentationId);
        Assert.Equal(file.RevisionId, MotionFileService.Inspect(firstPath, "event", file.RevisionId).RevisionId);
        Assert.Equal(file.RevisionId, MotionFileService.ReadForProject(loaded, loaded.GroundMotions[0], "history", file.RevisionId).RevisionId);
        Assert.Equal(MotionFileProblem.Mismatch, Assert.Throws<MotionFileException>(() => MotionFileService.ReadForProject(loaded, loaded.GroundMotions[0], "missing")).Problem);
        Assert.Equal(MotionFileProblem.Mismatch, Assert.Throws<MotionFileException>(() => MotionFileService.ReadForProject(loaded, loaded.GroundMotions[0], expectedRevisionId: "wrong")).Problem);
    }

    [Fact]
    public void RevisionIsCopyOnWriteAndInvalidOrFailedPublishDoesNotChangeReference()
    {
        using var env = new MotionEnvironment();
        string first = MotionFileService.PublishRevision(env.Project, env.Dataset, [History, Psd, Spectrum]);
        ProjectPersistence.Save(env.ProjectPath, env.Project);
        string oldReference = env.Dataset.MotionFilePath;
        Assert.Throws<InvalidDataException>(() => MotionFileService.PublishRevision(env.Project, env.Dataset, [History with { Abscissa = [0, 0, 1] }]));
        Assert.Equal(oldReference, env.Dataset.MotionFilePath);
        Assert.True(File.Exists(first));
        string second = MotionFileService.PublishRevision(env.Project, env.Dataset, [History with { Acceleration = new double[,] { { 9 }, { 8 }, { 7 } } }]);
        Assert.NotEqual(first, second);
        Assert.Equal(oldReference, ProjectPersistence.Load(env.ProjectPath).GroundMotions[0].MotionFilePath);
        Assert.True(File.Exists(first));
        Assert.Equal(-6, MotionFileService.Read(first).Representations.Single(r => r.Identifier == "history").Acceleration![2, 1]);
        Assert.Equal(9, MotionFileService.Read(second).Representations[0].Acceleration![0, 0]);
        Assert.All(env.Dataset.Representations.Where(r => r.Role == GroundMotionRole.Derived), r => Assert.True(r.IsOutdated));
        Assert.Equal(GroundMotionValidationState.Unknown, env.Dataset.Authoritative!.Validation);
    }

    [Fact]
    public void RepresentationIdentifiersNeedNotBeHdfPaths()
    {
        using var env = new MotionEnvironment();
        var rep = History with { Identifier = "record/\u03b1" };
        env.Dataset.SetRepresentations([new(rep.Identifier, GroundMotionKind.TimeHistory, GroundMotionRole.Authoritative)]);
        string path = MotionFileService.PublishRevision(env.Project, env.Dataset, [rep]);
        Assert.Equal(rep.Identifier, MotionFileService.Read(path).Representations[0].Identifier);
    }

    [Fact]
    public void PublicationFailureDoesNotChangeProjectReferenceOrExistingFile()
    {
        using var env = new MotionEnvironment();
        string existing = MotionFileService.PublishRevision(env.Project, env.Dataset, [History]);
        env.Dataset.MotionFilePath = @"missing\motion.mot";
        string reference = env.Dataset.MotionFilePath;
        Assert.Throws<DirectoryNotFoundException>(() => MotionFileService.PublishRevision(env.Project, env.Dataset, [History]));
        Assert.Equal(reference, env.Dataset.MotionFilePath);
        Assert.True(File.Exists(existing));
        Assert.Equal(-6, MotionFileService.Read(existing).Representations[0].Acceleration![2, 1]);
    }

    [Theory]
    [MemberData(nameof(InvalidData))]
    public void RejectsInvalidNumericalData(MotionNumericalRepresentation rep) =>
        Assert.Throws<InvalidDataException>(() => MotionFileService.Validate(new("event", "revision", [rep])));

    public static IEnumerable<object[]> InvalidData()
    {
        yield return [History with { Abscissa = [0, 0, 1] }];
        yield return [History with { Abscissa = [0, double.NaN, 1] }];
        yield return [History with { Acceleration = new double[2, 2] }];
        yield return [History with { Acceleration = new double[,] { { 0 }, { double.PositiveInfinity }, { 0 } } }];
        yield return [Psd with { Abscissa = [-1, 1, 2] }];
        yield return [Psd with { Ordinate = [0, -0.1, 1] }];
        yield return [Psd with { Ordinate = [0, 1] }];
        yield return [Spectrum with { DampingRatio = null }];
        yield return [Spectrum with { DampingRatio = 1.1 }];
        yield return [Spectrum with { SpectrumType = null }];
    }

    [Fact]
    public void MissingCorruptAndMismatchedFilesDoNotPreventProjectOpen()
    {
        using var env = new MotionEnvironment();
        string path = MotionFileService.PublishRevision(env.Project, env.Dataset, [History]);
        ProjectPersistence.Save(env.ProjectPath, env.Project);
        Assert.Equal(MotionFileProblem.Mismatch, Assert.Throws<MotionFileException>(() => MotionFileService.Read(path, "wrong")).Problem);
        File.WriteAllText(path, "not HDF5");
        Assert.NotNull(ProjectPersistence.Load(env.ProjectPath));
        Assert.Equal(MotionFileProblem.Corrupt, Assert.Throws<MotionFileException>(() => MotionFileService.Read(path)).Problem);
        File.Delete(path);
        Assert.NotNull(ProjectPersistence.Load(env.ProjectPath));
        Assert.Equal(MotionFileProblem.Missing, Assert.Throws<MotionFileException>(() => MotionFileService.Read(path)).Problem);
    }

    [Fact]
    public void UnsupportedVersionAndNoncanonicalUnitsAreRejected()
    {
        using var env = new MotionEnvironment();
        string path = Path.Combine(env.Root, "invalid.mot");
        var root = new H5File
        {
            Attributes = new() { ["format"] = "usra-motion", ["schema_version"] = 2, ["dataset_id"] = "event", ["revision_id"] = "r" }
        };
        root.Write(path);
        Assert.Equal(MotionFileProblem.Unsupported, Assert.Throws<MotionFileException>(() => MotionFileService.Read(path)).Problem);
        root = new H5File
        {
            Attributes = new() { ["format"] = "usra-motion", ["schema_version"] = 1, ["dataset_id"] = "event", ["revision_id"] = "r" },
            ["representations"] = new H5Group
            {
                ["r00000000"] = new H5Group
                {
                    Attributes = new() { ["representation_id"] = "history", ["kind"] = "time_history", ["abscissa_unit"] = "s", ["ordinate_unit"] = "g" },
                    ["time"] = new double[] { 0, 1 }, ["acceleration"] = new double[,] { { 1 }, { 2 } }
                }
            }
        };
        root.Write(path);
        Assert.Equal(MotionFileProblem.Corrupt, Assert.Throws<MotionFileException>(() => MotionFileService.Read(path)).Problem);
    }

    private sealed class MotionEnvironment : IDisposable
    {
        public string Root { get; } = Path.Combine(Path.GetTempPath(), $"usra-mot-{Guid.NewGuid():N}");
        public string ProjectPath => Path.Combine(Root, "project.usra");
        public ProjectState Project { get; } = new();
        public GroundMotionDataset Dataset { get; } = new("event", "Event", @"motions\event.mot");

        public MotionEnvironment()
        {
            Directory.CreateDirectory(Path.Combine(Root, "motions"));
            Dataset.SetRepresentations([
                new("history", GroundMotionKind.TimeHistory, GroundMotionRole.Authoritative),
                new("psd", GroundMotionKind.PowerSpectralDensity, GroundMotionRole.Derived, "history", ProcessingMetadata: "test"),
                new("spectrum", GroundMotionKind.ResponseSpectrum, GroundMotionRole.Derived, "history", ProcessingMetadata: "test")]);
            Project.AddGroundMotion(Dataset);
            var analysis = new AnalysisCase(Project, "Case", AnalysisType.Deterministic);
            Project.Cases.Add(analysis);
            analysis.SetGroundMotion("event", "history");
            ProjectPersistence.Save(ProjectPath, Project);
        }
        public void Dispose() => Directory.Delete(Root, recursive: true);
    }
}
