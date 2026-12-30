using System.IO;
using System.Text.Json.Nodes;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

public sealed class MotionImportTests
{
    [Fact]
    public void CsvEnsemblePreservesColumnsAndConvertsUnits()
    {
        string path = Write("0,1,-2\n0.1,3,4\n0.3,5,6\n");
        try
        {
            var rep = MotionImport.Read(path, "a", new(GroundMotionKind.TimeHistory, MotionImportFormat.Delimited, MotionAccelerationUnit.Gravity));
            Assert.Equal(new[] { 0.0, 0.1, 0.3 }, rep.Abscissa);
            Assert.Equal(2, rep.Acceleration!.GetLength(1));
            Assert.Equal(-19.6133, rep.Acceleration[0, 1], 8);
            Assert.Equal(58.8399, rep.Acceleration[2, 1], 8);
        }
        finally { File.Delete(path); }
    }

    [Fact]
    public void PeerReadsHeaderAndAllValues()
    {
        string path = Write("PEER record\nACCELERATION IN G\nNPTS= 4, DT= 1.0D-2 SEC\n1 2\n-3 4\n");
        try
        {
            var rep = MotionImport.Read(path, "peer", new(GroundMotionKind.TimeHistory, MotionImportFormat.PeerAt2, MotionAccelerationUnit.Gravity));
            Assert.Equal(new[] { 0.0, 0.01, 0.02, 0.03 }, rep.Abscissa);
            Assert.Equal(-29.41995, rep.Acceleration![2, 0], 8);
        }
        finally { File.Delete(path); }
    }

    [Theory]
    [InlineData("0 1\n1 2 3\n")]
    [InlineData("0,1\n1,\n")]
    [InlineData("0 1\n0 2\n")]
    [InlineData("0 NaN\n1 2\n")]
    public void MalformedTablesAreRejected(string text)
    {
        string path = Write(text);
        try { Assert.Throws<InvalidDataException>(() => MotionImport.Read(path, "a", new(GroundMotionKind.TimeHistory, MotionImportFormat.Delimited, MotionAccelerationUnit.Gravity))); }
        finally { File.Delete(path); }
    }

    [Theory]
    [InlineData("NPTS= 2, DT= 0.1 SEC\n1 2 3\n")]
    [InlineData("NPTS= 2, DT= 0.1 SEC\n1 xyz\n")]
    [InlineData("NPTS= 3, DT= 0.1 SEC\n1 2\n")]
    public void PeerDoesNotDiscardInvalidOrExtraValues(string text)
    {
        string path = Write(text);
        try { Assert.Throws<InvalidDataException>(() => MotionImport.Read(path, "a", new(GroundMotionKind.TimeHistory, MotionImportFormat.PeerAt2, MotionAccelerationUnit.Gravity))); }
        finally { File.Delete(path); }
    }

    [Fact]
    public void SpectrumAndPsdUseExplicitConventionAndSquaredUnitScaling()
    {
        string path = Write("0 1\n1 2\n");
        try
        {
            var psd = MotionImport.Read(path, "p", new(GroundMotionKind.PowerSpectralDensity, MotionImportFormat.Delimited, MotionAccelerationUnit.CentimetresPerSecondSquared));
            Assert.Equal(0.0001, psd.Ordinate![0], 10);
            var spectrum = MotionImport.Read(path, "s", new(GroundMotionKind.ResponseSpectrum, MotionImportFormat.Delimited, MotionAccelerationUnit.CentimetresPerSecondSquared, MotionSpectrumType.AbsoluteAcceleration, 0.05));
            Assert.Equal(0.02, spectrum.Ordinate![1], 10);
            Assert.Equal(MotionSpectrumType.AbsoluteAcceleration, spectrum.SpectrumType);
            Assert.Throws<InvalidDataException>(() => MotionImport.Read(path, "s", new(GroundMotionKind.ResponseSpectrum, MotionImportFormat.Delimited, MotionAccelerationUnit.Gravity)));
            Assert.Throws<InvalidDataException>(() => MotionImport.Read(path, "h", new(GroundMotionKind.TimeHistory, MotionImportFormat.Delimited, MotionAccelerationUnit.Gravity, MotionSpectrumType.AbsoluteAcceleration, 0.05)));
        }
        finally { File.Delete(path); }
    }

    [Fact]
    public void ProjectPersistsExpectedRevisionAndDetectsReplacement()
    {
        string root = Path.Combine(Path.GetTempPath(), "usra-import-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(root);
        try
        {
            var project = new ProjectState();
            var dataset = new GroundMotionDataset("event", "Event", "event.mot");
            dataset.SetRepresentations([new("h", GroundMotionKind.TimeHistory, GroundMotionRole.Authoritative)]);
            project.AddGroundMotion(dataset);
            string projectPath = Path.Combine(root, "project.usra");
            ProjectPersistence.Save(projectPath, project);
            var rep = new MotionNumericalRepresentation("h", GroundMotionKind.TimeHistory, [0, 1], Acceleration: new double[,] { { 1 }, { 2 } });
            string first = MotionFileService.PublishRevision(project, dataset, [rep]);
            string revision = dataset.ExpectedRevisionId!;
            ProjectPersistence.Save(projectPath, project);
            string next = MotionFileService.PublishRevision(project, dataset, [rep]);
            File.Copy(next, first, true);
            var loaded = ProjectPersistence.Load(projectPath);
            Assert.Equal(revision, loaded.GroundMotions[0].ExpectedRevisionId);
            Assert.Equal(MotionFileProblem.Mismatch, Assert.Throws<MotionFileException>(() => MotionFileService.ReadForProject(loaded, loaded.GroundMotions[0], "h")).Problem);
            var legacy = JsonNode.Parse(File.ReadAllText(projectPath))!.AsObject();
            legacy["schemaVersion"] = 2;
            legacy["groundMotions"]![0]!.AsObject().Remove("expectedRevisionId");
            Assert.Null(ProjectPersistence.Deserialize(legacy.ToJsonString()).GroundMotions[0].ExpectedRevisionId);
        }
        finally { Directory.Delete(root, true); }
    }

    private static string Write(string text)
    {
        string path = Path.Combine(Path.GetTempPath(), $"usra-import-{Guid.NewGuid():N}.txt");
        File.WriteAllText(path, text);
        return path;
    }
}
