using System.Globalization;
using System.IO;
using System.Text.Json;
using System.Text.Json.Nodes;
using USRA.Desktop;

namespace USRA.Desktop.Tests;

public class ProjectPersistenceTests
{
    [Fact]
    public void CompleteProjectRoundTripPreservesMaterialsProfileCasesAndDatasets()
    {
        ProjectState original = CreateProject();
        string json = ProjectPersistence.Serialize(original);

        using JsonDocument document = JsonDocument.Parse(json);
        Assert.Equal("usra-project", document.RootElement.GetProperty("format").GetString());
        Assert.Equal(3, document.RootElement.GetProperty("schemaVersion").GetInt32());
        ProjectState loaded = ProjectPersistence.Deserialize(json);

        Assert.Equal("River site", loaded.Name);
        Assert.Equal("Persistence test", loaded.Description);
        Assert.Collection(loaded.SoilProfile.Materials,
            material => AssertMaterial(material, "soil-a", "Shared soil", false, 1850.5, 230.25, 0.045, "#ABCDEF", 101.5, 0.35, "curve-a"),
            material => AssertMaterial(material, "soil-b", "Other soil", false, 1700, 160, 0.08, "#765432", null, null, null),
            material => AssertMaterial(material, "rock", "Bedrock", true, 2500, 1000, 0.02, "#112233", null, null, "rock-curve"));

        var materials = loaded.SoilProfile.Materials;
        Assert.Collection(loaded.SoilProfile.Layers,
            layer => { Assert.Equal("Layer 2", layer.Identifier); AssertThickness(layer, 7.25); Assert.Same(materials[0], layer.Material); },
            layer => { Assert.Equal("Layer 1", layer.Identifier); AssertThickness(layer, 2.5); Assert.Same(materials[0], layer.Material); },
            layer => { Assert.Equal("Layer 3", layer.Identifier); AssertThickness(layer, 1.75); Assert.Same(materials[1], layer.Material); });
        Assert.Same(materials[0], loaded.SoilProfile.Layers[0].Material);
        Assert.Same(loaded.SoilProfile.Layers[0].Material, loaded.SoilProfile.Layers[1].Material);
        Assert.Same(materials[2], loaded.SoilProfile.Bedrock.Material);
        Assert.Equal("rock", loaded.SoilProfile.Bedrock.MaterialIdentifier);

        Assert.Collection(loaded.Cases,
            analysisCase =>
            {
                Assert.Equal("Case 1", analysisCase.Identifier);
                Assert.Equal("First", analysisCase.Name);
                Assert.Equal(AnalysisType.MonteCarlo, analysisCase.AnalysisType);
                Assert.Equal(BedrockBoundary.Rigid, analysisCase.Boundary);
                Assert.Same(loaded.SoilProfile, analysisCase.SoilProfile);
                Assert.Collection(analysisCase.LayerSettings,
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[0], LayerAnalysisModel.EquivalentLinear, true, 4),
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[1], LayerAnalysisModel.Linear, false, 2),
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[2], LayerAnalysisModel.Linear, false, 1));
            },
            analysisCase =>
            {
                Assert.Equal("Case 2", analysisCase.Identifier);
                Assert.Equal("Second", analysisCase.Name);
                Assert.Equal(AnalysisType.StochasticRvt, analysisCase.AnalysisType);
                Assert.Equal(BedrockBoundary.Elastic, analysisCase.Boundary);
                Assert.Collection(analysisCase.LayerSettings,
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[0], LayerAnalysisModel.Linear, false, 1),
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[1], LayerAnalysisModel.EquivalentLinear, true, 3),
                    setting => AssertSetting(setting, loaded.SoilProfile.Layers[2], LayerAnalysisModel.Linear, false, 1));
            });
        Assert.Collection(loaded.ExternalDatasets,
            dataset => Assert.Equal(new ExternalDatasetReference("motion-1", "motion", @"..\motions\event.mot", "provider"), dataset),
            dataset => Assert.Equal(new ExternalDatasetReference("database-1", "geotechnical", @"C:\data\site.datb"), dataset));
        Assert.Equal(new GeotechnicalDataset("geo-1", "Borehole", "soil-a"), Assert.Single(loaded.GeotechnicalDatasets));
    }

    [Fact]
    public void NewIdentifiersAfterLoadingDoNotReuseDeletedIdentifiers()
    {
        var original = CreateProject();
        var removedLayer = original.SoilProfile.CreateLayer();
        original.SoilProfile.Layers.Add(removedLayer);
        original.SoilProfile.Layers.Remove(removedLayer);
        var removedCase = new AnalysisCase(original, "Removed", AnalysisType.Deterministic);
        original.Cases.Add(removedCase);
        original.Cases.Remove(removedCase);

        var loaded = RoundTrip(original);
        var nextLayer = loaded.SoilProfile.CreateLayer();
        Assert.Equal("Layer 5", nextLayer.Identifier);
        Assert.DoesNotContain(loaded.SoilProfile.Layers, layer => layer.Identifier == nextLayer.Identifier);
        loaded.SoilProfile.Layers.Add(nextLayer);
        var nextCase = new AnalysisCase(loaded, "Next", AnalysisType.Deterministic);
        Assert.Equal("Case 4", nextCase.Identifier);
        Assert.DoesNotContain(loaded.Cases, analysisCase => analysisCase.Identifier == nextCase.Identifier);
    }

    [Fact]
    public void NewIdentifiersSkipExistingIdsWhenPersistedCountersAreBehind()
    {
        var json = Document(CreateProject());
        json["nextCaseNumber"] = 1;
        json["soilProfile"]!["nextLayerNumber"] = 1;
        var loaded = ProjectPersistence.Deserialize(json.ToJsonString());

        Assert.Equal("Layer 4", loaded.SoilProfile.CreateLayer().Identifier);
        Assert.Equal("Case 3", new AnalysisCase(loaded, "Next", AnalysisType.Deterministic).Identifier);
    }

    [Fact]
    public void NumbersAreSerializedIndependentlyOfCurrentCulture()
    {
        CultureInfo originalCulture = CultureInfo.CurrentCulture;
        try
        {
            CultureInfo.CurrentCulture = CultureInfo.GetCultureInfo("fr-FR");
            var project = CreateProject();
            Assert.Equal("7,25", project.SoilProfile.Layers[0].Thickness);
            string json = ProjectPersistence.Serialize(project);
            using var document = JsonDocument.Parse(json);
            var layer = document.RootElement.GetProperty("soilProfile").GetProperty("layers")[0];
            Assert.Equal(JsonValueKind.Number, layer.GetProperty("thicknessM").ValueKind);
            Assert.Equal("7.25", layer.GetProperty("thicknessM").GetRawText());
            Assert.Equal("1850.5", document.RootElement.GetProperty("materials")[0].GetProperty("densityKgPerM3").GetRawText());

            CultureInfo.CurrentCulture = CultureInfo.GetCultureInfo("en-US");
            var loaded = ProjectPersistence.Deserialize(json);
            Assert.Equal("7.25", loaded.SoilProfile.Layers[0].Thickness);
            AssertThickness(loaded.SoilProfile.Layers[0], 7.25);
            Assert.Equal(1850.5, loaded.SoilProfile.Materials[0].Density);

            CultureInfo.CurrentCulture = CultureInfo.GetCultureInfo("fr-FR");
            Assert.Equal("7,25", ProjectPersistence.Deserialize(json).SoilProfile.Layers[0].Thickness);
        }
        finally
        {
            CultureInfo.CurrentCulture = originalCulture;
        }
    }

    [Theory]
    [InlineData("")]
    [InlineData("{")]
    [InlineData("not json")]
    [InlineData("[]")]
    public void InvalidJsonOrRootIsRejected(string json)
    {
        Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(json));
    }

    [Theory]
    [InlineData("material")]
    [InlineData("layer")]
    [InlineData("case")]
    [InlineData("dataset")]
    public void DuplicateIdentifiersAreRejected(string kind)
    {
        var document = Document(CreateProject());
        switch (kind)
        {
            case "material": document["materials"]![1]!["id"] = "soil-a"; break;
            case "layer": document["soilProfile"]!["layers"]![1]!["id"] = "Layer 2"; break;
            case "case": document["analysisCases"]![1]!["id"] = "Case 1"; break;
            case "dataset": document["externalDatasets"]![1]!["id"] = "motion-1"; break;
        }
        var error = Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(document.ToJsonString()));
        Assert.Contains("Duplicate", error.Message);
        Assert.Contains(kind, error.Message, StringComparison.OrdinalIgnoreCase);
    }

    [Theory]
    [InlineData("")]
    [InlineData(" ")]
    [InlineData(" invalid")]
    [InlineData("invalid\nidentifier")]
    public void InvalidIdentifiersAreRejected(string id)
    {
        var document = Document(CreateProject());
        document["materials"]![0]!["id"] = id;
        var error = Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(document.ToJsonString()));
        Assert.Contains("identifier", error.Message, StringComparison.OrdinalIgnoreCase);
    }

    [Theory]
    [InlineData("density")]
    [InlineData("velocity")]
    [InlineData("damping")]
    [InlineData("pressure")]
    [InlineData("exponent")]
    [InlineData("thickness")]
    [InlineData("sublayers")]
    public void InvalidNumericalValuesAreRejected(string field)
    {
        var document = Document(CreateProject());
        switch (field)
        {
            case "density": document["materials"]![0]!["densityKgPerM3"] = 0; break;
            case "velocity": document["materials"]![0]!["referenceVelocityMPerS"] = -1; break;
            case "damping": document["materials"]![0]!["dampingRatio"] = 1.1; break;
            case "pressure": document["materials"]![0]!["pressureVelocity"]!["referencePressureKpa"] = 0; break;
            case "exponent": document["materials"]![0]!["pressureVelocity"]!["exponent"] = -0.1; break;
            case "thickness": document["soilProfile"]!["layers"]![0]!["thicknessM"] = -1; break;
            case "sublayers": document["analysisCases"]![0]!["layerSettings"]![0]!["sublayers"] = 0; break;
        }
        Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(document.ToJsonString()));
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void MissingMaterialReferencesAreRejected(bool bedrock)
    {
        var document = Document(CreateProject());
        if (bedrock) document["soilProfile"]!["bedrock"]!["materialId"] = "missing-material";
        else document["soilProfile"]!["layers"]![0]!["materialId"] = "missing-material";
        var error = Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(document.ToJsonString()));
        Assert.Contains("missing-material", error.Message);
        Assert.Contains(bedrock ? "Bedrock" : "Layer", error.Message);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(4)]
    public void UnsupportedSchemaVersionsAreRejected(int version)
    {
        var document = Document(CreateProject());
        document["schemaVersion"] = version;
        var error = Assert.Throws<InvalidDataException>(() => ProjectPersistence.Deserialize(document.ToJsonString()));
        Assert.Contains("Unsupported project schema version", error.Message);
    }

    [Fact]
    public void OmittedOptionalDatasetCollectionsLoadAsEmpty()
    {
        var document = Document(CreateProject());
        document.Remove("externalDatasets");
        document.Remove("geotechnicalDatasets");
        var loaded = ProjectPersistence.Deserialize(document.ToJsonString());
        Assert.Empty(loaded.ExternalDatasets);
        Assert.Empty(loaded.GeotechnicalDatasets);
    }

    [Theory]
    [InlineData("")]
    [InlineData("-1")]
    [InlineData("NaN")]
    public void InvalidEditableThicknessCannotBeSerialized(string thickness)
    {
        var project = CreateProject();
        project.SoilProfile.Layers[0].Thickness = thickness;
        var error = Assert.Throws<InvalidDataException>(() => ProjectPersistence.Serialize(project));
        Assert.Contains("thickness", error.Message);
    }

    private static ProjectState CreateProject()
    {
        var project = new ProjectState { Name = "River site", Description = "Persistence test" };
        var profile = project.SoilProfile;
        profile.Materials.Clear();
        var soil = new SoilMaterial("soil-a", "Shared soil", 1850.5, 230.25, 0.045, "#ABCDEF", new(101.5, 0.35), "curve-a", false);
        var other = new SoilMaterial("soil-b", "Other soil", 1700, 160, 0.08, "#765432", isBuiltIn: false);
        var rock = new SoilMaterial("rock", "Bedrock", 2500, 1000, 0.02, "#112233", constitutiveRelationship: "rock-curve", isBuiltIn: true);
        profile.Materials.Add(soil);
        profile.Materials.Add(other);
        profile.Materials.Add(rock);
        profile.Bedrock.Material = rock;

        var first = profile.CreateLayer();
        first.Material = soil;
        first.Thickness = 2.5.ToString(CultureInfo.CurrentCulture);
        profile.Layers.Add(first);
        var second = profile.CreateLayer();
        second.Material = soil;
        second.Thickness = 7.25.ToString(CultureInfo.CurrentCulture);
        profile.Layers.Insert(0, second);
        var third = profile.CreateLayer();
        third.Material = other;
        third.Thickness = 1.75.ToString(CultureInfo.CurrentCulture);
        profile.Layers.Add(third);

        var firstCase = new AnalysisCase(project, "First", AnalysisType.MonteCarlo) { Boundary = BedrockBoundary.Rigid };
        project.Cases.Add(firstCase);
        firstCase.LayerSettings[0].Model = LayerAnalysisModel.EquivalentLinear;
        firstCase.LayerSettings[0].PressureDependent = true;
        firstCase.LayerSettings[0].Sublayers = "4";
        firstCase.LayerSettings[1].Sublayers = "2";
        var secondCase = new AnalysisCase(project, "Second", AnalysisType.StochasticRvt) { Boundary = BedrockBoundary.Elastic };
        project.Cases.Add(secondCase);
        secondCase.LayerSettings[1].Model = LayerAnalysisModel.EquivalentLinear;
        secondCase.LayerSettings[1].PressureDependent = true;
        secondCase.LayerSettings[1].Sublayers = "3";
        project.ExternalDatasets.Add(new ExternalDatasetReference("motion-1", "motion", @"..\motions\event.mot", "provider"));
        project.ExternalDatasets.Add(new ExternalDatasetReference("database-1", "geotechnical", @"C:\data\site.datb"));
        project.GeotechnicalDatasets.Add(new GeotechnicalDataset("geo-1", "Borehole", "soil-a"));
        return project;
    }

    private static ProjectState RoundTrip(ProjectState project) => ProjectPersistence.Deserialize(ProjectPersistence.Serialize(project));
    private static JsonObject Document(ProjectState project) => JsonNode.Parse(ProjectPersistence.Serialize(project))!.AsObject();

    private static void AssertThickness(SoilLayer layer, double expected)
    {
        Assert.True(ProfileProperties.TryNumber(layer.Thickness, false, out var actual));
        Assert.Equal(expected, actual);
    }

    private static void AssertSetting(CaseLayerSettings setting, SoilLayer layer, LayerAnalysisModel model, bool pressureDependent, int sublayers)
    {
        Assert.Same(layer, setting.Layer);
        Assert.Equal(model, setting.Model);
        Assert.Equal(pressureDependent, setting.PressureDependent);
        Assert.True(setting.TrySublayers(out int actual));
        Assert.Equal(sublayers, actual);
    }

    private static void AssertMaterial(SoilMaterial material, string id, string name, bool isBuiltIn, double density,
        double velocity, double damping, string color, double? pressure, double? exponent, string? curve)
    {
        Assert.Equal(id, material.Identifier);
        Assert.Equal(name, material.Name);
        Assert.Equal(isBuiltIn, material.IsBuiltIn);
        Assert.Equal(density, material.Density);
        Assert.Equal(velocity, material.ReferenceVelocity);
        Assert.Equal(damping, material.Damping);
        Assert.Equal(color, material.Color);
        Assert.Equal(pressure, material.PressureVelocity?.ReferencePressure);
        Assert.Equal(exponent, material.PressureVelocity?.Exponent);
        Assert.Equal(curve, material.ConstitutiveRelationship);
    }
}
