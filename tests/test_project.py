from uuid import UUID

import numpy as np
import pytest

from usra.GroundMotion import GroundMotion
from usra.SiteResponseAnalysis import SRA, SiteResponseAnalysis
from usra.SoilProfile import SoilProfile
from usra.SolverSettings import SolverSettings
from usra.USRAProject import USRAProject


def _motion():
    motion = GroundMotion()
    motion.set_time_history([0.0, 0.1, 0.2], [1.0, 2.0, 3.0])
    return motion


def test_project_profile_and_result_invalidation():
    project = USRAProject("Project")
    assert project.name == "Project"
    assert project.get_soilprofile() is None
    assert project.get_cases() == []
    assert project.current_case is None
    assert (project.next_layer_number, project.next_case_number) == (1, 1)

    profile = SoilProfile("Initial")
    project = USRAProject("Project", profile)
    assert project.get_soilprofile() is profile
    project.results["case"] = object()
    project.set_soilprofile(profile)
    assert not project.results_outdated
    replacement = SoilProfile("Replacement")
    project.set_soilprofile(replacement)
    assert project.get_soilprofile() is replacement
    assert project.results_outdated
    assert "case" in project.results
    with pytest.raises(TypeError):
        project.set_soilprofile(None)  # pyright: ignore[reportArgumentType]


def test_case_identifiers_names_selection_and_restoration():
    project = USRAProject("Project")
    first = project.add_case("First")
    second = project.add_case("Second")
    restored = project.add_case("Restored", case_id="Case 42")
    assert UUID(first).hex == first
    assert UUID(second).hex == second
    assert first != second
    assert restored == "Case 42"
    assert project.get_case_id("First") == first
    assert project.get_cases() == [first, second, restored]
    project.set_current_case("Second")
    assert project.current_case == "Second"
    with pytest.raises(ValueError, match="unknown case"):
        project.set_current_case("missing")
    assert project.current_case == "Second"
    with pytest.raises(ValueError, match="already exists"):
        project.add_case("First")
    with pytest.raises(ValueError, match="identifier"):
        project.add_case("Duplicate ID", case_id="Case 42")
    with pytest.raises(ValueError, match="identifier"):
        project.add_case("Invalid ID", case_id=" invalid ")
    assert project.next_case_number == 1
    project.next_case_number = 45
    project.next_layer_number = 12
    assert (project.next_case_number, project.next_layer_number) == (45, 12)
    for invalid in (0, True, 2_147_483_647):
        with pytest.raises(ValueError, match="naming counter"):
            project.next_case_number = invalid
    assert project.next_case_number == 45


def test_case_settings_are_independent():
    project = USRAProject("Project")
    project.add_case("First")
    project.add_case("Second")
    first = project.get_case_solver_settings("First")
    second = project.get_case_solver_settings("Second")
    assert first is not second
    first.loops = 7
    assert second.loops == SolverSettings().loops

    settings = SolverSettings(loops=25)
    project.set_solver_settings(settings, "First")
    project.set_solver_settings(settings, "Second")
    settings.loops = 1
    project.get_case_solver_settings("First").loops = 4
    assert project.get_case_solver_settings("Second").loops == 25
    with pytest.raises(TypeError):
        project.set_solver_settings(object(), "First")  # pyright: ignore[reportArgumentType]


def test_motion_roles_relationships_and_no_copy():
    project = USRAProject("Project")
    source = _motion()
    derived = _motion()
    external = _motion()
    source_id = project.add_groundmotion(source, "source", motion_id="dataset-1")
    derived_id = project.add_groundmotion(
        derived, "derived", role="derived", source_id=source_id, motion_id="rep-1"
    )
    external_id = project.add_groundmotion(external, "external", role="external")
    assert UUID(external_id).hex == external_id
    assert len({source_id, derived_id, external_id}) == 3
    assert project.get_groundmotion_id("source") == source_id
    assert project.get_groundmotion("source") is source
    assert project.get_groundmotion("derived") is derived
    assert project.get_groundmotion_role("source") == "authoritative"
    assert project.get_groundmotion_role("derived") == "derived"
    assert project.get_groundmotion_role("external") == "external"
    assert project.get_groundmotion_source_id("derived") == source_id
    assert project.get_groundmotion_source_id("external") is None
    np.testing.assert_array_equal(source.get_time_history()[1], [1.0, 2.0, 3.0])

    with pytest.raises(ValueError, match="already exists"):
        project.add_groundmotion(_motion(), "source")
    with pytest.raises(ValueError, match="identifier"):
        project.add_groundmotion(_motion(), "duplicate ID", motion_id=source_id)
    with pytest.raises(ValueError, match="role"):
        project.add_groundmotion(_motion(), "invalid role", role="comparison")
    with pytest.raises(ValueError, match="existing source"):
        project.add_groundmotion(_motion(), "no source", role="derived")
    with pytest.raises(ValueError, match="existing source"):
        project.add_groundmotion(_motion(), "unknown source", role="derived", source_id="missing")
    with pytest.raises(ValueError, match="authoritative"):
        project.add_groundmotion(_motion(), "external source", role="derived", source_id=external_id)
    with pytest.raises(ValueError, match="only derived"):
        project.add_groundmotion(_motion(), "external with source", role="external", source_id=source_id)
    child_id = project.add_groundmotion(_motion(), "child", role="derived", source_id=derived_id)
    assert child_id != derived_id
    assert project.get_groundmotion_source_id("child") == derived_id
    assert project.get_groundmotion_role("source") == "authoritative"


def test_case_assignment_requires_authoritative_and_preserves_input():
    project = USRAProject("Project")
    project.add_case("First")
    project.add_case("Second")
    source = _motion()
    source_id = project.add_groundmotion(source, "source")
    project.add_groundmotion(_motion(), "derived", role="derived", source_id=source_id)
    project.add_groundmotion(_motion(), "external", role="external")
    with pytest.raises(ValueError, match="no ground motion"):
        project.get_case_groundmotion("First")
    project.set_case_groundmotion("First", "source")
    project.set_case_groundmotion("Second", "source")
    for rejected in ("derived", "external"):
        with pytest.raises(ValueError, match="authoritative"):
            project.set_case_groundmotion("First", rejected)
    assert project.get_case_groundmotion("First") is source
    assert project.get_case_groundmotion("Second") is source


def test_case_changes_mark_existing_results_outdated():
    project = USRAProject("Project")
    project.add_case("Case")
    project.add_groundmotion(_motion(), "Motion")
    project.results["Case"] = object()
    project.set_case_groundmotion("Case", "Motion")
    assert project.results_outdated
    project.results_outdated = False
    project.set_solver_settings(SolverSettings(), "Case")
    assert project.results_outdated


def test_analysis_from_project_and_independent_constructor():
    profile = SoilProfile("Profile")
    project = USRAProject("Project", profile)
    project.add_case("Case")
    motion = _motion()
    project.add_groundmotion(motion, "Motion")
    project.set_case_groundmotion("Case", "Motion")
    project.set_solver_settings(SolverSettings(loops=31), "Case")
    analysis = SiteResponseAnalysis.from_project(project, "Case")
    assert isinstance(analysis, SRA)
    assert analysis.soil_profile is profile
    assert analysis.ground_motion is motion
    assert analysis.solver_settings is project.get_case_solver_settings("Case")
    assert analysis.solver_settings.loops == 31
    ordinary = SRA(profile, motion, SolverSettings())
    assert ordinary.ground_motion is motion

    with pytest.raises(ValueError, match="no soil profile"):
        SRA.from_project(USRAProject("Empty"), "Case")
    project.add_case("Unassigned")
    with pytest.raises(ValueError, match="no ground motion"):
        SRA.from_project(project, "Unassigned")
    with pytest.raises(ValueError, match="unknown case"):
        SRA.from_project(project, "Missing")
