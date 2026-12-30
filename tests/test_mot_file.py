import h5py
import numpy as np
import pytest

from usra.GroundMotion import GroundMotion
from usra.mot_file import (
    MotionFile,
    PowerSpectralDensity,
    ResponseSpectrum,
    TimeHistory,
    from_ground_motion,
    read_mot,
    to_ground_motion,
    write_mot,
)


def _sample_file():
    return MotionFile(
        "event-α",
        "revision-1",
        [
            TimeHistory(
                "history/α",
                np.array([0.0, 0.1, 0.25]),
                np.array([[1.0, 2.0], [-3.0, 4.0], [5.0, -6.0]]),
            ),
            PowerSpectralDensity(
                "psd",
                np.array([0.0, 1.0, 2.0]),
                np.array([0.0, 2.0, 1.0]),
            ),
            ResponseSpectrum(
                "spectrum",
                np.array([0.0, 0.2, 1.0]),
                np.array([2.0, 3.0, 1.0]),
                0.05,
                "pseudo_acceleration",
            ),
        ],
    )


def test_mot_round_trip_preserves_all_representations_and_schema_types(tmp_path):
    path = tmp_path / "event.mot"
    motion_file = _sample_file()

    assert write_mot(path, motion_file) == "revision-1"
    loaded = read_mot(
        path, expected_dataset_id="event-α", expected_revision_id="revision-1"
    )

    assert loaded.dataset_id == "event-α"
    assert loaded.revision_id == "revision-1"
    assert [item.identifier for item in loaded.representations] == [
        "history/α",
        "psd",
        "spectrum",
    ]
    history = loaded.representations[0]
    assert isinstance(history, TimeHistory)
    np.testing.assert_array_equal(
        history.acceleration,
        [[1.0, 2.0], [-3.0, 4.0], [5.0, -6.0]],
    )
    spectrum_representation = loaded.representations[2]
    assert isinstance(spectrum_representation, ResponseSpectrum)
    assert spectrum_representation.damping_ratio == 0.05
    assert spectrum_representation.spectrum_type == "pseudo_acceleration"

    with h5py.File(path, "r") as file:
        assert file.attrs["schema_version"].dtype == np.dtype("int32")
        string_dtype = h5py.check_string_dtype(
            file.attrs.get_id("dataset_id").dtype
        )
        assert string_dtype is not None and string_dtype.encoding == "utf-8"
        group = file["representations/r00000000"]
        assert isinstance(group, h5py.Group)
        acceleration = group["acceleration"]
        assert isinstance(acceleration, h5py.Dataset)
        assert acceleration.dtype == np.dtype("<f8")
        assert acceleration.shape == (3, 2)
        assert acceleration.chunks is None
        assert acceleration.compression is None
        spectrum = file["representations/r00000002"]
        assert isinstance(spectrum, h5py.Group)
        assert spectrum.attrs["damping_ratio"].dtype == np.dtype("<f8")


def test_mot_selection_is_explicit_for_multiple_representations(tmp_path):
    motion_file = _sample_file()
    path = tmp_path / "event.mot"
    write_mot(path, motion_file)
    loaded = read_mot(path)

    with pytest.raises(ValueError, match="representation_id"):
        to_ground_motion(loaded)
    motion = to_ground_motion(
        loaded, "history/α", acceleration_unit="cm/s^2"
    )

    assert motion.source_representation == "time_history"
    assert motion.acceleration_unit == "cm/s^2"
    np.testing.assert_array_equal(
        motion.get_time_histories()[1],
        np.array([[1.0, 2.0], [-3.0, 4.0], [5.0, -6.0]]) * 100.0,
    )
    assert [item.identifier for item in loaded.representations] == [
        "history/α",
        "psd",
        "spectrum",
    ]
    assert loaded.revision_id == "revision-1"


def test_response_spectrum_requires_a_selection_but_is_not_a_ground_motion():
    motion_file = MotionFile(
        "event",
        "revision",
        [
            ResponseSpectrum(
                "spectrum",
                np.array([0.0, 1.0]),
                np.array([2.0, 3.0]),
                0.05,
                "absolute_acceleration",
            )
        ],
    )

    with pytest.raises(ValueError, match="response spectra"):
        to_ground_motion(motion_file)


def test_psd_converts_acceleration_frequency_and_density_units():
    motion_file = MotionFile(
        "event",
        "revision",
        [
            PowerSpectralDensity(
                "psd", np.array([0.0, 1.0]), np.array([2.0, 4.0])
            )
        ],
    )

    motion = to_ground_motion(
        motion_file,
        acceleration_unit="g",
        frequency_unit="rad/s",
        density_unit="per_rad_s",
    )
    frequency, psd = motion.get_psd()
    np.testing.assert_allclose(frequency, [0.0, 2.0 * np.pi])
    np.testing.assert_allclose(
        psd, np.array([2.0, 4.0]) / (9.80665**2 * 2.0 * np.pi)
    )
    assert motion.frequency_unit == "rad/s"
    assert motion.psd_density_unit == "per_rad_s"

    restored = from_ground_motion(
        motion,
        dataset_id="event",
        revision_id="revision",
        representation_id="psd",
    )
    restored_psd = restored.representations[0]
    assert isinstance(restored_psd, PowerSpectralDensity)
    np.testing.assert_allclose(restored_psd.frequency, [0.0, 1.0])
    np.testing.assert_allclose(restored_psd.psd, [2.0, 4.0])


def test_derived_ground_motion_psd_converts_per_radian_density_to_mot():
    motion = GroundMotion()
    motion.set_psd(
        [0.0, 1.0, 2.0],
        [1.0, 2.0, 3.0],
        frequency_unit="Hz",
        density_unit="per_rad_s",
        acceleration_unit="cm/s^2",
    )

    converted = from_ground_motion(
        motion,
        dataset_id="event",
        revision_id="revision",
        representation_id="derived",
    )
    converted_psd = converted.representations[0]
    assert isinstance(converted_psd, PowerSpectralDensity)
    np.testing.assert_allclose(
        converted_psd.psd,
        np.array([1.0, 2.0, 3.0]) * (0.01**2) * (2.0 * np.pi),
    )
    restored = to_ground_motion(
        converted,
        acceleration_unit="cm/s^2",
        density_unit="per_rad_s",
    )
    np.testing.assert_allclose(restored.get_psd()[1], [1.0, 2.0, 3.0])


def test_ground_motion_conversion_requires_known_acceleration_units():
    motion = GroundMotion()
    motion.set_time_history([0.0, 1.0], [1.0, 2.0])
    with pytest.raises(ValueError, match="acceleration unit is unknown"):
        from_ground_motion(
            motion,
            dataset_id="event",
            revision_id="revision",
            representation_id="history",
        )

    converted = from_ground_motion(
        motion,
        dataset_id="event",
        revision_id="revision",
        representation_id="history",
        acceleration_unit="g",
    )
    converted_history = converted.representations[0]
    assert isinstance(converted_history, TimeHistory)
    np.testing.assert_allclose(
        converted_history.acceleration[:, 0], np.array([1.0, 2.0]) * 9.80665
    )


def test_reading_preserves_revision_and_modified_data_gets_a_new_one(tmp_path):
    original_path = tmp_path / "original.mot"
    unchanged_path = tmp_path / "copy.mot"
    modified_path = tmp_path / "modified.mot"
    write_mot(original_path, _sample_file())

    loaded = read_mot(original_path)
    assert write_mot(unchanged_path, loaded) == "revision-1"
    history = loaded.representations[0]
    assert isinstance(history, TimeHistory)
    history.acceleration[0, 0] += 1.0

    new_revision = write_mot(modified_path, loaded)
    assert new_revision != "revision-1"
    assert read_mot(modified_path).revision_id == new_revision
    assert read_mot(original_path).revision_id == "revision-1"
    with pytest.raises(FileExistsError):
        write_mot(original_path, loaded)


def test_modified_data_cannot_reuse_its_revision_id(tmp_path):
    path = tmp_path / "event.mot"
    write_mot(path, _sample_file())
    loaded = read_mot(path)
    history = loaded.representations[0]
    assert isinstance(history, TimeHistory)
    history.acceleration[0, 0] += 1.0

    with pytest.raises(ValueError, match="new revision"):
        write_mot(tmp_path / "modified.mot", loaded, revision_id="revision-1")


def test_overwrite_replaces_only_after_validating_modified_data(tmp_path):
    path = tmp_path / "event.mot"
    write_mot(path, _sample_file())
    loaded = read_mot(path)
    history = loaded.representations[0]
    assert isinstance(history, TimeHistory)
    history.acceleration[0, 0] = np.nan

    with pytest.raises(ValueError, match="finite"):
        write_mot(path, loaded, overwrite=True)
    unchanged = read_mot(path)
    assert unchanged.revision_id == "revision-1"
    unchanged_history = unchanged.representations[0]
    assert isinstance(unchanged_history, TimeHistory)
    assert unchanged_history.acceleration[0, 0] == 1.0

    history.acceleration[0, 0] = 9.0
    revision = write_mot(path, loaded, overwrite=True)
    replaced = read_mot(path)
    assert replaced.revision_id == revision
    assert replaced.revision_id != "revision-1"
    replaced_history = replaced.representations[0]
    assert isinstance(replaced_history, TimeHistory)
    assert replaced_history.acceleration[0, 0] == 9.0


@pytest.mark.parametrize(
    "motion_file",
    [
        MotionFile(
            "event",
            "revision",
            [
                TimeHistory(
                    "h", np.array([0.0, 0.0]), np.array([[1.0], [2.0]])
                )
            ],
        ),
        MotionFile(
            "event",
            "revision",
            [
                PowerSpectralDensity(
                    "p", np.array([0.0, 1.0]), np.array([0.0, -1.0])
                )
            ],
        ),
        MotionFile(
            "event",
            "revision",
            [
                ResponseSpectrum(
                    "s",
                    np.array([0.0, 1.0]),
                    np.array([1.0, 2.0]),
                    1.1,
                    "pseudo_acceleration",
                )
            ],
        ),
        MotionFile(
            "event",
            "revision",
            [
                TimeHistory(
                    "same", np.array([0.0, 1.0]), np.array([[1.0], [2.0]])
                ),
                PowerSpectralDensity(
                    "same", np.array([0.0, 1.0]), np.array([1.0, 2.0])
                ),
            ],
        ),
    ],
)
def test_invalid_data_is_rejected_before_creating_a_file(tmp_path, motion_file):
    path = tmp_path / "invalid.mot"

    with pytest.raises(ValueError):
        write_mot(path, motion_file)

    assert not path.exists()


def test_read_rejects_wrong_schema_version_and_expected_identifiers(tmp_path):
    path = tmp_path / "event.mot"
    write_mot(path, _sample_file())

    with pytest.raises(ValueError, match="dataset identifier"):
        read_mot(path, expected_dataset_id="another")
    with pytest.raises(ValueError, match="revision identifier"):
        read_mot(path, expected_revision_id="another")

    with h5py.File(path, "r+") as file:
        file.attrs.modify("schema_version", np.int32(2))
    with pytest.raises(ValueError, match="unsupported motion schema version"):
        read_mot(path)
