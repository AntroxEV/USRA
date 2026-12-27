import numpy as np
import pytest
from scipy.io import savemat

from usra.groundmotion import GroundMotion, RepresentationUnavailableError


def test_single_history_round_trip_and_input_is_copied():
    time = np.arange(4, dtype=float) * 0.1
    acceleration = np.array([0.0, 1.0, 0.0, -1.0])
    motion = GroundMotion()

    motion.set_time_history(time, acceleration, acceleration_unit="g")
    time[0] = 20.0
    acceleration[0] = 20.0

    returned_time, returned_acceleration = motion.get_time_history()
    np.testing.assert_allclose(returned_time, [0.0, 0.1, 0.2, 0.3])
    np.testing.assert_allclose(returned_acceleration, [0.0, 1.0, 0.0, -1.0])
    assert motion.acceleration_unit == "g"


def test_multiple_history_retrieval_uses_sample_rows_and_python_indices():
    time = np.arange(4, dtype=float)
    histories = np.column_stack((time, time + 10.0))
    motion = GroundMotion()
    motion.set_time_histories(time, histories)

    returned_time, returned_acceleration = motion.get_time_history(1)
    np.testing.assert_array_equal(returned_time, time)
    np.testing.assert_array_equal(returned_acceleration, time + 10.0)
    np.testing.assert_array_equal(motion.get_time_history(-1)[1], time + 10.0)
    np.testing.assert_array_equal(motion.get_time_histories()[1], histories)
    with pytest.raises(IndexError):
        motion.get_time_history(2)


def test_psd_input_is_retrievable_and_defensively_copied():
    frequency = np.array([0.0, 1.0, 2.0])
    psd = np.array([1.0, 0.5, 0.0])
    motion = GroundMotion()
    motion.set_psd(frequency, psd)

    returned_frequency, returned_psd = motion.get_psd()
    returned_frequency[0] = 99.0
    returned_psd[0] = 99.0
    np.testing.assert_array_equal(motion.get_psd()[0], frequency)
    np.testing.assert_array_equal(motion.get_psd()[1], psd)
    assert motion.source_representation == "psd"


def test_numbered_text_files_are_loaded_in_numeric_order(tmp_path):
    time = np.arange(3, dtype=float) * 0.1
    for number in (10, 2, 1):
        np.savetxt(
            tmp_path / f"record_{number}.txt",
            np.column_stack((time, np.full(time.size, number))),
        )

    motion = GroundMotion.from_file(
        str(tmp_path / "record_*.txt"),
        acceleration_unit="cm/s^2",
    )
    np.testing.assert_array_equal(
        motion.get_time_histories()[1],
        np.column_stack(
            (
                np.ones(time.size),
                np.full(time.size, 2.0),
                np.full(time.size, 10.0),
            )
        ),
    )
    assert motion.acceleration_unit == "cm/s^2"


def test_two_row_text_file_and_explicit_units(tmp_path):
    path = tmp_path / "two_rows.txt"
    np.savetxt(path, np.array([[0.0, 0.1, 0.2], [1.0, 2.0, 3.0]]))

    motion = GroundMotion.from_file(
        path,
        orientation="rows",
        acceleration_unit="m/s^2",
    )
    np.testing.assert_allclose(motion.get_time_history()[0], [0.0, 0.1, 0.2])
    np.testing.assert_allclose(motion.get_time_history()[1], [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="acceleration_unit"):
        GroundMotion.from_file(path)


def test_peer_parser_reconstructs_time_and_uses_declared_units(tmp_path):
    path = tmp_path / "peer.at2"
    path.write_text(
        "PEER NGA RECORD\n"
        "ACCELERATION TIME SERIES IN UNITS OF G\n"
        "NPTS= 4, DT= 0.010 SEC\n"
        "1.0 2.0\n"
        "3.0 4.0\n",
        encoding="utf-8",
    )

    motion = GroundMotion.from_file(path)
    time, acceleration = motion.get_time_history()
    np.testing.assert_allclose(time, [0.0, 0.01, 0.02, 0.03])
    np.testing.assert_array_equal(acceleration, [1.0, 2.0, 3.0, 4.0])
    assert motion.acceleration_unit == "g"


def test_npz_time_history_loading_requires_or_reads_unit(tmp_path):
    path = tmp_path / "motion.npz"
    np.savez(
        path,
        time=np.array([0.0, 0.1, 0.2]),
        acceleration=np.array([1.0, 2.0, 3.0]),
        acceleration_unit=np.array("m/s^2"),
    )

    motion = GroundMotion.from_file(path)
    assert motion.acceleration_unit == "m/s^2"
    np.testing.assert_array_equal(motion.get_time_history()[1], [1.0, 2.0, 3.0])


def test_matlab_time_history_loading_with_compatible_variables(tmp_path):
    path = tmp_path / "motion.mat"
    savemat(
        path,
        {
            "time": np.array([0.0, 0.1, 0.2]),
            "acceleration": np.array([1.0, 2.0, 3.0]),
            "acceleration_unit": "g",
        },
    )

    motion = GroundMotion.from_file(path)
    assert motion.acceleration_unit == "g"
    np.testing.assert_array_equal(motion.get_time_history()[1], [1.0, 2.0, 3.0])


def test_psd_calculation_is_cached_and_invalidated_on_source_replacement(monkeypatch):
    import usra.groundmotion as motion_module

    original = motion_module.acc2psd
    calls = []

    def counted(matrix):
        calls.append(matrix.copy())
        return original(matrix)

    monkeypatch.setattr(motion_module, "acc2psd", counted)
    time = np.arange(4, dtype=float) * 0.1
    motion = GroundMotion()
    motion.set_time_history(time, np.array([0.0, 1.0, 0.0, -1.0]))

    first = motion.get_psd()
    second = motion.get_psd()
    assert len(calls) == 1
    np.testing.assert_array_equal(first[0], second[0])
    np.testing.assert_array_equal(first[1], second[1])

    motion.set_time_history(time, np.array([1.0, 1.0, 0.0, 0.0]))
    third = motion.get_psd()
    assert len(calls) == 2
    assert not np.array_equal(first[1], third[1])


def test_psd_calculation_and_source_arrays_cannot_be_mutated_externally():
    time = np.arange(4, dtype=float) * 0.1
    motion = GroundMotion()
    motion.set_time_history(time, np.array([0.0, 1.0, 0.0, -1.0]))
    frequency, psd = motion.get_psd()
    frequency[:] = -1
    psd[:] = -1
    np.testing.assert_array_equal(motion.get_psd()[0] >= 0, True)
    np.testing.assert_array_equal(motion.get_psd()[1] >= 0, True)

    histories_time, histories = motion.get_time_histories()
    histories_time[:] = -1
    histories[:] = -1
    assert motion.get_time_history()[0][0] == 0.0
    assert motion.get_time_history()[1][1] == 1.0


def test_stochastic_generation_is_seeded_and_returns_separate_motion():
    frequency = np.arange(6, dtype=float)
    psd = np.array([0.0, 1.0, 0.8, 0.5, 0.2, 0.0])
    source = GroundMotion()
    source.set_psd(
        frequency,
        psd,
        frequency_unit="Hz",
        density_unit="per_hz",
        acceleration_unit="g",
    )
    time = np.arange(8, dtype=float) * 0.1

    generated_a = source.generate_time_histories(2, time, seed=42)
    generated_b = source.generate_time_histories(2, time, seed=42)

    assert source.source_representation == "psd"
    assert generated_a is not source
    assert generated_a.provenance["source"]["origin"] == "stochastic_generation"
    np.testing.assert_array_equal(
        generated_a.get_time_histories()[1],
        generated_b.get_time_histories()[1],
    )
    assert generated_a.get_time_histories()[1].shape == (time.size, 2)


def test_unavailable_representation_is_distinct_from_invalid_index():
    motion = GroundMotion()
    with pytest.raises(RepresentationUnavailableError):
        motion.get_time_history()
    motion.set_time_history([0.0, 1.0], [0.0, 1.0])
    with pytest.raises(IndexError):
        motion.get_time_history(1)


def test_uniform_sampling_is_required_for_psd_estimation():
    motion = GroundMotion()
    motion.set_time_history([0.0, 0.1, 0.21], [0.0, 1.0, 0.0])
    with pytest.raises(ValueError, match="uniformly sampled"):
        motion.get_psd()
