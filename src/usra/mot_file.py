"""Read, write, and convert USRA numerical ``.mot`` files."""

from dataclasses import dataclass, field
import hashlib
import os
from pathlib import Path
import sys
import tempfile
import unicodedata
from uuid import uuid4

import h5py
import numpy as np

from .GroundMotion import GroundMotion


_FORMAT = "usra-motion"
_SCHEMA_VERSION = 1
_MAX_SAMPLES = 10_000_000
_MAX_ELEMENTS = 50_000_000
_MAX_REPRESENTATIONS = 10_000
_TWO_PI = 2.0 * np.pi
_ACCELERATION_TO_SI = {
    "m/s^2": 1.0,
    "cm/s^2": 0.01,
    "g": 9.80665,
}


@dataclass
class TimeHistory:
    """A time history in seconds and metres per second squared."""

    identifier: str
    time: np.ndarray
    acceleration: np.ndarray


@dataclass
class PowerSpectralDensity:
    """A one-sided PSD in Hz and (m/s^2)^2/Hz."""

    identifier: str
    frequency: np.ndarray
    psd: np.ndarray


@dataclass
class ResponseSpectrum:
    """A response spectrum in seconds and metres per second squared."""

    identifier: str
    period: np.ndarray
    spectral_acceleration: np.ndarray
    damping_ratio: float
    spectrum_type: str


Representation = TimeHistory | PowerSpectralDensity | ResponseSpectrum


@dataclass
class MotionFile:
    """Numerical representations belonging to one dataset and revision."""

    dataset_id: str
    revision_id: str
    representations: list[Representation]
    _source_fingerprint: str | None = field(default=None, repr=False, compare=False)


def read_mot(
    path,
    *,
    expected_dataset_id=None,
    expected_revision_id=None,
) -> MotionFile:
    """Read and validate a version 1 USRA numerical motion file."""
    with h5py.File(path, "r") as file:
        if _read_text(file.attrs, "format") != _FORMAT:
            raise ValueError("not a USRA motion file")
        version = _read_int32(file.attrs, "schema_version")
        if version != _SCHEMA_VERSION:
            raise ValueError(f"unsupported motion schema version {version}")

        dataset_id = _read_text(file.attrs, "dataset_id")
        revision_id = _read_text(file.attrs, "revision_id")
        _validate_identifier(dataset_id, "dataset")
        _validate_identifier(revision_id, "revision")
        if expected_dataset_id is not None and dataset_id != expected_dataset_id:
            raise ValueError("motion dataset identifier does not match the expected value")
        if expected_revision_id is not None and revision_id != expected_revision_id:
            raise ValueError("motion revision identifier does not match the expected value")

        group = file["representations"]
        if not isinstance(group, h5py.Group):
            raise ValueError("representations must be an HDF5 group")
        names = list(group.keys())
        if len(names) > _MAX_REPRESENTATIONS:
            raise ValueError("too many representations")

        representations = []
        identifiers = set()
        for name in names:
            representation_group = group[name]
            if not isinstance(representation_group, h5py.Group):
                raise ValueError("representation entry is not a group")
            identifier = _read_text(representation_group.attrs, "representation_id")
            _validate_identifier(identifier, "representation")
            if identifier in identifiers:
                raise ValueError("duplicate numerical representation identifier")
            identifiers.add(identifier)
            kind = _read_text(representation_group.attrs, "kind")

            if kind == "time_history":
                _require_units(representation_group, "s", "m/s^2")
                time = _read_vector(representation_group, "time")
                acceleration = _read_matrix(
                    representation_group, "acceleration", time.size
                )
                representation = TimeHistory(identifier, time, acceleration)
            elif kind == "psd":
                _require_units(representation_group, "Hz", "(m/s^2)^2/Hz")
                if _read_text(representation_group.attrs, "sidedness") != "one-sided":
                    raise ValueError("unsupported PSD sidedness")
                frequency = _read_vector(representation_group, "frequency")
                psd = _read_vector(representation_group, "psd")
                representation = PowerSpectralDensity(identifier, frequency, psd)
            elif kind == "response_spectrum":
                _require_units(representation_group, "s", "m/s^2")
                spectrum_type = _read_text(
                    representation_group.attrs, "spectrum_type"
                )
                period = _read_vector(representation_group, "period")
                spectral_acceleration = _read_vector(
                    representation_group, "spectral_acceleration"
                )
                damping_ratio = _read_float64(
                    representation_group.attrs, "damping_ratio"
                )
                representation = ResponseSpectrum(
                    identifier,
                    period,
                    spectral_acceleration,
                    damping_ratio,
                    spectrum_type,
                )
            else:
                raise ValueError(f"unknown representation kind {kind!r}")
            representations.append(representation)

    result = MotionFile(dataset_id, revision_id, representations)
    _validate_motion_file(result)
    result._source_fingerprint = _fingerprint(result)
    return result


def write_mot(
    path,
    motion_file: MotionFile,
    *,
    overwrite: bool = False,
    revision_id: str | None = None,
) -> str:
    """Atomically write a motion file and return its published revision ID.

    Data changed after reading an existing file receive a new revision unless
    an explicit new ``revision_id`` is supplied. Unchanged data retain theirs.
    """
    if not isinstance(motion_file, MotionFile):
        raise TypeError("motion_file must be a MotionFile")
    _validate_motion_file(motion_file)
    fingerprint = _fingerprint(motion_file)
    changed = (
        motion_file._source_fingerprint is not None
        and fingerprint != motion_file._source_fingerprint
    )
    if revision_id is not None:
        _validate_identifier(revision_id, "revision")
        if changed and revision_id == motion_file.revision_id:
            raise ValueError("modified numerical data require a new revision identifier")
        published_revision = revision_id
    elif changed:
        published_revision = uuid4().hex
    else:
        published_revision = motion_file.revision_id

    _validate_identifier(published_revision, "revision")
    destination = Path(path)
    directory = destination.parent
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.", suffix=".tmp", dir=directory
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        _write_hdf5(temporary, motion_file, published_revision)
        written = read_mot(
            temporary,
            expected_dataset_id=motion_file.dataset_id,
            expected_revision_id=published_revision,
        )
        if _fingerprint(written) != fingerprint:
            raise OSError("written motion file does not match the validated data")

        if overwrite:
            os.replace(temporary, destination)
        else:
            os.link(temporary, destination)

        motion_file.revision_id = published_revision
        motion_file._source_fingerprint = fingerprint
        return published_revision
    finally:
        temporary.unlink(missing_ok=True)


def to_ground_motion(
    motion_file: MotionFile,
    representation_id: str | None = None,
    *,
    acceleration_unit: str = "m/s^2",
    frequency_unit: str = "Hz",
    density_unit: str = "per_hz",
) -> GroundMotion:
    """Convert one selected ``.mot`` representation to a ``GroundMotion``.

    ``GroundMotion`` cannot hold response spectra. No representation is marked
    authoritative in a ``.mot`` file; selection only chooses returned data.
    """
    _validate_motion_file(motion_file)
    if not motion_file.representations:
        raise ValueError("motion file contains no numerical representations")
    if representation_id is None:
        if len(motion_file.representations) != 1:
            raise ValueError("representation_id is required when multiple representations exist")
        representation = motion_file.representations[0]
    else:
        matches = [
            item
            for item in motion_file.representations
            if item.identifier == representation_id
        ]
        if not matches:
            raise ValueError(f"unknown representation identifier {representation_id!r}")
        representation = matches[0]

    acceleration_unit = _normalize_acceleration_unit(acceleration_unit)
    acceleration_factor = _ACCELERATION_TO_SI[acceleration_unit]
    provenance = {
        "representation": _kind_name(representation),
        "origin": "mot_file",
        "dataset_id": motion_file.dataset_id,
        "revision_id": motion_file.revision_id,
        "representation_id": representation.identifier,
    }
    motion = GroundMotion()
    if isinstance(representation, TimeHistory):
        motion.set_time_histories(
            representation.time,
            representation.acceleration / acceleration_factor,
            acceleration_unit=acceleration_unit,
            provenance=provenance,
        )
    elif isinstance(representation, PowerSpectralDensity):
        frequency_unit = _normalize_frequency_unit(frequency_unit)
        density_unit = _normalize_density_unit(density_unit)
        frequency = representation.frequency.copy()
        if frequency_unit == "rad/s":
            frequency *= _TWO_PI
        psd = representation.psd / acceleration_factor**2
        if density_unit == "per_rad_s":
            psd = psd / _TWO_PI
        motion.set_psd(
            frequency,
            psd,
            frequency_unit=frequency_unit,
            density_unit=density_unit,
            acceleration_unit=acceleration_unit,
            provenance=provenance,
        )
    else:
        raise ValueError("response spectra cannot be represented by GroundMotion")
    return motion


def from_ground_motion(
    motion: GroundMotion,
    *,
    dataset_id: str,
    revision_id: str,
    representation_id: str,
    acceleration_unit: str | None = None,
) -> MotionFile:
    """Convert a ``GroundMotion`` to one canonical, identified representation.

    Dataset, revision, and representation IDs are explicit: conversion alone
    does not create a revision.
    """
    if not isinstance(motion, GroundMotion):
        raise TypeError("motion must be a GroundMotion")
    _validate_identifier(dataset_id, "dataset")
    _validate_identifier(revision_id, "revision")
    _validate_identifier(representation_id, "representation")

    actual_unit = motion.acceleration_unit
    supplied_unit = (
        _normalize_acceleration_unit(acceleration_unit)
        if acceleration_unit is not None
        else None
    )
    if actual_unit is not None:
        actual_unit = _normalize_acceleration_unit(actual_unit)
        if supplied_unit is not None and supplied_unit != actual_unit:
            raise ValueError("acceleration_unit does not match the GroundMotion unit")
    else:
        actual_unit = supplied_unit
    if actual_unit is None:
        raise ValueError("acceleration unit is unknown; provide acceleration_unit")
    factor = _ACCELERATION_TO_SI[actual_unit]

    if motion.source_representation == "time_history":
        time, acceleration = motion.get_time_histories()
        representation: Representation = TimeHistory(
            representation_id, time, acceleration * factor
        )
    elif motion.source_representation == "psd":
        frequency_unit = _normalize_frequency_unit(motion.frequency_unit)
        density_unit = _normalize_density_unit(motion.psd_density_unit)
        frequency, psd = motion.get_psd()
        if frequency_unit == "rad/s":
            frequency = frequency / _TWO_PI
        if density_unit == "per_rad_s":
            psd = psd * _TWO_PI
        representation = PowerSpectralDensity(
            representation_id,
            frequency,
            psd * factor**2,
        )
    else:
        raise ValueError("GroundMotion has no supported source representation")

    return MotionFile(dataset_id, revision_id, [representation])


def _write_hdf5(path: Path, motion_file: MotionFile, revision_id: str) -> None:
    utf8 = h5py.string_dtype(encoding="utf-8")
    with h5py.File(path, "w") as file:
        file.attrs.create("format", _FORMAT, dtype=utf8)
        file.attrs.create(
            "schema_version", np.int32(_SCHEMA_VERSION), dtype=np.dtype("<i4")
        )
        file.attrs.create("dataset_id", motion_file.dataset_id, dtype=utf8)
        file.attrs.create("revision_id", revision_id, dtype=utf8)
        representations = file.create_group("representations")
        for index, representation in enumerate(motion_file.representations):
            group = representations.create_group(f"r{index:08d}")
            group.attrs.create(
                "representation_id", representation.identifier, dtype=utf8
            )
            if isinstance(representation, TimeHistory):
                group.attrs.create("kind", "time_history", dtype=utf8)
                group.attrs.create("abscissa_unit", "s", dtype=utf8)
                group.attrs.create("ordinate_unit", "m/s^2", dtype=utf8)
                group.create_dataset("time", data=_float_array(representation.time))
                group.create_dataset(
                    "acceleration", data=_history_array(representation.acceleration)
                )
            elif isinstance(representation, PowerSpectralDensity):
                group.attrs.create("kind", "psd", dtype=utf8)
                group.attrs.create("abscissa_unit", "Hz", dtype=utf8)
                group.attrs.create(
                    "ordinate_unit", "(m/s^2)^2/Hz", dtype=utf8
                )
                group.attrs.create("sidedness", "one-sided", dtype=utf8)
                group.create_dataset(
                    "frequency", data=_float_array(representation.frequency)
                )
                group.create_dataset("psd", data=_float_array(representation.psd))
            else:
                group.attrs.create("kind", "response_spectrum", dtype=utf8)
                group.attrs.create("abscissa_unit", "s", dtype=utf8)
                group.attrs.create("ordinate_unit", "m/s^2", dtype=utf8)
                group.attrs.create(
                    "damping_ratio",
                    np.float64(representation.damping_ratio),
                    dtype=np.dtype("<f8"),
                )
                group.attrs.create(
                    "spectrum_type", representation.spectrum_type, dtype=utf8
                )
                group.create_dataset(
                    "period", data=_float_array(representation.period)
                )
                group.create_dataset(
                    "spectral_acceleration",
                    data=_float_array(representation.spectral_acceleration),
                )


def _validate_motion_file(motion_file: MotionFile) -> None:
    _validate_identifier(motion_file.dataset_id, "dataset")
    _validate_identifier(motion_file.revision_id, "revision")
    if not isinstance(motion_file.representations, (list, tuple)):
        raise ValueError("representations must be a list or tuple")
    if len(motion_file.representations) > _MAX_REPRESENTATIONS:
        raise ValueError("too many representations")
    identifiers = set()
    for representation in motion_file.representations:
        if not isinstance(
            representation, (TimeHistory, PowerSpectralDensity, ResponseSpectrum)
        ):
            raise ValueError("unknown numerical representation")
        _validate_identifier(representation.identifier, "representation")
        if representation.identifier in identifiers:
            raise ValueError("duplicate numerical representation identifier")
        identifiers.add(representation.identifier)

        if isinstance(representation, TimeHistory):
            time = _abscissa(representation.time, "time", allow_negative=True)
            acceleration = _history_array(representation.acceleration)
            if acceleration.shape[0] != time.size or acceleration.shape[1] < 1:
                raise ValueError("invalid time-history dimensions")
            if acceleration.size > _MAX_ELEMENTS:
                raise ValueError("time-history acceleration exceeds size limits")
            if not np.all(np.isfinite(acceleration)):
                raise ValueError("acceleration must be finite")
        elif isinstance(representation, PowerSpectralDensity):
            frequency = _abscissa(
                representation.frequency, "frequency", allow_negative=False
            )
            psd = _vector(representation.psd, "PSD")
            if psd.size != frequency.size:
                raise ValueError("frequency and PSD lengths differ")
            if np.any(psd < 0):
                raise ValueError("PSD ordinates must be nonnegative")
        else:
            period = _abscissa(
                representation.period, "period", allow_negative=False
            )
            spectral_acceleration = _vector(
                representation.spectral_acceleration, "spectral acceleration"
            )
            if spectral_acceleration.size != period.size:
                raise ValueError("period and response-spectrum lengths differ")
            if np.any(spectral_acceleration < 0):
                raise ValueError(
                    "response-spectrum ordinates must be nonnegative"
                )
            damping = _scalar_float(representation.damping_ratio, "damping_ratio")
            if not 0 <= damping <= 1:
                raise ValueError("damping_ratio must be between 0 and 1")
            if representation.spectrum_type not in (
                "pseudo_acceleration",
                "absolute_acceleration",
            ):
                raise ValueError("unsupported response spectrum type")


def _abscissa(values, name: str, *, allow_negative: bool) -> np.ndarray:
    result = _vector(values, name)
    if result.size < 2 or result.size > _MAX_SAMPLES:
        raise ValueError(f"{name} must contain between 2 and {_MAX_SAMPLES} samples")
    if np.any(np.diff(result) <= 0):
        raise ValueError(f"{name} must be strictly increasing")
    if not allow_negative and result[0] < 0:
        raise ValueError(f"{name} values must be nonnegative")
    return result


def _vector(values, name: str) -> np.ndarray:
    result = _float_array(values)
    if result.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    if result.size == 0 or not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain finite values")
    return result


def _history_array(values) -> np.ndarray:
    result = _float_array(values)
    if result.ndim == 1:
        result = result.reshape(-1, 1)
    if result.ndim != 2:
        raise ValueError("acceleration must have shape (samples, realizations)")
    if 0 in result.shape or any(size > _MAX_SAMPLES for size in result.shape):
        raise ValueError("invalid time-history acceleration dimensions")
    return result


def _float_array(values) -> np.ndarray:
    source = np.asarray(values)
    if source.dtype.kind not in "fiu":
        raise ValueError("numerical arrays must contain real numbers")
    return np.ascontiguousarray(source, dtype="<f8")


def _scalar_float(value, name: str) -> float:
    result = np.asarray(value)
    if result.ndim != 0 or result.dtype.kind not in "fiu":
        raise ValueError(f"{name} must be a scalar number")
    numeric = float(result)
    if not np.isfinite(numeric):
        raise ValueError(f"{name} must be finite")
    return numeric


def _read_numeric(dataset, rank: int) -> np.ndarray:
    if not isinstance(dataset, h5py.Dataset):
        raise ValueError("numerical entry is not an HDF5 dataset")
    dtype = dataset.dtype
    if (
        dtype.kind != "f"
        or dtype.itemsize != 8
        or dtype.byteorder == ">"
        or (dtype.byteorder == "=" and sys.byteorder != "little")
        or dataset.ndim != rank
        or dataset.chunks is not None
        or dataset.compression is not None
    ):
        raise ValueError("numerical datasets must be contiguous little-endian float64")
    if any(size == 0 or size > _MAX_SAMPLES for size in dataset.shape):
        raise ValueError("numerical dataset exceeds sample limits")
    count = int(np.prod(dataset.shape, dtype=np.int64))
    if count > _MAX_ELEMENTS:
        raise ValueError("numerical dataset exceeds element limits")
    return np.asarray(dataset[()], dtype="<f8")


def _read_vector(group: h5py.Group, name: str) -> np.ndarray:
    return _read_numeric(group[name], 1)


def _read_matrix(group: h5py.Group, name: str, rows: int) -> np.ndarray:
    result = _read_numeric(group[name], 2)
    if result.shape[0] != rows:
        raise ValueError("time and acceleration sample counts differ")
    return result


def _read_text(attributes, name: str) -> str:
    if name not in attributes:
        raise ValueError(f"missing required attribute {name!r}")
    attribute = attributes.get_id(name)
    string_type = h5py.check_string_dtype(attribute.dtype)
    if attribute.shape != () or string_type is None or string_type.encoding != "utf-8":
        raise ValueError(f"attribute {name!r} must be a scalar UTF-8 string")
    value = attributes[name]
    if isinstance(value, bytes):
        value = value.decode("utf-8")
    if not isinstance(value, str):
        raise ValueError(f"attribute {name!r} must be a scalar UTF-8 string")
    return value


def _read_int32(attributes, name: str) -> int:
    if name not in attributes:
        raise ValueError(f"missing required attribute {name!r}")
    value = np.asarray(attributes[name])
    if value.shape != () or value.dtype.kind != "i" or value.dtype.itemsize != 4:
        raise ValueError(f"attribute {name!r} must be a scalar int32")
    return int(value)


def _read_float64(attributes, name: str) -> float:
    if name not in attributes:
        raise ValueError(f"missing required attribute {name!r}")
    value = np.asarray(attributes[name])
    if (
        value.shape != ()
        or value.dtype.kind != "f"
        or value.dtype.itemsize != 8
        or value.dtype.byteorder == ">"
        or (value.dtype.byteorder == "=" and sys.byteorder != "little")
    ):
        raise ValueError(f"attribute {name!r} must be a scalar float64")
    result = float(value)
    if not np.isfinite(result):
        raise ValueError(f"attribute {name!r} must be finite")
    return result


def _require_units(group: h5py.Group, abscissa: str, ordinate: str) -> None:
    if (
        _read_text(group.attrs, "abscissa_unit") != abscissa
        or _read_text(group.attrs, "ordinate_unit") != ordinate
    ):
        raise ValueError("noncanonical or missing numerical units")


def _validate_identifier(value: str, description: str) -> None:
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(unicodedata.category(character) == "Cc" for character in value)
    ):
        raise ValueError(f"invalid {description} identifier")


def _normalize_acceleration_unit(unit: str) -> str:
    if not isinstance(unit, str):
        raise ValueError("acceleration unit must be 'g', 'cm/s^2', or 'm/s^2'")
    normalized = unit.strip().lower().replace(" ", "")
    aliases = {
        "g": "g",
        "cm/s2": "cm/s^2",
        "cm/s^2": "cm/s^2",
        "cm/sec2": "cm/s^2",
        "cm/sec^2": "cm/s^2",
        "m/s2": "m/s^2",
        "m/s^2": "m/s^2",
        "m/sec2": "m/s^2",
        "m/sec^2": "m/s^2",
    }
    try:
        return aliases[normalized]
    except KeyError:
        raise ValueError(
            "acceleration unit must be 'g', 'cm/s^2', or 'm/s^2'"
        ) from None


def _normalize_frequency_unit(unit: str | None) -> str:
    if unit is None:
        raise ValueError("frequency unit is unknown")
    normalized = str(unit).lower()
    if normalized not in ("hz", "rad/s"):
        raise ValueError("frequency unit must be 'Hz' or 'rad/s'")
    return normalized


def _normalize_density_unit(unit: str | None) -> str:
    if unit is None:
        raise ValueError("PSD density unit is unknown")
    normalized = str(unit).lower()
    if normalized not in ("per_hz", "per_rad_s"):
        raise ValueError("PSD density unit must be 'per_hz' or 'per_rad_s'")
    return normalized


def _kind_name(representation: Representation) -> str:
    if isinstance(representation, TimeHistory):
        return "time_history"
    return "psd"


def _fingerprint(motion_file: MotionFile) -> str:
    digest = hashlib.sha256()

    def add_text(value: str) -> None:
        encoded = value.encode("utf-8")
        digest.update(len(encoded).to_bytes(8, "little"))
        digest.update(encoded)

    def add_array(values) -> None:
        array = _float_array(values)
        digest.update(array.ndim.to_bytes(4, "little"))
        for size in array.shape:
            digest.update(size.to_bytes(8, "little"))
        digest.update(memoryview(array).cast("B"))

    add_text(motion_file.dataset_id)
    for representation in motion_file.representations:
        add_text(representation.identifier)
        if isinstance(representation, TimeHistory):
            add_text("time_history")
            add_array(representation.time)
            add_array(_history_array(representation.acceleration))
        elif isinstance(representation, PowerSpectralDensity):
            add_text("psd")
            add_array(representation.frequency)
            add_array(representation.psd)
        else:
            add_text("response_spectrum")
            add_array(representation.period)
            add_array(representation.spectral_acceleration)
            digest.update(np.asarray(representation.damping_ratio, dtype="<f8").tobytes())
            add_text(representation.spectrum_type)
    return digest.hexdigest()
