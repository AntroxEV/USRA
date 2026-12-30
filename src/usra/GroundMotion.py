"""
USRA - Uncertainty Site Response Analysis

https://antroxev.github.io/USRAWEB/

Author: Alessandro Tombari
Version: 0.1.0
License: Apache-2.0
"""

from copy import deepcopy
import glob
import operator
from pathlib import Path
import re

import numpy as np
from scipy.io import loadmat

from .acc2psd import acc2psd
from .qsth_generation import qsth_generation



class GroundMotion:
    """A motion with one authoritative time-history or PSD representation.

    Acceleration arrays use samples on rows and realizations on columns.
    Array-based input may omit ``acceleration_unit``; in that case its unit is
    explicitly recorded as unknown rather than assumed.
    """

    def __init__(self):
        self._source_representation = None
        self._time = None
        self._acceleration = None
        self._frequency = None
        self._psd = None
        self._acceleration_unit = None
        self._frequency_unit = None
        self._psd_density_unit = None
        self._source_provenance = None
        self._cache = {}

    @property
    def source_representation(self):
        """The authoritative source name, or ``None`` when unset."""
        return self._source_representation

    @property
    def acceleration_unit(self):
        """The acceleration unit, or ``None`` when it is unspecified."""
        return self._acceleration_unit

    @property
    def frequency_unit(self):
        """Frequency unit for a stored or calculated PSD, if available."""
        if self._source_representation == "psd":
            return self._frequency_unit
        cached = self._cache.get("psd:acc2psd")
        return None if cached is None else cached[2]["frequency_unit"]

    @property
    def psd_density_unit(self):
        """PSD density convention for a stored or calculated PSD, if available."""
        if self._source_representation == "psd":
            return self._psd_density_unit
        cached = self._cache.get("psd:acc2psd")
        return None if cached is None else cached[2]["density_unit"]

    @property
    def provenance(self):
        """Return a defensive copy of source and derived provenance."""
        derived = {}
        for name, value in self._cache.items():
            if name.startswith("psd:"):
                derived["psd"] = deepcopy(value[2])
        return {
            "source": deepcopy(self._source_provenance),
            "derived": derived,
        }

    def set_time_history(
        self,
        time,
        acceleration,
        *,
        acceleration_unit=None,
        provenance=None,
    ):
        """Set a single history or an ensemble sharing one time grid."""
        times = np.asarray(time, dtype=float)
        values = np.asarray(acceleration, dtype=float)
        if times.ndim != 1 or times.size < 2:
            raise ValueError("time must be a one-dimensional array of at least 2 samples")
        if not np.all(np.isfinite(times)):
            raise ValueError("time values must be finite")
        increments = np.diff(times)
        if np.any(increments <= 0):
            raise ValueError("time values must be strictly increasing")
        if values.ndim == 1:
            values = values[:, np.newaxis]
        if values.ndim != 2 or values.shape[0] != times.size:
            raise ValueError(
                "acceleration must have one row per time sample and one column per history"
            )
        if values.shape[1] == 0:
            raise ValueError("at least one acceleration history is required")
        if not np.all(np.isfinite(values)):
            raise ValueError("acceleration values must be finite")

        self._clear_source()
        self._source_representation = "time_history"
        self._time = times.copy()
        self._acceleration = values.copy()
        self._acceleration_unit = _normalize_unit(acceleration_unit)
        self._source_provenance = deepcopy(
            provenance
            if provenance is not None
            else {"representation": "time_history", "origin": "user"}
        )

    def set_time_histories(
        self,
        time,
        accelerations,
        *,
        acceleration_unit=None,
        provenance=None,
    ):
        """Set an ensemble of histories on a shared time grid."""
        self.set_time_history(
            time,
            accelerations,
            acceleration_unit=acceleration_unit,
            provenance=provenance,
        )

    def set_psd(
        self,
        frequency,
        psd,
        *,
        frequency_unit="Hz",
        density_unit="per_hz",
        acceleration_unit=None,
        provenance=None,
    ):
        """Set a one-sided PSD and its frequency/density unit conventions."""
        frequencies = np.asarray(frequency, dtype=float)
        values = np.asarray(psd, dtype=float)
        if frequencies.ndim != 1 or frequencies.size < 2:
            raise ValueError(
                "frequency must be a one-dimensional array of at least 2 samples"
            )
        if values.ndim != 1 or values.size != frequencies.size:
            raise ValueError("frequency and psd must be one-dimensional and equal length")
        if not np.all(np.isfinite(frequencies)) or not np.all(np.isfinite(values)):
            raise ValueError("frequency and PSD values must be finite")
        if np.any(frequencies < 0) or np.any(np.diff(frequencies) <= 0):
            raise ValueError("frequency values must be nonnegative and strictly increasing")
        tolerance = 1e-12 * max(1.0, float(np.max(np.abs(values))))
        if np.any(values < -tolerance):
            raise ValueError("PSD values must be nonnegative")
        values = np.maximum(values, 0.0)

        frequency_unit = str(frequency_unit).lower()
        if frequency_unit not in ("hz", "rad/s"):
            raise ValueError("frequency_unit must be 'Hz' or 'rad/s'")
        density_unit = str(density_unit).lower()
        if density_unit not in ("per_hz", "per_rad_s"):
            raise ValueError("density_unit must be 'per_hz' or 'per_rad_s'")

        self._clear_source()
        self._source_representation = "psd"
        self._frequency = frequencies.copy()
        self._psd = values.copy()
        self._frequency_unit = frequency_unit
        self._psd_density_unit = density_unit
        self._acceleration_unit = _normalize_unit(acceleration_unit)
        self._source_provenance = deepcopy(
            provenance
            if provenance is not None
            else {"representation": "psd", "origin": "user"}
        )

    def get_time_history(self, index=0):
        """Return copies of ``(time, acceleration)`` for one realization."""
        self._require_source()
        if self._source_representation != "time_history":
            raise RepresentationUnavailableError(
                "time histories are not available from this PSD source; "
                "call generate_time_histories()"
            )
        try:
            history_index = operator.index(index)
        except TypeError:
            raise TypeError("index must be an integer") from None
        if isinstance(index, (bool, np.bool_)):
            raise TypeError("index must be an integer, not bool")
        count = self._acceleration.shape[1]
        if history_index < 0:
            history_index += count
        if history_index < 0 or history_index >= count:
            raise IndexError("time-history index out of range")
        return self._time.copy(), self._acceleration[:, history_index].copy()

    def get_time_histories(self):
        """Return copies of ``(time, acceleration_matrix)`` for the ensemble."""
        self._require_source()
        if self._source_representation != "time_history":
            raise RepresentationUnavailableError(
                "time histories are not available from this PSD source; "
                "call generate_time_histories()"
            )
        return self._time.copy(), self._acceleration.copy()

    def get_psd(self, *, method="acc2psd"):
        """Return copies of ``(frequency, PSD)``, calculating from histories lazily."""
        self._require_source()
        if method != "acc2psd":
            raise ValueError("method must be 'acc2psd'")
        if self._source_representation == "psd":
            return self._frequency.copy(), self._psd.copy()

        cache_key = "psd:acc2psd"
        if cache_key not in self._cache:
            dt = self._uniform_time_step(self._time)
            matrix = np.column_stack((self._time, self._acceleration))
            psd, frequency = acc2psd(matrix)
            self._cache[cache_key] = (
                frequency.copy(),
                psd.copy(),
                {
                    "representation": "psd",
                    "origin": "derived",
                    "function": "acc2psd",
                    "frequency_unit": "Hz",
                    "density_unit": "per_rad_s",
                    "source": "time_history",
                    "time_step": dt,
                },
            )
        frequency, psd, _ = self._cache[cache_key]
        return frequency.copy(), psd.copy()

    def generate_psd(self, *, method="acc2psd"):
        """Calculate (or retrieve the cached) PSD representation."""
        return self.get_psd(method=method)

    def generate_time_histories(
        self,
        n_histories,
        time,
        *,
        seed=None,
        modulation=None,
    ):
        """Generate a separate stochastic-motion object from a PSD source."""
        self._require_source()
        if self._source_representation != "psd":
            raise RepresentationUnavailableError(
                "time-history generation requires a PSD source"
            )
        if isinstance(n_histories, (bool, np.bool_)):
            raise ValueError("n_histories must be a positive integer")
        try:
            count = operator.index(n_histories)
        except TypeError:
            raise ValueError("n_histories must be a positive integer") from None
        if count < 1:
            raise ValueError("n_histories must be a positive integer")

        times = np.asarray(time, dtype=float)
        if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)):
            raise ValueError("time must be a finite one-dimensional grid of at least 2 samples")
        dt = self._uniform_time_step(times)
        modulation_values = (
            np.ones(times.size, dtype=float)
            if modulation is None
            else np.asarray(modulation, dtype=float)
        )
        if (
            modulation_values.ndim != 1
            or modulation_values.size != times.size
            or not np.all(np.isfinite(modulation_values))
        ):
            raise ValueError("modulation must be finite and match the time grid")

        angular_frequency = (
            self._frequency.copy()
            if self._frequency_unit == "rad/s"
            else self._frequency * (2.0 * np.pi)
        )
        angular_psd = self._psd.copy()
        if self._psd_density_unit == "per_hz":
            angular_psd /= 2.0 * np.pi
        nyquist_angular_frequency = np.pi / dt
        if angular_frequency[0] != 0.0 or angular_frequency[-1] < (
            nyquist_angular_frequency * (1.0 - 1e-10)
        ):
            raise ValueError(
                "PSD frequency grid must start at zero and cover the time-grid Nyquist frequency"
            )

        realizations, _ = qsth_generation(
            count,
            times,
            angular_frequency,
            angular_psd,
            modulation_values,
            rng=np.random.default_rng(seed),
        )
        generated = GroundMotion()
        generated.set_time_history(
            times,
            realizations[:, 1:],
            acceleration_unit=self._acceleration_unit,
            provenance={
                "representation": "time_history",
                "origin": "stochastic_generation",
                "function": "qsth_generation",
                "source": "psd",
                "parameters": {
                    "n_histories": count,
                    "seed": seed,
                    "time_step": dt,
                    "sample_count": times.size,
                    "modulation": "ones" if modulation is None else "provided",
                },
            },
        )
        return generated

    @classmethod
    def from_file(
        cls,
        path,
        *,
        acceleration_unit=None,
        orientation="auto",
        time_key="time",
        acceleration_key="acceleration",
        frequency_key="frequency",
        psd_key="psd",
        frequency_unit="Hz",
        density_unit="per_hz",
    ):
        """Load a supported file or numbered text-file pattern."""
        if isinstance(path, (list, tuple)):
            return cls.from_files(
                path,
                acceleration_unit=acceleration_unit,
                orientation=orientation,
            )
        path_string = str(path)
        matched_paths = sorted(glob.glob(path_string), key=_numeric_path_key)
        if not matched_paths:
            if glob.has_magic(path_string):
                raise FileNotFoundError(f"no files match {path_string!r}")
            matched_paths = [path_string]
        if len(matched_paths) > 1:
            return cls.from_files(
                matched_paths,
                acceleration_unit=acceleration_unit,
                orientation=orientation,
            )

        file_path = Path(matched_paths[0])
        suffix = file_path.suffix.lower()
        if suffix == ".npz":
            with np.load(file_path, allow_pickle=False) as contents:
                if time_key in contents and acceleration_key in contents:
                    times = contents[time_key]
                    acceleration = contents[acceleration_key]
                    unit = acceleration_unit or _npz_unit(contents)
                    if unit is None:
                        raise ValueError(
                            "acceleration_unit is required when the file does not specify it"
                        )
                    motion = cls()
                    motion.set_time_history(
                        times,
                        acceleration,
                        acceleration_unit=unit,
                        provenance={"representation": "time_history", "file": str(file_path)},
                    )
                    return motion
                if frequency_key in contents and psd_key in contents:
                    motion = cls()
                    motion.set_psd(
                        contents[frequency_key],
                        contents[psd_key],
                        frequency_unit=_npz_scalar(contents, "frequency_unit")
                        or frequency_unit,
                        density_unit=_npz_scalar(contents, "density_unit")
                        or density_unit,
                        acceleration_unit=acceleration_unit
                        or _npz_unit(contents),
                        provenance={"representation": "psd", "file": str(file_path)},
                    )
                    return motion
                raise ValueError(
                    f"{file_path} must contain ({time_key!r}, {acceleration_key!r}) "
                    f"or ({frequency_key!r}, {psd_key!r}) arrays"
                )
        if suffix == ".mat":
            contents = loadmat(file_path, simplify_cells=True)
            if time_key in contents and acceleration_key in contents:
                unit = acceleration_unit or _mapping_unit(contents)
                if unit is None:
                    raise ValueError(
                        "acceleration_unit is required when the file does not specify it"
                    )
                motion = cls()
                motion.set_time_history(
                    contents[time_key],
                    contents[acceleration_key],
                    acceleration_unit=unit,
                    provenance={"representation": "time_history", "file": str(file_path)},
                )
                return motion
            if frequency_key in contents and psd_key in contents:
                motion = cls()
                motion.set_psd(
                    contents[frequency_key],
                    contents[psd_key],
                    frequency_unit=_mapping_unit_value(contents, "frequency_unit")
                    or frequency_unit,
                    density_unit=_mapping_unit_value(contents, "density_unit")
                    or density_unit,
                    acceleration_unit=acceleration_unit or _mapping_unit(contents),
                    provenance={"representation": "psd", "file": str(file_path)},
                )
                return motion
            raise ValueError(
                f"{file_path} must contain ({time_key!r}, {acceleration_key!r}) "
                f"or ({frequency_key!r}, {psd_key!r}) variables"
            )
        if suffix == ".npy":
            if acceleration_unit is None:
                raise ValueError(
                    "acceleration_unit is required when the NumPy file does not specify it"
                )
            values = np.load(file_path, allow_pickle=False)
            return cls._from_text_matrix(
                file_path,
                values,
                acceleration_unit,
                orientation,
            )
        if suffix in (".txt", ".dat", ".csv", ".at2", ".peer"):
            text = file_path.read_text(encoding="utf-8")
            peer_match = _find_peer_header(text)
            if peer_match is not None:
                times, acceleration, detected_unit = _parse_peer(text, peer_match)
                unit = acceleration_unit or detected_unit
                if unit is None:
                    raise ValueError(
                        "acceleration_unit is required because the PEER file does not declare units"
                    )
                motion = cls()
                motion.set_time_history(
                    times,
                    acceleration,
                    acceleration_unit=unit,
                    provenance={"representation": "time_history", "file": str(file_path)},
                )
                return motion
            unit = acceleration_unit or _unit_in_text(text)
            if unit is None:
                raise ValueError(
                    "acceleration_unit is required when the text file does not specify it"
                )
            matrix = np.loadtxt(file_path, delimiter="," if suffix == ".csv" else None)
            return cls._from_text_matrix(file_path, matrix, unit, orientation)
        raise ValueError(f"unsupported motion file format: {suffix or file_path.name}")

    @classmethod
    def from_files(
        cls,
        paths,
        *,
        acceleration_unit=None,
        orientation="auto",
    ):
        """Load numbered compatible text histories as a time-aligned ensemble."""
        path_list = [str(path) for path in paths]
        if not path_list:
            raise ValueError("at least one file path is required")
        path_list.sort(key=_numeric_path_key)
        histories = []
        shared_time = None
        shared_unit = _normalize_unit(acceleration_unit)
        for path in path_list:
            motion = cls.from_file(
                path,
                acceleration_unit=shared_unit,
                orientation=orientation,
            )
            if motion.source_representation != "time_history":
                raise ValueError("multiple-file loading supports time-history files only")
            time, acceleration = motion.get_time_history()
            if shared_time is None:
                shared_time = time
                shared_unit = motion.acceleration_unit
            else:
                tolerance = max(1e-12, 1e-8 * float(np.diff(shared_time)[0]))
                if time.shape != shared_time.shape or not np.allclose(
                    time, shared_time, rtol=0.0, atol=tolerance
                ):
                    raise ValueError("all input histories must use the same time grid")
                if motion.acceleration_unit != shared_unit:
                    raise ValueError("all input histories must use the same acceleration unit")
            histories.append(acceleration)

        result = cls()
        result.set_time_histories(
            shared_time,
            np.column_stack(histories),
            acceleration_unit=shared_unit,
            provenance={
                "representation": "time_history",
                "origin": "files",
                "files": path_list,
            },
        )
        return result

    @classmethod
    def _from_text_matrix(cls, path, matrix, unit, orientation):
        values = np.asarray(matrix, dtype=float)
        if values.ndim == 1:
            if values.size != 2:
                raise ValueError("text motion data must contain two columns or two rows")
            values = values.reshape(1, 2)
        if values.ndim != 2:
            raise ValueError("text motion data must be two-dimensional")
        if orientation == "auto":
            if values.shape[1] == 2:
                orientation = "columns"
            elif values.shape[0] == 2:
                orientation = "rows"
            else:
                raise ValueError("text motion data must contain two columns or two rows")
        if orientation == "columns":
            if values.shape[1] != 2:
                raise ValueError("column-oriented text data must have exactly two columns")
            time, acceleration = values[:, 0], values[:, 1]
        elif orientation == "rows":
            if values.shape[0] != 2:
                raise ValueError("row-oriented text data must have exactly two rows")
            time, acceleration = values[0, :], values[1, :]
        else:
            raise ValueError("orientation must be 'auto', 'columns', or 'rows'")
        motion = cls()
        motion.set_time_history(
            time,
            acceleration,
            acceleration_unit=unit,
            provenance={"representation": "time_history", "file": str(path)},
        )
        return motion

    def _clear_source(self):
        self._source_representation = None
        self._time = None
        self._acceleration = None
        self._frequency = None
        self._psd = None
        self._acceleration_unit = None
        self._frequency_unit = None
        self._psd_density_unit = None
        self._source_provenance = None
        self._cache.clear()

    def _require_source(self):
        if self._source_representation is None:
            raise RepresentationUnavailableError("no motion source has been set")

    @staticmethod
    def _uniform_time_step(time):
        increments = np.diff(time)
        if np.any(increments <= 0):
            raise ValueError("time values must be strictly increasing")
        dt = float(increments[0])
        tolerance = max(1e-12, abs(dt) * 1e-7)
        if not np.allclose(increments, dt, rtol=1e-7, atol=tolerance):
            raise ValueError("this operation requires uniformly sampled time histories")
        return dt


def _npz_scalar(contents, key):
    if key not in contents:
        return None
    value = np.asarray(contents[key])
    return value.item() if value.size == 1 else None


def _npz_unit(contents):
    return _npz_scalar(contents, "acceleration_unit")


def _mapping_unit(contents):
    return _mapping_unit_value(contents, "acceleration_unit")


def _mapping_unit_value(contents, key):
    if key not in contents:
        return None
    value = np.asarray(contents[key])
    return value.item() if value.size == 1 else None


def _find_peer_header(text):
    for line_number, line in enumerate(text.splitlines()):
        match = _PEER_HEADER.search(line)
        if match is not None:
            return line_number, match
    return None


def _parse_peer(text, header):
    lines = text.splitlines()
    line_number, match = header
    count = int(match.group(1))
    dt = float(match.group(2).replace("D", "E").replace("d", "e"))
    if count < 2 or not np.isfinite(dt) or dt <= 0:
        raise ValueError("PEER header must specify NPTS >= 2 and a positive finite DT")
    numeric_text = "\n".join(lines[line_number + 1 :])
    values = [
        float(number.replace("D", "E").replace("d", "e"))
        for number in _NUMBER.findall(numeric_text)
    ]
    if len(values) != count:
        raise ValueError(f"PEER header specifies {count} samples but found {len(values)}")
    acceleration = np.asarray(values, dtype=float)
    time = np.arange(count, dtype=float) * dt
    return time, acceleration, _unit_in_text(text)


class RepresentationUnavailableError(RuntimeError):
    """Raised when a requested motion representation is not available."""


_PEER_HEADER = re.compile(
    r"NPTS\s*=\s*(\d+).*?DT\s*=\s*"
    r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?)",
    re.IGNORECASE,
)
_NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?")
_UNIT_PATTERNS = (
    (re.compile(r"\bunits?\s+of\s+g\b|\bacc(?:eleration)?\s*\(?g\)?\b", re.I), "g"),
    (re.compile(r"\bcm\s*/\s*(?:s|sec)(?:\s*\^?\s*2|/s|/sec)\b", re.I), "cm/s^2"),
    (re.compile(r"\bm\s*/\s*(?:s|sec)(?:\s*\^?\s*2|/s|/sec)\b", re.I), "m/s^2"),
)


def _numeric_path_key(path):
    """Sort numbered files numerically, with unnumbered names first."""
    name = Path(path).name
    match = re.search(r"(\d+)(?=\.[^.]+$|$)", name)
    if match is None:
        return (0, name.casefold())
    return (1, name[: match.start()].casefold(), int(match.group(1)), name.casefold())


def _normalize_unit(unit):
    if unit is None:
        return None
    normalized = str(unit).strip().lower().replace(" ", "")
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
    if normalized not in aliases:
        raise ValueError("acceleration_unit must be 'g', 'cm/s^2', or 'm/s^2'")
    return aliases[normalized]


def _unit_in_text(text):
    for pattern, unit in _UNIT_PATTERNS:
        if pattern.search(text):
            return unit
    return None