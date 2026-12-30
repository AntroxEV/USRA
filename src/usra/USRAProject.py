"""
USRA - Uncertainty Site Response Analysis

https://antroxev.github.io/USRAWEB/

Author: Alessandro Tombari
Version: 0.1.0
License: Apache-2.0

Project-owned configuration and identities for scientific objects.

"""


from dataclasses import dataclass, field, replace
from typing import TypeAlias
from unicodedata import category
from uuid import uuid4

from .GroundMotion import GroundMotion
from .SoilProfile import SoilProfile
from .SolverSettings import SolverSettings

ProjectID: TypeAlias = str
MotionID: TypeAlias = str
CaseID: TypeAlias = str


@dataclass
class _Motion:
    name: str
    motion: GroundMotion
    role: str
    source_id: MotionID | None


@dataclass
class _Case:
    name: str
    solver_settings: SolverSettings = field(default_factory=SolverSettings)
    motion_id: MotionID | None = None


def _validate_name(name: str, kind: str) -> None:
    if not isinstance(name, str) or not name.strip():
        raise ValueError(f"{kind} name must be a nonblank string")


def _identifier(value: str | None) -> str:
    if value is None:
        return uuid4().hex
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(category(character) == "Cc" for character in value)
    ):
        raise ValueError("identifier must be nonempty and contain no control characters or surrounding whitespace")
    return value


def _naming_counter(value: int) -> int:
    if type(value) is not int or not 1 <= value < 2_147_483_647:
        raise ValueError("naming counter must be a positive 32-bit integer below 2147483647")
    return value


class USRAProject:
    """Manage a project's scientific inputs and named analysis cases.

    Registered scientific objects are held by reference. The naming counters
    are reserved for future schema-compatible name allocation; adding an
    explicitly named case does not consume one.
    """

    def __init__(self, name: str, soilprofile: SoilProfile | None = None):
        _validate_name(name, "project")
        if soilprofile is not None and not isinstance(soilprofile, SoilProfile):
            raise TypeError("soilprofile must be a SoilProfile or None")
        self.name = name
        self.description = ""
        self._soilprofile = soilprofile
        self._motions: dict[MotionID, _Motion] = {}
        self._motion_names: dict[str, MotionID] = {}
        self._cases: dict[CaseID, _Case] = {}
        self._case_names: dict[str, CaseID] = {}
        self._current_case_id: CaseID | None = None
        self.next_layer_number = 1
        self.next_case_number = 1
        self.results: dict = {}
        self.results_outdated = False

    @property
    def next_layer_number(self) -> int:
        return self._next_layer_number

    @next_layer_number.setter
    def next_layer_number(self, value: int) -> None:
        self._next_layer_number = _naming_counter(value)

    @property
    def next_case_number(self) -> int:
        return self._next_case_number

    @next_case_number.setter
    def next_case_number(self, value: int) -> None:
        self._next_case_number = _naming_counter(value)

    def set_soilprofile(self, profile: SoilProfile) -> None:
        if not isinstance(profile, SoilProfile):
            raise TypeError("profile must be a SoilProfile")
        if profile is not self._soilprofile and self.results:
            self.results_outdated = True
        self._soilprofile = profile

    def get_soilprofile(self) -> SoilProfile | None:
        return self._soilprofile

    def add_groundmotion(
        self,
        motion: GroundMotion,
        name: str,
        role: str = "authoritative",
        source_id: MotionID | None = None,
        *,
        motion_id: MotionID | None = None,
    ) -> MotionID:
        """Register a motion without copying its numerical arrays.

        ``motion_id`` accepts an existing identifier for future restoration.
        """
        if not isinstance(motion, GroundMotion):
            raise TypeError("motion must be a GroundMotion")
        _validate_name(name, "motion")
        if name in self._motion_names:
            raise ValueError(f"motion name {name!r} already exists")
        if role not in ("authoritative", "derived", "external"):
            raise ValueError("role must be 'authoritative', 'derived', or 'external'")
        if role == "derived":
            if source_id is None or source_id not in self._motions:
                raise ValueError("derived motion must reference an existing source")
            if self._motions[source_id].role == "external":
                raise ValueError("derived motion source must originate from an authoritative motion")
        elif source_id is not None:
            raise ValueError("only derived motions can have a source_id")
        identifier = _identifier(motion_id)
        if identifier in self._motions:
            raise ValueError(f"motion identifier {identifier!r} already exists")
        self._motions[identifier] = _Motion(name, motion, role, source_id)
        self._motion_names[name] = identifier
        return identifier

    def get_groundmotion_id(self, name: str) -> MotionID:
        try:
            return self._motion_names[name]
        except KeyError:
            raise ValueError(f"unknown motion name {name!r}") from None

    def get_groundmotion(self, name: str) -> GroundMotion:
        return self._motions[self.get_groundmotion_id(name)].motion

    def get_groundmotion_role(self, name: str) -> str:
        return self._motions[self.get_groundmotion_id(name)].role

    def get_groundmotion_source_id(self, name: str) -> MotionID | None:
        return self._motions[self.get_groundmotion_id(name)].source_id

    def add_case(self, casename: str, *, case_id: CaseID | None = None) -> CaseID:
        """Add a case, optionally retaining an existing identifier."""
        _validate_name(casename, "case")
        if casename in self._case_names:
            raise ValueError(f"case name {casename!r} already exists")
        identifier = _identifier(case_id)
        if identifier in self._cases:
            raise ValueError(f"case identifier {identifier!r} already exists")
        self._cases[identifier] = _Case(casename)
        self._case_names[casename] = identifier
        return identifier

    def get_case_id(self, casename: str) -> CaseID:
        try:
            return self._case_names[casename]
        except KeyError:
            raise ValueError(f"unknown case name {casename!r}") from None

    def get_cases(self) -> list[CaseID]:
        return list(self._cases)

    @property
    def current_case(self) -> str | None:
        if self._current_case_id is None:
            return None
        return self._cases[self._current_case_id].name

    def set_current_case(self, casename: str) -> None:
        self._current_case_id = self.get_case_id(casename)

    def set_solver_settings(self, settings: SolverSettings, casename: str) -> None:
        if not isinstance(settings, SolverSettings):
            raise TypeError("settings must be a SolverSettings")
        self._cases[self.get_case_id(casename)].solver_settings = replace(settings)
        if self.results:
            self.results_outdated = True

    def get_case_solver_settings(self, casename: str) -> SolverSettings:
        return self._cases[self.get_case_id(casename)].solver_settings

    def set_case_groundmotion(self, casename: str, motion_name: str) -> None:
        case = self._cases[self.get_case_id(casename)]
        motion_id = self.get_groundmotion_id(motion_name)
        if self._motions[motion_id].role != "authoritative":
            raise ValueError("case input motion must be authoritative")
        if case.motion_id != motion_id and self.results:
            self.results_outdated = True
        case.motion_id = motion_id

    def get_case_groundmotion(self, casename: str) -> GroundMotion:
        case = self._cases[self.get_case_id(casename)]
        if case.motion_id is None:
            raise ValueError(f"case {casename!r} has no ground motion assigned")
        return self._motions[case.motion_id].motion
