from dataclasses import dataclass

@dataclass(frozen=True)
class SoilMaterial:
    """
    A class representing a soil material with various properties.

    Attributes:
        name (str): The name of the soil material.
        density (float): The density of the soil material in kg/m³.
        Gmodulus (float): The shear modulus of the soil material in Pa.
        initialdamping (float): The initial damping ratio of the soil material (dimensionless).
        curve (str | None): The name of the stress-strain curve, if available. if None, the material is assumed to be linear elastic.
        linEq (bool): A flag indicating whether the material should be treated as linear elastic (False) or equivalent linear (True).
    """
    name: str
    density: float
    Gmodulus: float
    initialdamping: float
    curve: str | None = None
 

