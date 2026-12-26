from dataclasses import dataclass

@dataclass
class SoilMaterial:
    """
    A class representing a soil material with various properties.

    Attributes:
        name (str): The name of the soil material.
        density (float): The density of the soil material in kg/m³.
        Gmodulus (float): The shear modulus of the soil material in Pa.
        initialdamping (float): The initial damping ratio of the soil material (dimensionless).
        curve (str | None): The name of the stress-strain curve, if available.
    """
    name: str
    density: float
    Gmodulus: float
    initialdamping: float
    curve: str | None = None