from dataclasses import dataclass, field
from .SoilMaterial import SoilMaterial
import numpy as np

@dataclass(frozen=True)
class SoilLayer:
    """
    A class representing a soil layer with associated material and thickness.

    Compulsory Attributes:
        tag (int): A unique identifier for the soil layer.
        material (SoilMaterial): The material of the soil layer.
        layerthickness (float): The thickness of the soil layer.
    """
    tag: int #somewhere to check if the tag is unique, maybe in the SoilProfile class
    material: SoilMaterial 
    layerthickness: float


    def __post_init__(self):
        if self.layerthickness is None or self.layerthickness <= 0:
            raise ValueError("Layer thickness must be positive")

        if not isinstance(self.material, SoilMaterial):
            raise TypeError("Material must be a SoilMaterial instance")

        if type(self.tag) is not int or self.tag <= 0:
            raise ValueError("Tag must be a positive integer")

    @property
    def Vs(self) -> float:
        """
        Calculate the shear wave velocity (Vs) for the soil layer.

        Returns:
            float: The shear wave velocity (Vs) in m/s.
        """
        return np.sqrt(self.material.Gmodulus / self.material.density)
   
