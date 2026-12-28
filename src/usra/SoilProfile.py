from dataclasses import dataclass, field, replace
from .SoilLayer import SoilLayer
from .SoilMaterial import SoilMaterial
import numpy as np

@dataclass
class SoilProfile:
    """
    A class representing a soil profile with various properties.

    Attributes:
        name (str): The name of the soil profile.
        layers (list[SoilLayer]): A list of SoilLayer objects representing the layers in the soil profile.
        materials (list[SoilMaterial]): A list of SoilMaterial objects representing the materials in the soil profile.
        bedrockmaterial (SoilMaterial | None): The material of the bedrock.
        bedrocktype (str | None): The type of the bedrock.
    """
    name: str | None = None
    layers: list[SoilLayer] = field(default_factory=list)
    bedrockmaterial: SoilMaterial | None = None
    bedrocktype: str | None  = None 
    layerLinEq: list[bool] = field(default_factory=list)

    @property
    def depositthickness(self) -> float:
        return sum(layer.layerthickness for layer in self.layers)

    @property
    def Vs30(self) -> float: #V_{s30}=\frac{30}{\displaystyle\sum_i \frac{h_i}{V_{s,i}}}
        if not self.layers:
            raise ValueError("Cannot calculate Vs30  an empty profile")
        if self.depositthickness < 30.0 and self.bedrockmaterial is not None:
            bedrocklayerthick = 30.0 - self.depositthickness
            vsi = np.array([layer.Vs for layer in self.layers] + [np.sqrt(self.bedrockmaterial.Gmodulus / self.bedrockmaterial.density)])
            layersi= [layer.layerthickness for layer in self.layers] + [bedrocklayerthick]
            return 30.0 / np.sum(np.array([thick for thick in layersi]) / vsi)
        elif self.depositthickness < 30.0 and self.bedrockmaterial is None:
            raise ValueError(
                "Vs30 cannot be calculated: deposit thickness is "
                "less than 30 m and bedrock properties are unavailable"
            )
        else:
            thick= 0.0
            tmp=0.0
            for layer in self.layers:
                thick += layer.layerthickness
                if thick >= 30.0:
                    tmp += (30.0 - (thick - layer.layerthickness)) / layer.Vs
                    return 30.0 / tmp
                else:
                    tmp += layer.layerthickness / layer.Vs
            raise ValueError("Vs30 calculation failed: unexpected condition encountered")


    @property
    def VsEq(self) -> float:
        if not self.layers:
            raise ValueError("Cannot calculate VsEq for an empty profile")
        return self.depositthickness / sum(layer.layerthickness / layer.Vs for layer in self.layers)

    @property
    def tags(self) -> list[int]:
        return [layer.tag for layer in self.layers]


    def __post_init__(self):
        if self.bedrocktype is None:
            self.bedrocktype = (
                "Elastic" if self.bedrockmaterial is not None else "Rigid"
            )
        if self.bedrocktype not in ("Rigid", "Elastic"):
            raise ValueError(
                "bedrocktype must be 'Rigid' or 'Elastic'"
            )
        if self.bedrocktype == "Elastic" and self.bedrockmaterial is None:
            raise ValueError(
                "Elastic bedrock requires a bedrock material"
            )
        self._check_unique_tags()
        #initialise layerLinEq property based on the curve attribute of each layer's material
        self.layerLinEq = [False if layer.material.curve is None else True for layer in self.layers]


    def _check_unique_tags(self):
        #check layers and compute internal properties
        ordered_layers = sorted(self.layers, key=lambda layer: layer.tag)
        for previous, current in zip(ordered_layers, ordered_layers[1:]):
            if previous.tag == current.tag:
                raise ValueError(f"Duplicate soil layer tag: {current.tag}")
        self.layers = ordered_layers
   
    def append_layer(self, layer: SoilLayer):
        if not isinstance(layer, SoilLayer):
            raise TypeError("layer must be a SoilLayer")

        if self.layers and layer.tag <= max(self.tags):
            raise ValueError(
                "Appended layer must have a tag greater "
                "than all existing layer tags"
            )

        self.layers.append(layer)


    def remove_layer(self,tag: int | None = None,layer: SoilLayer | None = None):
        if (tag is None) == (layer is None):
            raise ValueError( "Provide either tag or layer, but not both")

        if tag is not None:
            for existing_layer in self.layers:
                if existing_layer.tag == tag:
                    self.layers.remove(existing_layer)
                    return
            raise ValueError(f"Layer with tag {tag} not found")

        if not isinstance(layer, SoilLayer):
            raise TypeError("layer must be an instance of SoilLayer")
        self.layers.remove(layer)


    def replace_layer(self, old_tag: int, new_layer: SoilLayer):
        if type(old_tag) is not int or old_tag <= 0:
            raise ValueError("old_tag must be a positive integer")
        if not isinstance(new_layer, SoilLayer):
            raise TypeError("new_layer must be a SoilLayer")

        old_index = next(
            (index for index, layer in enumerate(self.layers)
             if layer.tag == old_tag),
            None,
        )
        if old_index is None:
            raise ValueError(f"Layer with tag {old_tag} not found")

        if new_layer.tag != old_tag and new_layer.tag in self.tags:
            raise ValueError(f"Duplicate soil layer tag: {new_layer.tag}")

        self.layers.pop(old_index)
        self.layers.append(new_layer)
        self.layers.sort(key=lambda layer: layer.tag)


    def add_layer(self, layer: SoilLayer):
        if not isinstance(layer, SoilLayer):
            raise TypeError("layer must be a SoilLayer")

        if layer.tag in self.tags:
            raise ValueError(f"Duplicate soil layer tag: {layer.tag}")

        self.layers.append(layer)
        self.layers.sort(key=lambda layer: layer.tag)

    def set_LinEq_layer(self, tag: int, linEq: bool):
        if type(tag) is not int or tag <= 0:
            raise ValueError("tag must be a positive integer")
        if type(linEq) is not bool:
            raise TypeError("linEq must be a boolean")

        for index, layer in enumerate(self.layers):
            if layer.tag == tag:
                self.layerLinEq[index] = linEq
                return
        raise ValueError(f"Layer with tag {tag} not found")

    def get_LinEq_layer(self) -> list:
        print(self.layerLinEq)
        return self.layerLinEq

    def get_tags(self) -> list[int]:
        print([layer.tag for layer in self.layers])
        return [layer.tag for layer in self.layers]

    #Operator overloading
    def __add__(self, layer: SoilLayer):
        #Create a new soil profile containing the original layers plus the additional layer.
        if not isinstance(layer, SoilLayer):
            return NotImplemented
        new_profile = replace(
            self,
            layers=[*self.layers]
        )
        new_profile.add_layer(layer)
        new_profile.name = f"{self.name}_plus_layer_{layer.tag}" if self.name else f"plus_layer_{layer.tag}"
        return new_profile

    def __iadd__(self, layer: SoilLayer):
        #Modify the existing soil profile by adding a layer (tag determines position).
        if not isinstance(layer, SoilLayer):
            return NotImplemented

        self.add_layer(layer)
        return self

    def __sub__(self, tag: int):
        #Create a new profile without the layer having tag.
        if type(tag) is not int:
            return NotImplemented

        from dataclasses import replace

        new_profile = replace(
            self,
            layers=[*self.layers]
        )
        new_profile.remove_layer(tag=tag)
        new_profile.name = f"{self.name}_minus_layer_{tag}" if self.name else f"minus_layer_{tag}"
        return new_profile

    def __isub__(self, tag: int):
        #Remove the layer having tag==tag from the existing profile
        self.remove_layer(tag=tag)
        return self