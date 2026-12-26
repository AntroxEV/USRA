from dataclasses import dataclass, field
from SoilLayer import SoilLayer
from SoilMaterial import SoilMaterial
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

    @property
    def depositthickness(self) -> float:
        return sum(layer.layerthickness for layer in self.layers)

    @property
    def Vs30(self) -> float: #V_{s30}=\frac{30}{\displaystyle\sum_i \frac{h_i}{V_{s,i}}}
        if self.depositthickness <= 30.0 and self.bedrockmaterial is not None:
            bedrocklayerthick = 30.0 - self.depositthickness
            vsi = np.array([layer.Vs for layer in self.layers] + [np.sqrt(self.bedrockmaterial.Gmodulus / self.bedrockmaterial.density)])
            layersi= [layer.layerthickness for layer in self.layers] + [bedrocklayerthick]
            return 30.0 / np.sum(np.array([thick for thick in layersi]) / vsi)
        elif self.depositthickness <= 30.0 and self.bedrockmaterial is None:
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
            return 30.0 / tmp


    @property
    def VsEq(self) -> float:
        if not self.layers:
            raise ValueError("Cannot calculate VsEq for an empty profile")
        return self.depositthickness / sum(
            layer.layerthickness / layer.Vs
            for layer in self.layers
    )

    @property
    def tags(self) -> list[int]:
        return [layer.tag for layer in self.layers]


    def __post_init__(self):
        #check attributes are valid
        if self.bedrockmaterial is None:
            self.bedrocktype = (
            "Elastic" if self.bedrockmaterial is not None else "Rigid")
        elif self.bedrockmaterial is not None and self.bedrocktype is None:
            self.bedrocktype = "Elastic"
        if self.bedrocktype is None:
            self.bedrocktype = "Rigid"
        elif self.bedrocktype not in ["Rigid", "Elastic"]:
            raise ValueError("bedrocktype must be 'Rigid' or 'Elastic'")
        if self.bedrocktype == "Elastic" and self.bedrockmaterial is None:
            raise ValueError("Elastic bedrock requires a bedrock material")
        self._check_unique_tags()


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


def replace_layer(self,old_layer: SoilLayer,new_layer: SoilLayer): #this must be changed to use tags instead of type checking the layer is better
    if not isinstance(old_layer, SoilLayer):
        raise TypeError( "old_layer must be an instance of SoilLayer")
    if not isinstance(new_layer, SoilLayer):
        raise TypeError( "new_layer must be an instance of SoilLayer")
    if old_layer not in self.layers:
        raise ValueError("Old layer not found in profile")
    if new_layer.tag != old_layer.tag and new_layer.tag in self.tags:
        raise ValueError( f"Duplicate soil layer tag: {new_layer.tag}")
    index = self.layers.index(old_layer)
    self.layers[index] = new_layer
    self._check_unique_tags()


def add_layer(self, layer: SoilLayer):
    if not isinstance(layer, SoilLayer):
        raise TypeError("layer must be a SoilLayer")

    if layer.tag in self.tags:
        raise ValueError(f"Duplicate soil layer tag: {layer.tag}")

    self.layers.append(layer)
    self.layers.sort(key=lambda layer: layer.tag)