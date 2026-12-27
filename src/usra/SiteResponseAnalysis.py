"""
USRA - Uncertainty Site Response Analysis

https://antroxev.github.io/USRAWEB/

Author: Alessandro Tombari
Version: 0.1.0
License: Apache-2.0
"""
from .SoilProfile import SoilProfile
from .GroundMotion import GroundMotion
from .SolverSettings import SolverSettings
from .lin_conv_th import lin_conv_th
from dataclasses import asdict


class SRA:

    def __init__(
        self,
        soil_profile: SoilProfile,
        ground_motion: GroundMotion,
        solver_settings: SolverSettings,
    ):
        self.soil_profile = soil_profile
        self.ground_motion = ground_motion
        self.solver_settings = solver_settings



    def run_deterministic_TH(self, inputlocation: str ="outcrop", deconv: bool = False):
        settings = asdict(self.solver_settings)
        if self.soil_profile.bedrockmaterial is None and self.soil_profile.bedrocktype == "Rigid": #rigid bedrock
            G0 = [layer.material.Gmodulus for layer in self.soil_profile.layers]
            ro0 = [layer.material.density for layer in self.soil_profile.layers]
            csi0 = [layer.material.initialdamping for layer in self.soil_profile.layers]
            G0.append(G0[-1]) # create fictional bedrock (but it will be rigid)
            ro0.append(ro0[-1]) # create fictional bedrock (but it will be rigid)
            csi0.append(csi0[-1]) # create fictional bedrock (but it will be rigid)
            soilmat = (G0, ro0, csi0) 
        else: #elastic bedrock
            G0 = [layer.material.Gmodulus for layer in self.soil_profile.layers] + [self.soil_profile.bedrockmaterial.Gmodulus]
            ro0 = [layer.material.density for layer in self.soil_profile.layers] + [self.soil_profile.bedrockmaterial.density]
            csi0 = [layer.material.initialdamping for layer in self.soil_profile.layers] + [self.soil_profile.bedrockmaterial.initialdamping]
            soilmat = (G0, ro0, csi0) #bedrock properties are included in the soilmat tuple
        layers = [layer.layerthickness for layer in self.soil_profile.layers]
        motion = self.ground_motion.get_time_history()
        return lin_conv_th(layers, soilmat, motion, inputlocation, deconv, settings)


        

    def run_monte_carlo(self):
        ...

    def run_stochastic(self):
        ...