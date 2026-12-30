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
from .lin_eq_conv_th import lin_eq_conv_th
from dataclasses import asdict
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .USRAProject import USRAProject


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

    @classmethod
    def from_project(cls, project: "USRAProject", casename: str):
        """Construct an analysis from a project's named case."""
        soil_profile = project.get_soilprofile()
        if soil_profile is None:
            raise ValueError("project has no soil profile")
        return cls(
            soil_profile,
            project.get_case_groundmotion(casename),
            project.get_case_solver_settings(casename),
        )



    def run_deterministic_TH(self, inputlocation: str ="outcrop", deconv: bool = False, linEQ: bool = False):
        """
        Run a deterministic site response analysis.
        """
        settings = asdict(self.solver_settings)
        G0 = [layer.material.Gmodulus for layer in self.soil_profile.layers]
        ro0 = [layer.material.density for layer in self.soil_profile.layers]
        csi0 = [layer.material.initialdamping for layer in self.soil_profile.layers]

        if self.soil_profile.bedrocktype == "Rigid": #rigid bedrock
            G0.append(G0[-1]) # create fictional bedrock (but it will be rigid)
            ro0.append(ro0[-1]) # create fictional bedrock (but it will be rigid)
            csi0.append(csi0[-1]) # create fictional bedrock (but it will be rigid)

            if inputlocation == "outcrop":
                inputlocation = "bedrock" # if bedrock is rigid, outcrop is the same as bedrock
        elif self.soil_profile.bedrocktype == "Elastic": #elastic bedrock
            if self.soil_profile.bedrockmaterial is None:
                raise ValueError("Elastic bedrock requires a material")
            else:
                G0.append(self.soil_profile.bedrockmaterial.Gmodulus)
                ro0.append(self.soil_profile.bedrockmaterial.density)
                csi0.append(self.soil_profile.bedrockmaterial.initialdamping)
        else:
            raise ValueError("Unsupported bedrock type")
        
        soilmat = (G0, ro0, csi0)
        layers = [layer.layerthickness for layer in self.soil_profile.layers]    
        motion = self.ground_motion.get_time_history()
        if linEQ:
            layerLinEq = self.soil_profile.get_LinEq_layer()
            return lin_eq_conv_th(layers, soilmat,layerLinEq, motion, inputlocation, deconv, settings)
        else:
            return lin_conv_th(layers, soilmat, motion, inputlocation, deconv, settings)


    def run_deterministic_lineq_TH(self):
        raise NotImplementedError("This method is not implemented yet.")
    def run_MCS_lin_TH(self):
        raise NotImplementedError("This method is not implemented yet.")

    def run_stochastic_PSD(self):
        raise NotImplementedError("This method is not implemented yet.")


SiteResponseAnalysis = SRA