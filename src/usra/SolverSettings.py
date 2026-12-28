from dataclasses import dataclass

@dataclass
class SolverSettings:
    GammaRat: float = 0.65 #ratio gamma eff. e gamma max
    InputScaling: float = 0.87 #input parameter SEE KRAMER - (Silva 1988) - R2=0.87 for deconv
    shake91: bool = False #True  shake91 (not tested), False  shake
    loops: int = 80
    polin: int = 3 #polinomial degree for baseline correction
    tolmax: float = 0.0001
    zeropad: int = 500 #zer pad

