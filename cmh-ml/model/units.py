"""Physical normalization; kappa is always a length in SI, never a bare ratio."""
from dataclasses import dataclass, asdict
import math

E_CHARGE = 1.602176634e-19
M_PROTON = 1.67262192595e-27
MU0 = 1.25663706127e-6
C_PHYSICAL = 299792458.0
EPS0 = 1 / (MU0 * C_PHYSICAL**2)
KAPPA_ANGSTROM = 0.005637
KAPPA_METRES = KAPPA_ANGSTROM * 1e-10


@dataclass(frozen=True)
class Units:
    density_m3: float = 2.6e19
    magnetic_tesla: float = 0.02
    ion_mass_kg: float = M_PROTON

    @property
    def di(self):
        return math.sqrt(self.ion_mass_kg / (MU0 * self.density_m3 * E_CHARGE**2))

    @property
    def va(self):
        return self.magnetic_tesla / math.sqrt(MU0 * self.density_m3 * self.ion_mass_kg)

    @property
    def omega_ci(self):
        return E_CHARGE * self.magnetic_tesla / self.ion_mass_kg

    @property
    def kappa_code(self):
        return KAPPA_METRES / self.di

    def metadata(self):
        return {**asdict(self), "di_m": self.di, "va_m_s": self.va,
                "omega_ci_s_1": self.omega_ci, "kappa_angstrom": KAPPA_ANGSTROM,
                "kappa_m": KAPPA_METRES, "kappa_over_di": self.kappa_code,
                "cmh_eta_si": 1 / C_PHYSICAL**2}
