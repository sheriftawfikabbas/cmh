import numpy as np

mu0 = 4 * np.pi * 1e-7   # vacuum permeability
I   = 1.0                # total current; set as needed


class biot_savart:

    @staticmethod
    def _F(p, k, eps=1e-14):
        """
        Primitive of ∫ ln(p^2 + k^2) dp:

            F(p,k) = p ln(p^2 + k^2) - 2 p + 2 k arctan(p / k)

        For k -> 0, use the limit:
            F(p,0) = p ln(p^2) - 2 p
        """
        p = np.asarray(p, dtype=float)
        k = np.asarray(k, dtype=float)

        out  = np.empty_like(p)
        mask = np.abs(k) > eps

        # k != 0
        pk = p[mask]
        kk = k[mask]
        out[mask] = (
            pk * np.log(pk**2 + kk**2)
            - 2.0 * pk
            + 2.0 * kk * np.arctan(pk / kk)
        )

        # k ~ 0
        pk0 = p[~mask]
        out[~mask] = pk0 * np.log(pk0**2) - 2.0 * pk0

        return out

    @staticmethod
    def _G(p, k, eps=1e-14):
        """
        Primitive of ∫ arctan(k / p) dp:

            G(p,k) = p arctan(k / p) + (k/2) ln(p^2 + k^2)
        """
        p = np.asarray(p, dtype=float)
        k = np.asarray(k, dtype=float)

        p_safe = np.where(np.abs(p) < eps, np.sign(p) * eps, p)
        return p_safe * np.arctan(k / p_safe) + 0.5 * k * np.log(p_safe**2 + k**2)

    def H(self, p0, z0, h):
        """
        Helper H(p0, z0, h) = (Hx, Hz) after integrating over z' ∈ [0, h].

        Geometry here:
          - wire along +y
          - cross-section in z: z' ∈ [0, h]

        p0 = x - x'      (difference in x)
        z0 = observation z   (physical z coordinate)

        From the Biot–Savart integral over z':
            Hx(p0,z0,h) = F(p0, z0) - F(p0, z0 - h)
            Hz(p0,z0,h) = 2 [ G(p0, z0) + G(p0, h - z0) ]
        """
        Hx = self._F(p0, z0) - self._F(p0, z0 - h)
        Hz = 2.0 * (self._G(p0, z0) + self._G(p0, h - z0))
        return Hx, Hz

    def B(self, x, z, w1, w2, h):
        """
        Magnetic field at point (x,z) for a bar:

            x' ∈ [w1, w2]
            z' ∈ [0, h]

        with uniform current density J = I / A along +y.

        If the x-axis passes through the middle, evaluate along z = h/2.
        """
        x = np.asarray(x, dtype=float)
        z = np.asarray(z, dtype=float)

        w1 = float(w1)
        w2 = float(w2)
        h  = float(h)

        # Cross-section area and current density
        A    = abs(w2 - w1) * abs(h)
        Jcur = I / A

        # p0 at the two x'-limits
        p1 = x - w1      # x' = w1
        p2 = x - w2      # x' = w2

        H1x, H1z = self.H(p1, z, h)
        H2x, H2z = self.H(p2, z, h)

        pref = mu0 * Jcur / (4.0 * np.pi)

        # Whole-field polarity flipped relative to previous version
        Bx = -pref * (H1x - H2x)
        Bz =  pref * (H1z - H2z)

        return Bx, Bz
