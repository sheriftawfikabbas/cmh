import numpy as np
from .constants import *

class biot_savart:

    def H(self, p0, z0, h):
        Hx = (
            p0 * np.log(1 + (h**2 + 2 * z0 * h) / (p0**2 + z0**2))
            + 2 * (z0 + h) * np.arctan(p0 / (z0 + h))
            - 2 * z0 * np.arctan(p0 / z0)
        )
        # Hx = Hx/2
        Hz = (
            z0 * np.log(1 + p0**2 / z0**2)
            - (z0 + h) * np.log(1 + p0**2 / (z0 + h) ** 2)
            - 2 * p0 * (np.arctan((z0 + h) / p0) - np.arctan(z0 / p0))
        )
        # Hz = Hz/2
        return Hx, Hz

    def B(self, I, x, z, w1, w2, h):
        A = (abs(w1) + abs(w2)) * (abs(h))
        BS_X = (
            I
            / A
            * mu0
            / (4 * np.pi)
            * (self.H(w1 + x, z, h)[0] - self.H(x + w2, z, h)[0])
        )
        BS_Z = (
            I
            / A
            * mu0
            / (4 * np.pi)
            * (self.H(w1 + x, z, h)[1] - self.H(x + w2, z, h)[1])
        )
        return BS_X, BS_Z

    def get_BX_BY(self, positions_df, l, I, distance_unit):
        yPlot_BS_X = []
        yPlot_BS_Y = []
        w1 = positions_df[3].min()
        w2 = positions_df[3].max()
        h1 = positions_df[4].min()
        h2 = positions_df[4].max()
        h = h2 - h1
        z = h / 2
        for i in l:
            temp = self.B(I, i, -z, w1, w2, h)
            temp = np.array(temp)
            temp *= 1 / distance_unit
            yPlot_BS_X += [temp[0]]
            yPlot_BS_Y += [temp[1]]
        return yPlot_BS_X, yPlot_BS_Y
