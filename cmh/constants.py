import numpy as np

power = 1
curvature_a = 5e-3
curvature_b = curvature_a
q = 5.842
mu0 = 4 * np.pi * 1e-7
C = 1.602176634e-19
distance_unit = 1e-10
k = 1e9
time_unit = 1e-15

# CMH radial kernel b(R), see cmh.kernel.
#   "original" : b_0(R) = a/(R+kappa), the only kernel implemented.
kernel_type = "original"
