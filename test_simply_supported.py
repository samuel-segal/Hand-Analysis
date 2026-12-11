from matplotlib import pyplot as plt
import numpy as np

from get_stresses import get_lateral_forces_simply_supported


N=1000
y_vals = np.linspace(0, 15.7, N)
effective_widths = absolute_widths = np.ones(y_vals.shape)
omega = 10 * np.ones(y_vals.shape)

shear, moment = get_lateral_forces_simply_supported(y_vals, effective_widths, absolute_widths, omega, N)

plt.plot(y_vals, omega)
plt.show()

plt.plot(y_vals, shear)
plt.show()

plt.plot(y_vals, moment)
plt.show()