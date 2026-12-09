
import math 
ox_injector_cda = 7.0329e-5

import matplotlib.pyplot as plt
import numpy as np
cd_values = np.linspace(0.2,0.8,100)
Area = []

for cd in cd_values:
    Area.append(ox_injector_cda/cd)

plt.plot(cd_values, Area)


plt.xlabel("Cd")
plt.ylabel("A")
plt.title("Cd vs. A")
plt.legend()
plt.grid()
plt.show()