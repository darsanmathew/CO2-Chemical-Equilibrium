import numpy as np
import matplotlib.pyplot as plt

# Read data from file
data = np.loadtxt("results.txt", skiprows=1)

# Extract columns
T = data[:, 0]
P = data[:, 1]
X_CO2 = data[:, 3]
X_CO = data[:, 4]
X_O2 = data[:, 5]

# Unique temperatures
temperatures = np.unique(T)

# Species data
species_data = [
    (X_CO2, r"$X_{CO_2}$", "CO2"),
    (X_CO, r"$X_{CO}$", "CO"),
    (X_O2, r"$X_{O_2}$", "O2")
]

# Plot each species separately
for X, ylabel, species in species_data:
    plt.figure(figsize=(8, 5))

    for temp in temperatures:
        mask = T == temp

        # Sort data by pressure
        indices = np.argsort(P[mask])
        pressure = P[mask][indices]
        mole_fraction = X[mask][indices]

        plt.plot(pressure, mole_fraction, marker='o',
                 label=f'{temp:.0f} K')

    # Logarithmic scale on both axes
    plt.xscale('log')
    plt.yscale('log')
    plt.ylim(1e-6, 1e1)
    plt.xlabel('Pressure (atm)')
    plt.ylabel(f'Mole fraction {ylabel}')
    plt.title(f'{species} Mole Fraction vs Pressure')
    plt.grid(True, which='both', linestyle='--', alpha=0.5)
    plt.legend(title='Temperature')
    plt.tight_layout()
    plt.show()