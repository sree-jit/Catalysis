
#!/usr/bin/env python3
"""
Catalytic Reaction Energy Profile

Calculates relative reaction energies
and plots a catalytic reaction pathway.

Example:
CO oxidation on a catalytic surface.
"""

import numpy as np
import matplotlib.pyplot as plt


def calculate_relative_energy(energies):

    reference = energies[0]

    return np.array(energies) - reference


def calculate_activation_energy(energies):

    return max(energies) - energies[0]


def calculate_reaction_energy(energies):

    return energies[-1] - energies[0]


def plot_reaction_pathway(labels, energies):

    relative = calculate_relative_energy(energies)

    plt.figure(figsize=(9, 5))

    plt.plot(
        range(len(labels)),
        relative,
        marker="o",
        linewidth=2
    )

    plt.xticks(
        range(len(labels)),
        labels,
        rotation=20
    )

    plt.ylabel("Relative Energy (eV)")
    plt.xlabel("Reaction Coordinate")

    plt.title("Catalytic Reaction Energy Profile")

    plt.grid(alpha=0.3)

    plt.tight_layout()

    plt.savefig(
        "output/reaction_energy_profile.png",
        dpi=300
    )

    plt.show()


if __name__ == "__main__":

    reaction_steps = [
        "Reactants",
        "Adsorbed CO",
        "Transition state",
        "Adsorbed CO2",
        "Products"
    ]

    # Illustrative energies, not DFT results.
    energies = [
        -100.0,
        -100.5,
        -99.7,
        -101.0,
        -100.8
    ]

    activation = calculate_activation_energy(energies)

    reaction = calculate_reaction_energy(energies)

    print("Catalytic Reaction Analysis")
    print("---------------------------")

    print(f"Activation energy: {activation:.3f} eV")
    print(f"Reaction energy: {reaction:.3f} eV")

    plot_reaction_pathway(
        reaction_steps,
        energies
    )
