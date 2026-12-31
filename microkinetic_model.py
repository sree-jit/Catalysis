
#!/usr/bin/env python3
"""
Basic microkinetic model for a two-step catalytic reaction.

A + * <-> A*
A* -> P + *

Illustrative Langmuir-Hinshelwood-style model.
"""

import numpy as np
from scipy.integrate import solve_ivp

KB_EV = 8.617333262e-5


def rate_constant(barrier, temperature, prefactor=1e13):

    return prefactor * np.exp(
        -barrier / (KB_EV * temperature)
    )


def simulate_catalysis():

    temperature = 500.0

    adsorption_rate = 1.0
    desorption_rate = 0.1

    reaction_barrier = 0.65

    reaction_rate = rate_constant(
        reaction_barrier,
        temperature
    )

    def equations(time, theta):

        coverage = theta[0]

        vacant_sites = 1.0 - coverage

        adsorption = adsorption_rate * vacant_sites

        desorption = desorption_rate * coverage

        reaction = reaction_rate * coverage

        dtheta = adsorption - desorption - reaction

        return [dtheta]

    time = np.linspace(0, 10, 200)

    solution = solve_ivp(
        equations,
        [time[0], time[-1]],
        [0.0],
        t_eval=time
    )

    coverage = solution.y[0]

    vacant = 1.0 - coverage

    rate = reaction_rate * coverage

    print("Microkinetic Catalysis Results")
    print("--------------------------------")

    print(f"Temperature: {temperature} K")
    print(f"Reaction rate constant: {reaction_rate:.5e} s^-1")

    print(f"Final adsorbate coverage: {coverage[-1]:.6f}")
    print(f"Final vacant-site fraction: {vacant[-1]:.6f}")

    print(f"Final reaction rate: {rate[-1]:.5e}")

    return time, coverage, rate


if __name__ == "__main__":

    simulate_catalysis()
