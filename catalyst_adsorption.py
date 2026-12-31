
#!/usr/bin/env python3
"""
Catalyst Surface Modelling and Adsorption Energy
================================================

Example: CO adsorption on Pt(111)

Software:
- Python
- ASE
- Quantum ESPRESSO

Workflow:
1. Construct Pt(111) surface.
2. Generate CO molecule.
3. Prepare clean catalyst slab.
4. Prepare CO + catalyst adsorption model.
5. Generate isolated CO reference model.
6. Prepare Quantum ESPRESSO input files.
7. Calculate adsorption energy from DFT outputs.

Energy convention:
E_ads = E(slab+CO) - E(slab) - E(CO)
"""

from pathlib import Path
import re
import subprocess

from ase.build import fcc111, molecule, add_adsorbate
from ase.constraints import FixAtoms
from ase.io import write


# ==================================================
# 1. CONFIGURATION
# ==================================================

OUTPUT = Path("output")
OUTPUT.mkdir(exist_ok=True)

PSEUDO_DIR = Path("input/pseudopotentials")

PSEUDOPOTENTIALS = {
    "Pt": "Pt.pbe-spn-kjpaw_psl.1.0.0.UPF",
    "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF",
    "O": "O.pbe-n-kjpaw_psl.1.0.0.UPF"
}

QE = "pw.x"

ECUTWFC = 60
ECUTRHO = 480

KPOINTS = (4, 4, 1)

LATTICE_CONSTANT = 3.92

# ==================================================
# 2. CATALYST SURFACE GENERATION
# ==================================================

def build_surface():

    slab = fcc111(
        "Pt",
        size=(3, 3, 4),
        a=LATTICE_CONSTANT,
        vacuum=12.0
    )

    # Fix the bottom two atomic layers.
    z_positions = slab.positions[:, 2]

    unique_z = sorted(set(round(z, 3) for z in z_positions))

    fixed_layers = unique_z[:2]

    fixed_indices = [
        i for i, z in enumerate(z_positions)
        if round(z, 3) in fixed_layers
    ]

    slab.set_constraint(FixAtoms(indices=fixed_indices))

    return slab


# ==================================================
# 3. ADSORBATE GENERATION
# ==================================================

def build_adsorption_system():

    slab = build_surface()

    co = molecule("CO")

    # Place CO at an initial top-site configuration.
    add_adsorbate(
        slab,
        co,
        height=1.85,
        position="ontop"
    )

    return slab


# ==================================================
# 4. ISOLATED CO REFERENCE
# ==================================================

def build_gas_reference():

    co = molecule("CO")

    co.center(vacuum=10.0)

    return co


# ==================================================
# 5. QUANTUM ESPRESSO INPUT GENERATOR
# ==================================================

def generate_qe_input(atoms, filename):

    elements = sorted(set(atoms.get_chemical_symbols()))

    input_text = f"""
&CONTROL
 calculation = 'relax',
 prefix = '{filename}',
 outdir = './tmp',
 pseudo_dir = '{PSEUDO_DIR.resolve()}',
 tstress = .true.,
 tprnfor = .true.,
/
&SYSTEM
 ibrav = 0,
 nat = {len(atoms)},
 ntyp = {len(elements)},
 ecutwfc = {ECUTWFC},
 ecutrho = {ECUTRHO},
 occupations = 'smearing',
 smearing = 'mv',
 degauss = 0.02,
/
&ELECTRONS
 conv_thr = 1.0d-8,
 mixing_beta = 0.4,
/
&IONS
 ion_dynamics = 'bfgs',
/

ATOMIC_SPECIES
"""

    masses = {
        "Pt": 195.084,
        "C": 12.011,
        "O": 15.999
    }

    for element in elements:

        pseudo = PSEUDOPOTENTIALS[element]

        input_text += (
            f"{element} {masses[element]} {pseudo}\n"
        )

    input_text += "\nCELL_PARAMETERS angstrom\n"

    for vector in atoms.cell.array:

        input_text += (
            f"{vector[0]:.10f} "
            f"{vector[1]:.10f} "
            f"{vector[2]:.10f}\n"
        )

    input_text += "\nATOMIC_POSITIONS angstrom\n"

    for atom in atoms:

        x, y, z = atom.position

        input_text += (
            f"{atom.symbol} "
            f"{x:.10f} {y:.10f} {z:.10f}\n"
        )

    if len(elements) == 1 and elements[0] == "C":
        kpoints = (1, 1, 1)
    elif len(elements) == 1 and elements[0] == "Pt":
        kpoints = KPOINTS
    else:
        kpoints = KPOINTS

    input_text += f"""
K_POINTS automatic
{kpoints[0]} {kpoints[1]} {kpoints[2]} 0 0 0
"""

    path = OUTPUT / filename

    path.write_text(input_text)

    print("Input generated:", path)

    return path


# ==================================================
# 6. EXECUTE QUANTUM ESPRESSO
# ==================================================

def run_qe(input_file):

    output_file = input_file.with_suffix(".out")

    with open(output_file, "w") as output:

        subprocess.run(
            [QE, "-in", input_file.name],
            cwd=OUTPUT,
            stdout=output,
            stderr=subprocess.STDOUT,
            check=True
        )

    print("Calculation completed:", output_file)

    return output_file


# ==================================================
# 7. EXTRACT TOTAL ENERGY
# ==================================================

def extract_energy(output_file):

    text = output_file.read_text(errors="ignore")

    energies = re.findall(
        r"!\s+total energy\s+=\s+([-+]?\d+\.\d+)\s+Ry",
        text
    )

    if not energies:
        raise ValueError(
            f"Total energy not found in {output_file}"
        )

    # Convert Ry to eV
    rydberg_to_ev = 13.605693

    return float(energies[-1]) * rydberg_to_ev


# ==================================================
# 8. ADSORPTION ENERGY
# ==================================================

def calculate_adsorption_energy():

    e_combined = extract_energy(
        OUTPUT / "pt_co.out"
    )

    e_slab = extract_energy(
        OUTPUT / "pt_clean.out"
    )

    e_co = extract_energy(
        OUTPUT / "co_gas.out"
    )

    adsorption_energy = e_combined - e_slab - e_co

    print("\nCATALYST ADSORPTION RESULTS")
    print("---------------------------")

    print(f"Combined energy: {e_combined:.6f} eV")
    print(f"Clean slab energy: {e_slab:.6f} eV")
    print(f"Gas CO energy: {e_co:.6f} eV")

    print(
        f"Adsorption energy: "
        f"{adsorption_energy:.6f} eV"
    )

    return adsorption_energy


# ==================================================
# 9. MAIN WORKFLOW
# ==================================================

def main():

    print("Catalyst Modelling Workflow")

    clean_slab = build_surface()

    adsorbed_system = build_adsorption_system()

    gas_co = build_gas_reference()

    generate_qe_input(
        clean_slab,
        "pt_clean.in"
    )

    generate_qe_input(
        adsorbed_system,
        "pt_co.in"
    )

    generate_qe_input(
        gas_co,
        "co_gas.in"
    )

    print("\nThree DFT input files generated.")

    print("Run the calculations and inspect convergence.")

    print("Then calculate adsorption energy using:")

    print("calculate_adsorption_energy()")


if __name__ == "__main__":
    main()
