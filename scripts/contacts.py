
import math

# Input PDB structure
filename = "structures/1LYZ_with_H.pdb"

# Maximum distance for identifying nearby polar contacts
cutoff = 3.5

atoms = []

try:
    # Read atomic coordinates from the PDB file
    with open(filename, "r") as file:

        for line in file:

            if line.startswith("ATOM"):

                atom_name = line[12:16].strip()
                residue_name = line[17:20].strip()
                chain = line[21].strip()
                residue_number = line[22:26].strip()
                element = line[76:78].strip().upper()

                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])

                # Select nitrogen and oxygen atoms from chain A
                if chain == "A" and element in ["N", "O"]:

                    atoms.append({
                        "atom": atom_name,
                        "residue": residue_name,
                        "number": residue_number,
                        "x": x,
                        "y": y,
                        "z": z
                    })

except FileNotFoundError:
    print("Error: PDB file not found:", filename)
    raise SystemExit(1)


# Calculate Euclidean distance between two atoms
def calculate_distance(atom1, atom2):

    dx = atom1["x"] - atom2["x"]
    dy = atom1["y"] - atom2["y"]
    dz = atom1["z"] - atom2["z"]

    return math.sqrt(dx**2 + dy**2 + dz**2)


# Identify catalytic oxygen atoms
targets = []

for atom in atoms:

    if (atom["residue"] == "GLU" and
        atom["number"] == "35" and
        atom["atom"] in ["OE1", "OE2"]):

        targets.append(atom)

    elif (atom["residue"] == "ASP" and
          atom["number"] == "52" and
          atom["atom"] in ["OD1", "OD2"]):

        targets.append(atom)


# Find nearby polar contacts
print("\nNearby polar contacts")
print("-------------------------------------------")

for target in targets:

    for other in atoms:

        # Exclude the two catalytic residues themselves
        if ((other["residue"], other["number"]) in
            [("GLU", "35"), ("ASP", "52")]):
            continue

        distance = calculate_distance(target, other)

        if distance <= cutoff:

            print(
                f'{target["residue"]} {target["number"]} '
                f'{target["atom"]} to '
                f'{other["residue"]} {other["number"]} '
                f'{other["atom"]} = {distance:.3f} Angstrom'
            )
