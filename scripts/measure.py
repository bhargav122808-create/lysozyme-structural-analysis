
import math

# Input PDB structure
filename = "structures/1LYZ_with_H.pdb"

# Store coordinates of catalytic residues
atoms = {}

try:
    with open(filename, "r") as file:

        for line in file:

            if line.startswith("ATOM"):

                atom_name = line[12:16].strip()
                residue_name = line[17:20].strip()
                chain = line[21].strip()
                residue_number = line[22:26].strip()

                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])

                # Select GLU35 and ASP52 from chain A
                if chain == "A":

                    if ((residue_number == "35" and residue_name == "GLU")
                    or (residue_number == "52" and residue_name == "ASP")):

                        key = (residue_name, residue_number, atom_name)
                        atoms[key] = (x, y, z)

except FileNotFoundError:
    print("Error: PDB file not found:", filename)
    raise SystemExit(1)


# Function to calculate Euclidean distance
def calculate_distance(coord1, coord2):

    dx = coord1[0] - coord2[0]
    dy = coord1[1] - coord2[1]
    dz = coord1[2] - coord2[2]

    return math.sqrt(dx**2 + dy**2 + dz**2)


# Extract GLU35 oxygen coordinates
glu_oxygens = {
    name: atoms[("GLU", "35", name)]
    for name in ["OE1", "OE2"]
    if ("GLU", "35", name) in atoms
}

# Extract ASP52 oxygen coordinates
asp_oxygens = {
    name: atoms[("ASP", "52", name)]
    for name in ["OD1", "OD2"]
    if ("ASP", "52", name) in atoms
}

# Check that all four required atoms are present
if len(glu_oxygens) != 2 or len(asp_oxygens) != 2:
    print("Error: One or more required oxygen atoms are missing.")
    raise SystemExit(1)

# Calculate all four oxygen-to-oxygen distances
print("\nGLU35 - ASP52 oxygen distances")
print("--------------------------------")

for glu_name, glu_coord in glu_oxygens.items():

    for asp_name, asp_coord in asp_oxygens.items():

        distance = calculate_distance(glu_coord, asp_coord)

        print(f"{glu_name} to {asp_name} = {distance:.3f} Angstrom")
