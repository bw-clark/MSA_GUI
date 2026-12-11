from vector import Vector
from bond_computer import BondedStructure
import re
class Molecule:
    class Atom:
            def __init__(self, atom_name, bonds, coordinates):
                """Atom Class"""
                self.atom_name = atom_name
                self.bonds = bonds
                self.atom_coordinates = coordinates
                self.coordinates = [float(i) for i in self.atom_coordinates]
            def __str__(self):
                return self.atom_name
    def __init__(self, name, filename, mode='dihedrals'): #build molecule with a number of basic facts
            """Intialize Molecule Class"""
            self.name = name 
            self.branch_number = 0
            self.filename = filename
            self.structure = BondedStructure(self.filename, self.name) #compute a list of atoms and what they're bonded to
            self.bonded_structure = self.structure.make_bonds() #visualize above list into a set of atoms and their bonds
            self.coordinates = self.structure.coordinates #gather a list of coordinates for every atom in the structure
            self.atom_dict = {}
            self.molecule = self.build() #build a molecule as a set of Atom objects with bonds
            if mode=='dihedrals':
                self.all_paths = self.find_groups_of_four() #split paths into groups of four for dihedral computation
                self.vectors = self.compute_planes(self.all_paths) #generate vectors and calculate dihedrals
    def build(self):
            """build a set of Atoms"""
            count = 0
            molecule = []
            for atom in self.bonded_structure:
                bonds = []
                for i in atom[1]:
                    bonds += [[i,0]] #add i atom_name and 0 for antecedent weighting term
                molecule += [self.Atom(atom[0], bonds, self.structure.coordinates[count][1:4])] #add atoms to molecule
                #print(molecule)
                count += 1
                self.atom_dict.update({molecule[count-1].atom_name: count-1}) #add atoms to the lookup dictionary
            return molecule
    def call_iterate(self):
           """call the iterate function on the molecule"""
           self.molecule = self.build()
           paths = []
           self.len_not_H = self.length_not_H(self.molecule) #calculate number of nonhydrogen atoms
           j = 0
           for i in range(1):
               for k in range(len(self.molecule)//4):
                  j=0
                  while j < len(self.molecule): #starting at every atom in the molecule
                       k = [self.iterate(j,0,[])]
                       if k != None:
                           paths += [self.iterate(j,0,[])] #find a viable path
                       j += 1
           return paths

    def iterate(self, atom, count, path):
           """generate paths for a given starter atom"""
           atom = self.molecule[atom]
           if len(path) > 0: #if we are not at the first atom
               for i in atom.bonds: #for in atom(i)'s bonds
                   if i[0] == path[count-1].atom_name: #if the atom_name matches the atom_name of the previous atom
                      i[1] += 1 #increment the antecedent weighing term by 1
           if atom in path: #BASECASE: if the function hits a dead end and turns around, return the generated path
               return path
           path += [atom] #RECURSIVE CASE: add the current atom to the path

           for i in range(len(atom.bonds)): #sort the atoms in bond based on their antecedent weighing term (bigger pushed to back)
               j = i + 1
               minloc = i #current minimum location arbitrary
               while j < len(atom.bonds):
                   if atom.bonds[j][1] < atom.bonds[minloc][1]: #if the current location < the minloc, current location becomes the minloc
                       minloc = j
                   j += 1
               stored = atom.bonds[i] #switch first index to new minimum etc
               atom.bonds[i]= atom.bonds[minloc]
               atom.bonds[minloc] = stored    
               
           for i in range(len(atom.bonds)): #find the next bond
               if len(path) < 3: 
                   if 'H' not in atom.bonds[i][0]: #avoiding hydrogens to save calculation time
                       atom.bonds[i][1] += 1 #increase the weighing term for the next bond
                       return self.iterate(self.atom_dict[atom.bonds[i][0]], count+1, path) #iterate to the next bond
               if len(path) >= 3:
                   atom.bonds[i][1] += 1 #increase the weighing term for the next bond
                   return self.iterate(self.atom_dict[atom.bonds[i][0]], count+1, path) #iterate to the next bond

          #this path function works by procedurally following paths with lower weighing coefficients so as to adequately explore the molecular structure.
          #This generates a large number of valid paths which can be used to compute useful dihedral angles.

    def make_str(self, path):
           """prints path"""
           path_list = []
           for i in path:
                path_list += [i.atom_name]
           path_list=''.join(path_list)
           return path_list

    def length_not_H(self, molecule):
           """computes the molecule length minus hydrogens"""
           length = 0
           for i in molecule:
                if i.atom_name[0] != 'H':
                   length += 1
           return length
    
    def find_unique_paths(self): 
            """finds unique paths through the atom"""
            paths = self.call_iterate() #call the iterate function
            unique_paths = []
            for i in range(len(paths)):
                unique_paths += [[]]
                for j in range(len(paths[i])):
                    if paths[i][j] not in unique_paths[i]:
                             unique_paths[i] += [paths[i][j]]
                    elif paths[i][j] in unique_paths[i]:
                             if paths[i][j] != paths[i][j-1]:
                                 unique_paths[i] += [paths[i][j]]
                             else:
                                 pass
            return unique_paths
    def find_groups_of_four(self):
             dihedrals = self.find_unique_paths()
             all_connections = []
             for i in dihedrals:
                connections = []
                for j in range(len(i)-3):
                    one_angle = []
                    for k in range(j,j+4):
                        one_angle += [i[k]]
                    connections += [one_angle]
                all_connections += connections
             unique_connections = []
             fake_connections = []
             for i in all_connections:
                 str_i = self.make_str(i)
                 angle = re.findall(r'[a-zA-Z]+\d*|\d+', str_i)
                 frozen_fake = {frozenset(l) for l in fake_connections}
                 if i not in unique_connections and frozenset(angle) not in frozen_fake:
                      unique_connections += [i]
                 fake_connections.append(angle)
             return unique_connections
    def compute_planes(self, unique_connections):
             angles = []
             for i in range(len(unique_connections)):
                 bond1 = Vector(unique_connections[i][0].coordinates[0] - unique_connections[i][1].coordinates[0], unique_connections[i][0].coordinates[1] - unique_connections[i][1].coordinates[1], unique_connections[i][0].coordinates[2] - unique_connections[i][1].coordinates[2], [unique_connections[i][0].atom_name, unique_connections[i][1].atom_name])
                 bond2 = Vector(unique_connections[i][1].coordinates[0] - unique_connections[i][2].coordinates[0], unique_connections[i][1].coordinates[1] - unique_connections[i][2].coordinates[1], unique_connections[i][1].coordinates[2] - unique_connections[i][2].coordinates[2], [unique_connections[i][1].atom_name, unique_connections[i][2].atom_name])
                 bond3 = Vector(unique_connections[i][2].coordinates[0] - unique_connections[i][3].coordinates[0], unique_connections[i][2].coordinates[1] - unique_connections[i][3].coordinates[1], unique_connections[i][2].coordinates[2] - unique_connections[i][3].coordinates[2], [unique_connections[i][2].atom_name, unique_connections[i][3].atom_name])
                 normal_vector1 = bond1.cross_product(bond2)
                 #print(normal_vector1.components)
                 normal_vector2 = bond2.cross_product(bond3)
                 direction_vector = normal_vector1.cross_product(normal_vector2)   
                 #print(normal_vector2.name, normal_vector1.name)
                 angle = normal_vector1.angle(normal_vector2)
                 if direction_vector.dot_product(bond2) > 0:
                    angle.angle = -angle.angle
                 angles += [angle.angle]

#k = Molecule('test', '00000a.com')
