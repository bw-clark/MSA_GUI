import csv
from math import sqrt
from vector import Vector
from bond import Molecule

class multi_conformer:

   def __init__(self, title, filename, original_list):
       self.original_list = original_list
       self.filename = filename
       self.title = title
       self.bonded_structure = Molecule(self.title, self.filename, mode='not_dihedral')
       self.atoms = self.bonded_structure.build()
       self.coord_dict = {}
       for i in self.atoms:
             self.coord_dict.update({i.atom_name:i.coordinates})
   def replace_coordinates(self):
       for i in self.original_list:
           for j in i:
               j.coordinates = self.coord_dict[j.atom_name]
   def compute_planes(self):
             angles = []
             angle_compare = [self.filename]
             unique_connections = self.original_list
             for i in range(len(self.original_list)):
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
                 angles += [[angle.string_name, angle.angle]]
                 angle_compare += [angle.angle]
                 #with open(self.title + '.csv', mode='w', newline='') as file:
                    # writer = csv.writer(file)
                    # writer.writerow(['angle names', 'angle value (radians)'])
                    # for i in angles:
                   #      writer.writerow(i)
             #print(angle_compare)
             return angle_compare
                 
             

#original_list = Molecule('test', '00000a.com').find_groups_of_four()
#input1 = input('how many files to check: ') #taking initial file count (int)
#title = input('base file title: ') #taking base file input
#for i in range(int(input1)): #iterating through initial files
 #   num = str(i)
  #  count = 1
  #  while len(num) < 5:
 #       num = '0'*count+num  
#    molecule = multi_conformer(title+str(int(i)), num+ 'a.com', original_list)
 #   molecule.replace_coordinates()
  #  angles += molecule.compute_planes()