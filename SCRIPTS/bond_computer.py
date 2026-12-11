import csv
from math import sqrt

class BondedStructure:

   def __init__(self, filename, title):
       self.filename = filename
       self.title = title
       self.coordinates = self.prepare_matrix()
       self.bigger_list = self.format_matrix_to_csv()[0]
       self.atom_dict = self.format_matrix_to_csv()[1]
   def prepare_matrix(self):
       with open(self.filename, mode='r') as file: #writing csv files
           csvfile=csv.reader(file)
           fake_list = list(csvfile)
           coordinate_list = [] 
           for line in fake_list: 
                if len(line) > 0:
                    if any(c in line[0][0:5] for c in ['H','O','C','N','S','Na']):
                        text = line[0]
                        output=[text.split()]
                        coordinate_list+= output
           return coordinate_list
   def calculate_matrix(self): #calculating the distance matrix
      true_list = self.prepare_matrix()
      do_list = []
      count = 0
      test = 0
      atoms = []
      distances = [self.filename]
      atom_list=[]
      for c, i in enumerate(true_list):
          count2=0
          new_list = []
          for j, k in enumerate(true_list[count:]):
              d = [float(i[1]) - float(k[1]), float(i[2])- float(k[2]),float(i[3])-float(k[3])]
              dist = sqrt(d[0]*d[0] + d[1]*d[1]+d[2]*d[2]) #distance calculation
              temp_list = [i[0], k[0], dist]
              temp_list2 = [i[0]+str(c+1), k[0]+str(j+count+1), dist]
              distances += [dist]
              new_list += [temp_list]
              atom_list.append(temp_list2)
              count2+=1
          do_list += [new_list]
          atoms += [do_list[count][0][0]+str(count+1)]
          count += 1
      return [do_list, count, atoms, distances, atom_list] #list of distances, number of atoms, atoms in structure with number

   def format_matrix_to_csv(self): #formating matrixes to csv output
       k = self.calculate_matrix()
       matrix_list = k[0]
       num_points = k[1]
       atoms =  k[2]
       atom_dict = {}
       for i in range(len(atoms)):
           atom_dict.update({i+1:atoms[i]})
       index = []
       distance_matrix = [['nan']*(num_points-i) for i in range(num_points)]
       for i in range(num_points):
           for j in range(num_points-i):
               distance_matrix[i][j] = matrix_list[i][j][2]
               index += matrix_list[i][j][0:1]
       csvpath = self.title+'matrix.csv'
       rows = []
       count = 0
       for i in distance_matrix:
           starter= []
           for k in range(count):
               starter +=[rows[k][count]]
           if len(starter)>0:
               rows += [starter+i]
           else:
               rows +=[i] 
           count += 1
       count = 0
       bigger_list = []
       for i in rows:
           big_list = [atoms[count]] + i
           bigger_list += [big_list]
           count+=1
       return [bigger_list, atom_dict]
   def make_bonds(self):
       bigger_list = self.bigger_list
       atom_dict = self.atom_dict
       bond_list = []
       for i in range(len(bigger_list)):
          bond_list += [[bigger_list[i][0], []]]
          for j in range(len(bigger_list[i])):
             if j == 0:
                pass
             elif bigger_list[i][j] != 0:
                if bigger_list[i][0] == 'H' and bigger_list[i][j] < 1.15:
                    bond_list[i][1] += [atom_dict[j]]
                if bigger_list[i][0][0] == 'S' and bigger_list[i][j] < 1.9:
                    bond_list[i][1] += [atom_dict[j]]
                if bigger_list[i][j] < 1.9 and atom_dict[j][0] == 'S':
                     bond_list[i][1] += [atom_dict[j]]
                if bigger_list[i][j] < 1.1 and atom_dict[j][0] == 'H':
                     bond_list[i][1] += [atom_dict[j]]
                elif bigger_list[i][j] < 1.75:
                    bond_list[i][1] += [atom_dict[j]] 
       return bond_list

