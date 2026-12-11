import numpy as np
import sys
import csv
class Rotate:
    # implementation of Kabsch Algorithm for Structure Rotation
    # https://en.wikipedia.org/wiki/Kabsch_algorithm#:~:text=It%20is%20possible%20to%20calculate,optimal%20rotation%20matrix%20R%20as
    # https://www.pymolwiki.org/Kabsch#:~:text=GPL-,Intro,(requires%20numpy%2C%20though).
    def __init__(self, file1, file2, mode='none'):
       self.file1 = file1
       self.file2 = file2
       self.mode = mode
    def center(self, coords, center=[]):
        if center == []:
            Cx = np.mean(coords[:,0])
            Cy = np.mean(coords[:,1])
            Cz = np.mean(coords[:,2])
        else:
            Cx = center[0]
            Cy = center[1]
            Cz = center[2]
        X = coords[:,0] - Cx 
        Y = coords[:,1] - Cy
        Z = coords[:,2] - Cz
        new_coords = np.column_stack((X,Y,Z))
        return new_coords, Cx, Cy, Cz
    def prepare_matrix(self, filename):
        if isinstance(filename, str):
            with open(filename, mode='r') as file: #writing csv files
                csvfile=csv.reader(file)
                fake_list = list(csvfile)
                coordinate_list = [] 
                atom_list = []
                for line in fake_list: 
                    if len(line) > 0:
                        if any(c in line[0][0:5] for c in ['H','O','C','N','S','Na']):
                            text = line[0]
                            output=text.split()[1:]
                            atom_name = text.split()[0]
                            atom_list.append(atom_name)
                            output2 = []
                            for i in output:
                                output2.append(float(i))
                            coordinate_list.append(output2)
                return  np.array(coordinate_list), atom_list
    def kernel(self, atom_list):
        #1 load in coordinates in format coords1 = [['A', x,y,z],...]
        #if self.mode == 'testing':
        #    self.file1, atom_list =self.prepare_matrix('00001a.com')
        #    self.file2, atom_list =self.prepare_matrix('00002a.com')
        #    print('testing')
        #2 Center both Structure around avg X,Y,Z Coordinate (Cx,Cy,Cz)
        #heavy_indices = [i for i, atom in enumerate(atom_list) 
         #   if atom not in ['H', 'D', 'T']]
        centered1,Cx,Cy,Cz = self.center(self.file1)
        centered2, i,j,k= self.center(self.file2)
        #3 Compute Covariance Matrix
        H = centered1.T@centered2
        #H = heavy1.T@heavy2
        #4 Compute Optimal Rotation Matrix
        U,s,Vt = np.linalg.svd(H)
        # 5 Compute Rotations #7, 62, 28
        R = Vt.T@U.T
        test_vec = np.array([1.0,0.0,0.0])
        rotate_test = test_vec @R
        d=np.linalg.det(R)
        if d < 0:
            Vt[-1,:]*=-1
            R = Vt.T@U.T
        centered2 = centered2@R
        rmsd = np.sqrt(np.mean((centered1 - centered2)**2))
        #print('Post Rotation', np.linalg.norm(centered1 - centered2))
        #self.write_file(atom_list, centered1, '0.xyz')
        #self.write_file(atom_list, centered2, '1.xyz')
        return centered1,centered2
        # move each structure to its centroid
    def write_file(self,atom_list, coordinates, filename):
        with open(filename, mode='w') as file:
            writer = csv.writer(file, delimiter=' ')

            for a, xyz in zip(atom_list, coordinates):
                xyz = list(xyz)
                xyz.insert(0, a)
                writer.writerow(xyz)
#if '__name__'=='__main__':
#filename1 = sys.argv[1]
#filename2 = sys.argv[2]
#new_r = Rotate(filename1, filename2, mode='testing')
#new_r.kernel(atom_list=None)
