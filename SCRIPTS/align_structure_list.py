import csv 
import numpy as np
from rotater import Rotate
class align_structure_list:
    #https://www.nmr-relax.com/manual/structure_superimpose.html#:~:text=%60fit%20to%20mean'%20%2D,This%20is%20repeated%20until%20convergence.
    def __init__(self, file_name, count, write=True, avg=False, file_names=None, dm=None):
        self.file_name = file_name
        self.file_names = file_names
        self.file_count = count
        self.name = 'test'
        self.file_list = []
        self.count = 0
        self.write=write
        self.avg = avg
        self.dm=dm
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
    def kernel(self):
        self.files = self.get_available_files(self.file_names)
        list_of_files = []
        for i in self.files:
            list_of_files.append(self.prepare_matrix(i)[0])
            self.atom_list = [self.prepare_matrix(i)[1]]

        self.align(list_of_files)
        if self.write == True:
            for filename, coordinates in zip(self.files, self.file_list):
                self.write_file(self.atom_list, coordinates, filename)
        self.output_list = []
        for file, coords in zip(self.files, self.file_list):
           self.output_list.append([file, coords])

        if self.avg == True:
            rmsd=0
            rmsd_list = []
            avg = self.centroid(self.file_list)
            new_avg = ['average']
            new_avg.append(avg)
            for i in self.output_list:
                rmsd_num = self.RMSD(i, new_avg)
                rmsd_list.append(rmsd_num)
                rmsd+=rmsd_num
            return avg, self.atom_list, self.output_list, rmsd
        if self.dm == True:
            self.dm = []
            for i in self.output_list:
                dm1 = []
                for j in self.output_list:
                    dm1.append(self.RMSD(i,j))
                self.dm.append(dm1)
            return self.dm
        return self.output_list
    def align(self, files):
        ref = files[0]
        for i in range(1,len(files)):
            #print(self.file_list)
            file1 = files[0]
            file_i = files[i]
            rotate = Rotate(file1, file_i)
            _, file2 = rotate.kernel(self.atom_list[0])
            if i == 1:
                self.file_list.append(_)
            self.file_list.append(file2)
    def second_align(self, file_list):
        self.final_file_list = []
        file1 = self.centroid(file_list)
        for file2 in file_list:
            rotate = Rotate(file1, file2)
            _, file2 = rotate.kernel()
            self.final_file_list.append(file2)
        
    def centroid(self, file_list):
        file_list = np.array(file_list)
        avg_structure = np.mean(file_list, axis=0)
        return avg_structure
    
    def write_file(self,atom_list, coordinates, filename):
        with open(filename[:-4]+'.xyz', mode='w') as file:
            writer = csv.writer(file, delimiter=' ')
            for a, xyz in zip(atom_list[0], coordinates):
                xyz = list(xyz)
                xyz.insert(0, a)
                writer.writerow(xyz)
    def get_available_files(self,file_list):
            '''Find available files in the cwd'''
            with open(self.file_name, 'r', newline='') as file:
                csv_reader = csv.reader(file)
                file_list = []
                for file in csv_reader:
                    if self.avg==True:
                        if file[0] in self.file_names:
                            file_list += file
                    else:
                        file_list += file
            return file_list[0:self.file_count]
    def RMSD(self, i, q):
        diff = 0
        for p1, p2 in zip(i[1],q[1]):
            diff += (p1[0]-p2[0])**2+(p1[1]-p2[1])**2 +(p1[2]-p2[2])**2
        diff = diff/len(i[1:])
        sum_ = diff**(1/2)
        return sum_
if '__name__' == '__main__':
    aligned = align_structure_list(2)
    aligned.kernel()