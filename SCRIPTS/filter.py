import numpy as np
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import math
import csv
import shutil
import os
import statistics
import sys
import random
import math
from math import sqrt
from math import pi as pi
from vector import Vector
from bond import Molecule
from reader import multi_conformer
from bond_computer import BondedStructure
import re
class filterer():
    def __init__(self, filename, specifics=None, val1=0, val2=0, job_type='distance'):
        self.job_type = job_type
        self.filename = filename
        self.log = []
        if self.job_type == 'dihedral':
            self.angle1 = specifics
            self.name = self.angle1
            self.val1 = val1 * math.pi/180
            self.val2 = val2 * math.pi/180
        if self.job_type == 'distance':
            self.a1a2 = specifics
            self.val1 = val1
            self.val2 = val2
            self.name = self.a1a2
    def kernel(self):
        if self.job_type == 'distance':
            self.log += ['Making File List for Distance '+self.a1a2+' between '+str(self.val1)+'|'+str(self.val2)+'Angstrom']
        if self.job_type == 'dihedral':
            self.log += ['Making File List for Dihedral '+self.angle1+' between '+str(self.val1*180/math.pi)+' & '+str(self.val2*180/math.pi)+ ' Degrees']
        file_list = self.get_available_files()
        k, qual_list=self.make_list(file_list)
        if self.job_type == 'dihedral':
            all_angles_1=[]
            all_angles_2=[]
            for angle in qual_list:
                angle1, angle2 = self.angle_reverser(angle)
                all_angles_1.append(angle1)
                all_angles_2.append(angle2)
            ang_i1 = self.get_angles(self.angle1, all_angles_1, all_angles_2)
            filtered, vals = self.filter(k,ang_i1)
        if self.job_type == 'distance':
            all_dist_1=[]
            all_dist_2=[]
            for d in qual_list:
                new_str = ''.join(d)
                d1, d2 = self.angle_reverser(new_str)
                all_dist_1.append(d1)
                all_dist_2.append(d2)
            dist_i1 = self.get_angles(self.a1a2, all_dist_1, all_dist_2)
            filtered, vals = self.filter(k,dist_i1)
        self.log += ['============================================================']
        if self.job_type == 'dihedral':
            vals = np.array(vals) * 180/math.pi
            self.log += ['Structure Name | ' + self.angle1 + ' Value (Degrees)' ]
        if self.job_type == 'distance':
            self.log += ['Structure Name | ' + self.a1a2 + ' Value (Angstrom)' ]
        self.log += ['============================================================']
        for file_name, angle_val in zip(filtered, vals):
            self.log +=[file_name + ' | ' + str(angle_val)]
        self.log += ['============================================================']
        self.log += [str(len(filtered)) + ' Total Files Found']
        if self.job_type == 'distance':
            self.log += ['Average Value :' +str(np.mean(vals))]
            self.log += ['Standard Deviation in Range:', str(np.std(vals))]
            self.log += ['Maximum Value : '+ str(np.max(vals))]
            self.log += ['Minimum Value : '+ str(np.min(vals))]
        if self.job_type == 'dihedral':
            self.log += ['Absolute Average Value :', str(np.mean(np.abs(vals)))]
            self.log += ['Absolute Standard Deviation in Range:', str(np.std(np.abs(vals)))]
            self.log += ['Maximum Value : '+ str(np.max(vals))]
            self.log += ['Maximum Absolute Value : '+ str(np.max(np.abs(vals)))]
            self.log += ['Minimum Value : '+ str(np.min(vals))]
            self.log += ['Minimum Absolute Value : '+ str(np.min(np.abs(vals)))]

        self.write_list(filtered)

    def write_list(self, filtered):
        if self.job_type == 'dihedral':
            name = self.name +'_'+ str(self.val1*180/math.pi)+'_'+ str(self.val2*180/math.pi) + '_list'
        else:
            name = self.name +'_'+ str(self.val1)+'_'+str(self.val2)+'_list'
        with open(name, mode='w', newline='') as file:
            writer=csv.writer(file)
            for structure in filtered:
                writer.writerow([structure])
        os.mkdir(name[:-5])
        for structure in filtered:
            shutil.copy(structure, name[:-5])
        shutil.move(name, name[:-5])
        with open('filter.log', mode='w', newline='') as file:
            writer=csv.writer(file)
            for line in self.log:
                writer.writerow([line])
        shutil.move('filter.log', name[:-5])

        
    def get_available_files(self):
        with open(self.filename, 'r', newline='') as file:
            csv_reader = csv.reader(file)
            file_list = []
            for file in csv_reader:
                file_list += file
        self.file_list = file_list
        return file_list

    def make_list(self, available_files):
        self.log += ['============================================================']
        if self.job_type == 'dihedral':
            self.log += ['Finding Dihedrals:']
            original_list = Molecule('test', available_files[0]).find_groups_of_four()
            total_list = []
            for dihedral in original_list:
                dihedral_str = ''
                for atom in dihedral:
                    dihedral_str += atom.atom_name
                total_list += [dihedral_str]
            self.log += [str(len(total_list)) + ' dihedrals found: ']
            self.log += total_list
            title = 'test'
            angles = []
            for i in range(len(available_files)): #iterating through initial files
                    molecule = multi_conformer(title+str(int(i)), available_files[i], original_list)
                    molecule.replace_coordinates()
                    angles += [molecule.compute_planes()[1:]]
            return angles, total_list
        if self.job_type == 'distance':
            self.log += ['finding interatomic distances: ']
            title = 'test'
            all_dist = []
            atom_wise = []
            for i in range(len(available_files)): #iterating through initial files
                    distances = BondedStructure(available_files[i], 'title')
                    k = distances.calculate_matrix()
                    all_dist += [k[3][1:]]
            atom_list = []
            atom_wise = k[4]
            for init_atom in atom_wise:
                atom_list.append(init_atom[0:2])
            self.length = 0
            for i in k[0]:
                for distance in i:
                    self.length += 1
            self.log += [str(self.length) + ' unique interatomic distances found for ' + str(k[1]) + ' atoms!']
            return all_dist, atom_list

    def get_angles(self, angle, name_list1, name_list2):
        for i, old_ang in enumerate(name_list1):
            if angle == old_ang:
                return i
        for j, old_ang in enumerate(name_list2):
            if angle == old_ang:
                return j
        print('Error Angle Not Found')
        exit()
    def angle_reverser(self,angle):
        angle = re.findall(r'[a-zA-Z]+\d*|\d+', angle)
        angle2 = reversed(angle)
        angle=''.join(angle)
        angle2=''.join(angle2)
        return angle, angle2
    def filter(self,k, index):
        angles = []
        self.val1_new = max([self.val1, self.val2])
        self.val2_new = min([self.val1, self.val2])
        print(self.val1_new, self.val2_new)
        angle_vals = []
        if self.job_type == 'dihedral':
            if self.val1_new > 0 and self.val2_new < 0:
                for i, structure in enumerate(k):
                    if self.val1_new > math.pi/2:
                        if self.val1_new <= structure[index] or self.val2_new >= structure[index]:
                            angles.append(self.file_list[i])
                            angle_vals.append(structure[index])
                    elif self.val1_new <= math.pi/2:
                        if self.val1_new >= structure[index] and self.val2_new <= structure[index]:
                            angles.append(self.file_list[i])
                            angle_vals.append(structure[index])                        
            else:
                for i, structure in enumerate(k):
                    if self.val2_new <= structure[index] <= self.val1_new:
                        angles.append(self.file_list[i]) 
                        angle_vals.append(structure[index])
        else:
            for i, structure in enumerate(k):
                if self.val2_new <= structure[index] <= self.val1_new:
                    angles.append(self.file_list[i])
                    angle_vals.append(structure[index])
        return angles, angle_vals

file_name = sys.argv[1]
specifics = sys.argv[2]
val1 = sys.argv[3]
val2 = sys.argv[4]
type_job = sys.argv[5]
k = filterer(file_name, specifics, float(val1), float(val2), type_job)
k.kernel()