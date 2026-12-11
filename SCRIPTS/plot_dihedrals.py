import numpy as np
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import math
import csv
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
class calculate_variance:
    def __init__(self, file_name, angle1=None, angle2=None):
        self.file_name = file_name
        self.angle1 = angle1
        self.angle2 = angle2
        self.log = []
    def kernel(self, graph=True):
        file_list = self.get_available_files()
        k, qual_list=self.make_list(file_list)
        all_angles_1=[]
        all_angles_2=[]
        for angle in qual_list:
            angle1, angle2 = self.angle_reverser(angle)
            all_angles_1.append(angle1)
            all_angles_2.append(angle2)
        ang_i1 = self.get_angles(self.angle1, all_angles_1, all_angles_2)
        ang_i2 = self.get_angles(self.angle2, all_angles_1, all_angles_2)
        self.plot(k, ang_i1, ang_i2, self.angle1, self.angle2)

    def get_available_files(self):
        with open(self.file_name, 'r', newline='') as file:
            csv_reader = csv.reader(file)
            file_list = []
            for file in csv_reader:
                file_list += file
        return file_list

    def make_list(self, available_files):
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
    def plot(self,all_angles, angle1, angle2, name1, name2):
        x = []
        y = []
        for structure in all_angles:
            x.append(structure[angle1])
            y.append(structure[angle2])
        plt.xlabel(self.angle1 + ' Angle (Radians)')
        plt.ylabel(self.angle2 + ' Angle (Radians)')

        plt.scatter(x,y)
        plt.show()

file_name = sys.argv[1]
angle1 = sys.argv[2]
angle2 = sys.argv[3]
k = calculate_variance(file_name, angle1, angle2)
k.kernel()