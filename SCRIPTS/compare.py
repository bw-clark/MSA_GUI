import csv
import statistics
import math
import sys
from math import sqrt
from math import pi as pi
from vector import Vector
from bond import Molecule
from reader import multi_conformer
class Compare:
    def __init__(self, molecule1, all_molecules):
        self.mol = molecule1
        self.all = all_molecules
   
    def compare(self):
        cluster = [self.mol[0]]
        all_distance = []
        all_deviations = []
        for i in self.all:
            sum = 0
            for k, j in zip(i[1:], self.mol[1:]):
                diff = j-k
                if abs(diff) > pi:
                    diff = abs(pi-diff) 
                difference = sqrt(diff**2)
                sum += difference
            all_distance += [[self.mol[0], i[0], sqrt(sum)]]
            print(all_distance)
            all_deviations += [sqrt(sum)]
            if sqrt(sum) < 0.75: 
               cluster += [i[0]]
        return all_distance, cluster, all_deviations

original_list = Molecule('test', '00000a.com').find_groups_of_four()
input1 = sys.argv[1] 
title = sys.argv[2]
angles = []
for i in range(int(input1)): #iterating through initial files
    num = str(i)
    count = 1
    while len(num) < 5:
        num = '0'*count+num  
    molecule = multi_conformer(title+str(int(i)), num+ 'a.com', original_list)
    molecule.replace_coordinates()
    angles += [molecule.compute_planes()]
all_clusters = []
total_deviations = []
print(angles)
for i in range(len(angles)-1):
    comparison = True
    for j in all_clusters:
        if angles[i][0] in j:
           comparison = False
    if comparison != False:
        k = Compare(angles[i], angles[i+1:]).compare()
        all_clusters += [k[1]]
        total_deviations += k[2]
avg_deviation = statistics.mean(total_deviations)
stdev = statistics.stdev(total_deviations)
print(avg_deviation, stdev)
with open('cluster_file.csv', mode='w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(['base conformer', 'structures in cluster', 'size of cluster'])
    for i in all_clusters:
          writer.writerow([i[0], i, len(i)])
with open('deviations.csv', mode='w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(['RMSD Scores'])
    for i in total_deviations:
        writer.writerow([i])
with open('submitfiles', mode='w') as file:
    for i in all_clusters:
        file.write(str(i[0])+'\n')
    