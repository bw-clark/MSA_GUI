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
from calculate_variance import calculate_variance
class clusterer:
    def __init__(self, file_count, threshold, metric):
        self.file_count = file_count
        self.metric = metric
        self.visited = []
        self.threshold = threshold
        self.log = []
    def RMSD(self, i, q):
        sum = 0
        for k, j in zip(i[1:], q[1:]):
            diff = j-k
            if self.metric == 'A':
                if abs(diff) > pi:
                    diff = abs(diff) - 2*pi
            difference = sqrt(diff**2)
            sum += difference
        return sum

    def get_available_files(self):
        with open('afiles', 'r', newline='') as file:
            csv_reader = csv.reader(file)
            file_list = []
            for file in csv_reader:
                file_list += file
        return file_list

    def make_list(self, available_files):
        if self.metric == 'A':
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
            input1 = self.file_count 
            title = 'test'
            angles = []
            for i in range(int(input1)): #iterating through initial files
                    molecule = multi_conformer(title+str(int(i)), available_files[i], original_list)
                    molecule.replace_coordinates()
                    angles += [molecule.compute_planes()]
            return angles, total_list
        elif self.metric == 'D':
            self.log += ['finding interatomic distances: ']
            input1 = self.file_count 
            title = 'test'
            all_dist = []
            for i in range(int(input1)): #iterating through initial files
                    distances = BondedStructure(available_files[i], 'title')
                    k = distances.calculate_matrix()
                    all_dist += [k[3]]
            length = 0
            for i in k[0]:
                for distance in i:
                    length += 1
            self.log += [str(length) + ' unique interatomic distances found for ' + str(k[1]) + ' atoms!']
            return all_dist, k[1]
    def cluster_dbscan(self, allfiles, current_point_index, cluster_list, cluster_count):
          counter = 0
          print('Building Cluster, ' + str(cluster_count) + ' with current size ' + str(len(cluster_list[cluster_count])+1) + ' conformers', flush=True)
          self.log += ['Building Cluster, ' + str(cluster_count) + ' with current size ' + str(len(cluster_list[cluster_count])+1) + ' conformers']
          for i in allfiles:
              if i != 0:
                  counter += 1
          if counter <= 3:
              cluster_list[cluster_count] += [allfiles[current_point_index]]
              return cluster_list
          count = 0  
          current_point = allfiles[current_point_index]
          cluster_list[cluster_count] += [allfiles[current_point_index]]
          allfiles[current_point_index] = 0
          second_count = 0
          for i in allfiles:
              if i != 0:
                  second_count += 1
                  sum = self.RMSD(i,current_point)
                  if sum <= self.threshold:
                      return self.cluster_dbscan(allfiles, count, cluster_list, cluster_count)
                  if sum > self.threshold:
                      if second_count == counter-1:
                          counter = 0
                          saved = 0
                          for i in allfiles:
                               if i != 0:
                                   saved = counter
                               counter += 1
                          return self.cluster_dbscan(allfiles, saved, cluster_list + [[]], cluster_count + 1)
                      elif second_count != counter-1:
                          pass
              count += 1
    def centroids(self, clusters):
        new_set = []
        for cluster in clusters:
            average = []
            truer_average = ['cluster']
            if self.metric == 'A':
                for i in range(len(cluster[0][1:])):
                     average += [[0, 0]]
                true_average = ['cluster']
                for file in cluster:
                    count = 0
                    for angle in file[1:]:
                         x = math.cos((angle))
                         y = math.sin((angle))
                         currx = average[count][0]
                         curry = average[count][1]
                         average[count][0] = currx + x
                         average[count][1] = curry + y
                         count += 1
                for i in average:
                    truer_average += [[i[0]/len(cluster), i[1]/len(cluster)]]
                for i in truer_average[1:]:
                    x = i[0]
                    y = i[1]
                    true_average += [math.atan2(y, x)]
            elif self.metric == 'D':
                 for i in range(len(cluster[0][1:])):
                    average += [0]
                 true_average = ['cluster']
                 for file in cluster:
                     count = 0
                     for distance in file[1:]:
                         next = distance
                         curr = average[count]
                         average[count] = curr + next
                         count += 1
                 for i in average:
                     truer_average += [i/len(cluster)] 
            if self.metric == 'D':
                new_set += [truer_average]
            if self.metric == 'A':
                new_set += [true_average]
        return new_set

    def determine_closest_to_centroid(self, centroids, clusters):
        representative_clusters = [] 
        for cluster in clusters:
            for centroid, file in zip(centroids, cluster):
                comparison_list = [] 
                for avg_angleset, specific_angleset in zip(centroids, cluster):
                    sum = self.RMSD(specific_angleset, avg_angleset)
                    comparison_list += [[sum]]
            min_comparison = min(comparison_list)
            #max_comparison = max(comparison_list)
            representative_clusters += [cluster[comparison_list.index(min_comparison)][0]]  
            #representative_clusters += [cluster[comparison_list.index(max_comparison)][0]]
        return representative_clusters

    def controller(self):
        print('Initialized DBSCANS Clustering', flush=True)
        file_list = self.get_available_files()
        if self.file_count > len(file_list):
            self.log += ['Error Requested File Count of ' + str(self.file_count) + ' Greater than total available files: ' + str(len(file_list))]
            print('Error Requested File Count of ' + str(self.file_count) + ' Greater than total available files: ' + str(len(file_list))) 
            return
        self.log += ['Initialized DBSCANS Clustering']
        k, qual_list=self.make_list(file_list)        
        j=self.cluster_dbscan(k.copy(), 0, [[]], 0)
        m = self.centroids(j)
        representative_clusters = self.determine_closest_to_centroid(m, j)
        print('Finished DBSCANS Clustering: ' + str(len((j))) + ' clusters found!', flush=True)
        self.log += ['Finished DBSCANS Clustering: ' + str(len((j))) + ' clusters found!']
        lengths = []
        for cluster in j:
            length = 0
            for file in cluster:
                length += 1
            lengths += [length]
        for represent, length in zip(representative_clusters, lengths):
            self.log += [represent +' ' + str(length)]
        with open('job_list', mode='w', newline='') as file1:
            for i in representative_clusters:
                file1.write(str(i)+'\n') 
        with open('dbscans.log', mode='w', newline='') as file2:
            writer = csv.writer(file2)
            for i in self.log:
                writer.writerow([i])
            
	

number_of_files = sys.argv[1]
threshold = sys.argv[2]
metric = sys.argv[3]
if metric.upper() in ['D', 'DISTANCE', 'DIST', 'DIS', 'DI' ]:
    metric = 'D'
elif metric.upper() in ['A', 'ANGLE', 'ANG', 'AN', 'ANGL' ]:
    metric = 'A'
 
new_object = clusterer(int(number_of_files), float(threshold), metric)
k = new_object.controller()

