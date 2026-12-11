import csv
import statistics
import sys
import random
import math
import numpy as np
from math import sqrt
from math import pi as pi
from vector import Vector
from bond import Molecule
from reader import multi_conformer
from bond_computer import BondedStructure
 
sys.setrecursionlimit(1000000)
class db_scan_compare:
    def __init__(self, file_count, threshold, metric, verbose=0):
        self.file_count = file_count
        self.verbose = verbose
        self.metric = metric
        self.visited = []
        self.threshold = threshold
        self.log = []
        self.sphericity_l = []

    def RMSD(self, i, q):
        '''Calcualte RMSD b/w two groups of angles/distances'''
        sum_ = 0
        if self.metric in ['A', 'D']:
            for k, j in zip(i[1:], q[1:]):
                diff = j-k
                if self.metric == 'A':
                    if abs(diff) > pi:
                        diff = abs(diff) - 2*pi
                difference = diff**2
                sum_ += difference
                sum_ = sqrt(sum_/len(i[1:]))
        elif self.metric == 'C':
            diff = 0
            for p1, p2 in zip(i[1],q[1]):
                diff += (p1[0]-p2[0])**2+(p1[1]-p2[1])**2 +(p1[2]-p2[2])**2
            diff = diff/len(i[1:])
            sum_ = diff**(1/2)
        return sum_

    def cluster_dbscan(self, allfiles, current_point_index, cluster_list, cluster_count):
        '''DBSCAN Algorithm (badly) implemented'''
        counter = 0
        print('Building Cluster, ' + str(cluster_count) + ' with current size ' + str(len(cluster_list[cluster_count])+1) + ' conformers', flush=True)
        if self.verbose > 0:
            self.log += ['Building Cluster, ' + str(cluster_count) + ' with current size ' + str(len(cluster_list[cluster_count])+1) + ' conformers']
        for i in allfiles:
            if i != 0:
                counter += 1
        if counter <= 1:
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
                        counted = 0
                        saved = 0
                        for i in allfiles:
                            if i != 0:
                                saved = counted
                                break
                            counted += 1
                        return self.cluster_dbscan(allfiles, saved, cluster_list + [[]], cluster_count + 1)
                    elif second_count != counter-1:
                        pass
            count += 1

    def centroids(self, clusters):
        '''Calculate centroid of each cluster'''
        new_set = []
        for cluster in clusters:
            average = []
            truer_average = ['cluster']
            empty = False
            if len(cluster) == 0:
                 new_set += [random.choice(allfiles)]
                 empty = True
            elif self.metric == 'A':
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
            elif self.metric == 'C':
                file_list = []
                for file in cluster:
                    file_list.append(file[1])
                
                file_list = np.array(file_list)
                centroid = np.mean(file_list, axis=0)
                centroid = ['cluster', centroid]
                new_set.append(centroid)
            if self.metric == 'D' and empty == False:
                new_set += [truer_average]
            if self.metric == 'A' and empty == False:
                new_set += [true_average]
        return new_set
    def determine_closest_to_centroid(self, centroids, clusters):
        '''Determine closest structure to centroid'''
        representative_clusters = []
        full_list = [] 
        for cluster in clusters:
            if len(cluster) == 0:
                print('empty cluster')
            elif len(cluster) > 0:
                for centroid, file in zip(centroids, cluster):
                    comparison_list = [] 
                    for avg_angleset, specific_angleset in zip(centroids, cluster):
                        sum = self.RMSD(specific_angleset, avg_angleset)
                        comparison_list += [[sum]]
                min_comparison = min(comparison_list)
                try:
                    representative_clusters += [cluster[comparison_list.index(min_comparison)][0]]  
                    full_list +=[cluster[comparison_list.index(min_comparison)]]
                except:
                    print('EMPTY CLUSTER :/')
        return representative_clusters

    def determine_closest_to_centroid(self, centroids, clusters):
        representative_clusters = [] 
        for cluster in clusters:
            if len(cluster) <= 10000:                
                for centroid, file in zip(centroids, cluster):
                    comparison_list = [] 
                    for avg_angleset, specific_angleset in zip(centroids, cluster):
                        sum = self.RMSD(specific_angleset, avg_angleset)
                        comparison_list += [[sum]]
                min_comparison = min(comparison_list)
                representative_clusters += [cluster[comparison_list.index(min_comparison)][0]]  

        return representative_clusters

    def controller(self, file_list, k, log=True):
        print('Initialized DBSCANS Clustering', flush=True)
        self.clusters =self.cluster_dbscan(k.copy(), random.randint(0,self.file_count-1), [[]], 0)
        self.centroid_list = self.centroids(self.clusters)
        self.representative_clusters = self.determine_closest_to_centroid(self.centroid_list, self.clusters)
        print('Finished DBSCANS Clustering: ' + str(len((self.clusters))) + ' clusters found!', flush=True)
        self.log += ['Finished DBSCANS Clustering: ' + str(len((self.clusters))) + ' clusters found!']
        self.log += ['========================================================================']

        lengths = []
        for cluster in self.clusters:
            length = 0
            for file in cluster:
                length += 1
            lengths += [length]
        if log == True:
            with open('job_list', mode='w', newline='') as file1:
                for i in self.representative_clusters:
                    file1.write(str(i)+'\n') 
            with open('dbscans.log', mode='w', newline='') as file2:
                writer = csv.writer(file2)
                for i in self.log:
                    writer.writerow([i])
            
	
if '__name__' == '__main__': 
    number_of_files = sys.argv[1]
    threshold = sys.argv[2]
    metric = sys.argv[3]
    if metric.upper() in ['D', 'DISTANCE', 'DIST', 'DIS', 'DI' ]:
        metric = 'D'
    elif metric.upper() in ['A', 'ANGLE', 'ANG', 'AN', 'ANGL' ]:
        metric = 'A'
    
    new_object = db_scan_compare(int(number_of_files), float(threshold), metric)
    k = new_object.controller()

