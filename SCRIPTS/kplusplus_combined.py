import csv
import statistics
import sys
import random
import numpy as np
import math
from math import sqrt
from math import pi as pi
from vector import Vector
from bond import Molecule
from reader import multi_conformer
from bond_computer import BondedStructure
class K_means_compare:
    def __init__(self, file_count, cycle_count, cluster_count, metric, verbose=0):
        '''Initialize KMeans Object
        Kwargs:
            file_count: number of files in current directory
            cycle_count: max number of K-means iterations
            cluster_count: number of K clusters to find
            metric: Dihedral angle or Interatomic Distance Clustering
        '''
        self.file_count = file_count
        self.cycle_count = cycle_count
        self.cluster_count = cluster_count
        self.saved = cluster_count
        self.metric = metric
        self.length = 0
        self.log = []
        self.verbose=verbose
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

    def initial_cluster(self, all_files, clusters, prevcluster, prevcomparisons):
        '''Perform initial clustering for K-means'''
        files = all_files
        if self.cluster_count == 0: 
            print('Finished Finding Intial K++ Means Clusters!', flush=True)
            self.log += ['Finished Finding Initial K++ Means Clusters!'] 
            cluster_list = []
            for i in range(0, self.saved):
                cluster_list += [[]]

            return [clusters, cluster_list]
                
            return clusters
        elif self.saved == self.cluster_count:
            clusters = []
            new_cluster = random.choice(all_files)
            clusters += [new_cluster]
            files.remove(new_cluster)
            self.cluster_count -= 1
            if self.verbose > 0:
                self.log += ['Chosen Initial Cluster: ' + new_cluster[0]]
            return self.initial_cluster(files, clusters, new_cluster, None)
        elif self.cluster_count == self.saved-1:
            self.log += ['Making Initial Comparisons']
            comparisons = self.compare(files, prevcluster)
            choice = self.weighted_choice(files, comparisons)
            if self.verbose > 0:
                print(self.verbose)
                print('GOT HERE BY MISTAKE!!!', flush=True)
                self.log += [str(choice[0]) + ' Selected as Next Cluster']
            clusters += [choice]
            files.remove(choice)
            self.cluster_count -= 1
            return self.initial_cluster(files, clusters, choice, comparisons)
        else:
            comparisons = self.compare(files, prevcluster)
            new_comparisons = []
            for i, j in zip(comparisons, prevcomparisons):
                if i >= j:
                    new_comparisons += [i]
                elif i < j:
                    new_comparisons += [j]
            choice = self.weighted_choice(files, new_comparisons)
            clusters += [choice]
            if self.verbose > 0:
                self.log += [str(choice[0]) + ' Selected as Next Cluster']
            files.remove(choice)
            self.cluster_count -= 1
            return self.initial_cluster(files, clusters, choice, new_comparisons)
    def compare(self, files, cluster):
        '''Compare one cluster center to all other files'''
        comparisons = []
        for i in files:
            sum = self.RMSD(i, cluster)
            comparisons += [sum]
        return comparisons

    def weighted_choice(self, files, weights):
        '''Choose next cluster center based on K-means ++ weights'''
        setweight = 0
        totalweight = sum(weights)
        r = random.uniform(0, totalweight)
        for i, j in zip(files, weights):
            setweight += j
            if setweight >= r:
                choice = i
                return choice


    def second_cluster(self, initial_centroids, initial_clusters, all_files):
        '''Iterate over initial cluster centers'''
        clusters = initial_clusters
        for i in all_files:
            comparisons = []
            for q in initial_centroids:
                sum_ = self.RMSD(i, q)
                comparisons.append(sum_)
            min_comparison = min(comparisons)
            clusters[comparisons.index(min_comparison)] += [i]
        return clusters

    def centroids(self, clusters, allfiles):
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
               

    def silhoutte_scores(self, centroids, clusters):
        '''Calculate total and by cluster silhoutte scores'''
        cluster_list_ai = []
        cluster_list_si = [] 
        for indx, cluster in enumerate(clusters, start=0):
            list_ai = []
            list_si = []
            for file in cluster:
                ai = 0
                si = 0
                centroid_distances=[]
                for index, centroid in enumerate(centroids, start=0):
                    if index == indx:
                        continue
                    centroid_distances.append(self.RMSD(file, centroid))
                min_val = min(centroid_distances)
                cluster_idx = centroid_distances.index(min_val)
                for sec_file in cluster:
                    ai += self.RMSD(file, sec_file)
                for ter_file in clusters[cluster_idx]:
                    si += self.RMSD(file, ter_file)
                ai = ai/len(cluster)
                si = si/(len(clusters[cluster_idx])+1)
                list_ai.append(ai)
                list_si.append(si)
            cluster_list_ai.append(list_ai)
            cluster_list_si.append(list_si)
        all_silh_scores = []
        for cluster_ai, cluster_si in zip(cluster_list_ai, cluster_list_si):
            score = 0
            for ai, si in zip(cluster_ai, cluster_si):
                if ai == 0 and si == 0:
                   continue
                score += (si - ai)/max(ai,si)
            if len(cluster_ai) == 0:
                continue
            score = score/len(cluster_ai)
            all_silh_scores.append(score)
        avg_silh = sum(all_silh_scores)/len(all_silh_scores)
        return all_silh_scores, avg_silh
    def controller(self, file_list, k, log=True):
        '''Perform K-Means Algorithm'''
        count = self.saved
        #file_list = self.get_available_files()
        print('Assigning Initial Cluster Points!', flush=True)
        j = self.initial_cluster(k.copy(), [], [], [])
        saved_cluster_list = j
        z = self.second_cluster(j[0], j[1], k)
        m = self.centroids(z, k)
        print('Finished Initial Clustering!')
        self.log += ['Beginning To Assign Input Files to Selected Clusters']
        counter = 0
        convergence = 0
        convergence_percent = 0
        true_count = 0
        looped_count = 0
        reshuffle_count = 0
        status = ''
        self.log += ['========================================================================']
        self.log += ['Averaging Clusters and Beginning Cluster Cycle']
        self.log += ['========================================================================']
        while convergence == 0:
            if counter == 0: 
                saved_clusters = m
            else:
                saved_clusters = q
            counter += 1
            new_clusters = []

            for i in range(count):
                new_clusters += [[]]

            q = self.second_cluster(m, new_clusters, k)
            m = self.centroids(q, k)
            score = 0                
            for i, j in zip(q, saved_clusters):
                if i == j:
                   score += 1 

            saved_convergence = convergence_percent
            convergence_percent = (100*score)/self.saved
            print(str(convergence_percent) + '% Converged after ' + str(counter) + ' cycles', flush=True)
            self.log += [str(convergence_percent) + '% Converged after ' + str(counter) + ' cycles']
            if saved_convergence == convergence_percent:
                looped_count += 1
            if looped_count > 3:
                reshuffle_count += 1
            if saved_convergence != convergence_percent:
                looped_count = 0
                reshuffle_count = 0
            if score == self.saved:
                true_count += 1
            if true_count == 1:
                convergence = 1 
                self.log += [str(counter) + ' cycles to converge']
                print(str(counter) + ' cycles to converge', flush=True)
            if score != self.saved:
                true_count = 0
            if counter >= self.cycle_count:
                convergence = 1
                print('did not converge after ' + str(self.cycle_count) + ' cycles.' + str(convergence_percent) + '% Converged', flush=True)
                self.log += ['ERROR: ' + 'did not converge after ' + str(self.cycle_count) + ' cycles.' + str(convergence_percent) + '% Converged']
            if reshuffle_count != 0:
                print('reshuffling ' + str(reshuffle_count) + ' times', flush=True)
                self.log += ['Reshuffling ' + str(reshuffle_count) + ' times due to local convergence!']
            if count != 0:
                curr = self.determine_closest_to_centroid(m, q)

            for i in range(reshuffle_count):
                m[random.randint(0,len(m)-1)] = k[random.randint(0, len(k)-1)]

            if count != 0:
                silh, self.avg_silh = self.silhoutte_scores(m, q)
                if self.verbose > 0:
                    self.log += ['Silhoutte Score | Representative Clusters | Cluster Size | Files']
                    clusters = []
                    counted = 0
                    for i in q:
                        clusters += [[]]
                        for structure in i:
                            clusters[counted] += [structure[0]]
                        counted += 1
                    self.log += []
                    self.log += []
                    for cluster, all, score in zip(curr, clusters, silh):
                        self.log += [str(score) + ' ' + str(cluster) + ' ' + str(len(all)) + ' ' + str(all)]
                    self.log += ['Total Silhoutte Score: ', str(self.avg_silh)]
                    self.log += []
                    self.log += []
        if status == 'failed':
            return 'BAD'
        self.representative_clusters = self.determine_closest_to_centroid(m, q)
        self.clusters = q
        self.centroid_list = m
        if log == True:
            with open('kmeans.log', mode='w', newline='') as file:
                writer = csv.writer(file)
                for i in self.log:
                    writer.writerow([i])
            with open('job_list', mode='w', newline='') as file1:
                for i in self.curr:
                    file1.write(str(i)+'\n') 
        return m

#Parameters for handling inputs
if __name__ == '__main__':
    number_of_files = sys.argv[1]
    number_of_expected_clusters = sys.argv[2]
    max_cycles = sys.argv[3]
    metric = sys.argv[4]
    if metric.upper() in ['D', 'DISTANCE', 'DIST', 'DIS', 'DI' ]:
        metric = 'D'
    elif metric.upper() in ['A', 'ANGLE', 'ANG', 'AN', 'ANGL' ]:
        metric = 'A'

    new_object = K_means_compare(int(number_of_files), int(max_cycles), int(number_of_expected_clusters), metric)
    k = new_object.controller(log=True)
