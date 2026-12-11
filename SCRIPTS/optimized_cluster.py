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
from align_structure_list import align_structure_list
from kplusplus_combined import K_means_compare
from dbscan_combined import db_scan_compare
from threshhold_clusterer import thresh_cluster
import matplotlib 
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt

class Clusterer():
        def __init__(self, file_name, algor, file_count=10, metric='D', thresh = 0, cluster_count = 0, max_cycle=0, verbosity=1, weights=False, PCA='True', iterations=10):
            '''Initialize KMeans Object
                Kwargs:
                    algor: K, D, T 
                        K-means algorithm
                        DBSCANS Algorithm
                        Threshold Algorithm (experimental)
                    file_count: number of files in current directory
                    cycle_count: max number of K-means iterations
                    cluster_count: number of K clusters to find
                    metric: Dihedral angle or Interatomic Distance Clustering
                    cluster_count:  number of clusters "K" for K-means
                    max_cycle: max number of cycles for k-means
                    verbosity: verbosity of output (currently 0 or 1)
                    weights: use weights for clustering (currently not implemented)
                    PCA: Perform principle component analysis on data before clustering
                    iterations: number of times to repeat clustering process for optimized clusters. 
                '''
            
            if algor in ['K-Means', 'K','K-Means++']:
                self.algor_name = 'K-Means++'
                algor = 'K'
                self.filename = 'kmeans.log'
            elif algor in ['DBSCANS', 'D']:
                self.algor_name = 'DBSCANs'
                algor = 'D'
                self.filename = 'dbscans.log'
            else:
                algor = 'T'
                self.algor_name = 'Threshold'
                self.filename = 'thresh.log'
            if metric in ['D', 'Distance']:
                self.metric_name = 'Interatomic Distance'
            if metric in ['A', 'Angle']:
                self.metric_name = 'Dihedral Angles'
            if metric in ['C', 'Coordinates']:
                self.metric_name = 'Aligned Coordinate Distance'
            self.verbosity = verbosity
            self.algor=algor
            self.file_count = file_count
            self.cycle_count = max_cycle
            self.cluster_count = cluster_count
            self.saved = cluster_count
            self.metric = metric      
            self.length = 0
            self.thresh = thresh
            self.weights = weights
            self.log = []
            self.do_PCA=PCA
            self.iter = iterations
            self.file_name = file_name

        def kernel(self):
            self.log+=['Initialized Clustering Job With the Following Inputs']
            self.log += ['========================================================================']
            self.log+=['Clustering Algorithm: '+ self.algor_name]
            self.log+=['Files to Cluster Count: '+ str(self.file_count)]
            self.log+=['Clustering Metric: '+ self.metric_name]
            self.log+=['Principle Component Analysis: ' + self.do_PCA]
            self.log+=['Number of Clustering Runs: ' + str(self.iter)]
            self.log += ['========================================================================']
            if self.algor =='K':
                self.log += ['Number of Clusters (K): '+ str(self.cluster_count)]
                self.log += ['Max Number of Cycles (N): '+ str(self.cycle_count)]

            if self.algor =='D' or self.algor=='T':
                self.log += ['Epsilon (Search Radius) '+ str(self.thresh)]
            self.log += ['========================================================================']

            count = self.saved
            file_list = self.get_available_files()
            if self.file_count > len(file_list):
                self.log += ['Error Requested File Count of ' + str(self.file_count) + 'Greater than total available files: ' + str(len(file_list))]
                print('ERROR: REQUESTED TOO MANY FILES!')
                return 
            if self.metric in ['A', 'D']:
                k = self.make_list(file_list)
            elif self.metric == 'C':
                self.log += ['Aligning Structures with Kabsch Algorithm']
                align = align_structure_list(self.file_name, self.file_count, write=False)
                k = align.kernel()
            if self.do_PCA == 'True':
                k = self.PCA(k, file_list, vis=True)
            sphere_l = []
            average_sphere_l = []
            self.avg_silh_list = []
            silh_list = []
            inertia_list =[]
            self.avg_inertia_list = []
            cluster_list = []
            centroid_list = []
            representative_clusters_list = []
            self.all_cluster_list = []
            count = 1
            for cycle in range(self.iter):
                if self.algor == 'K':
                    self.log += []
                    self.log += ['Initializing Iteration ' + str(count) + ' of KMEANS Clustering Algorithm']
                    self.log += []
                    self.log += ['========================================================================']
                    self.clusterer = K_means_compare(self.file_count,self.cycle_count,self.cluster_count, self.metric)
                    self.clusterer.controller(file_list, k, log=False)
                    
                if self.algor == 'D':
                    self.log += []
                    self.log += ['Initializing Iteration ' + str(count) + ' of DBSCANS Clustering Algorithm']
                    self.log += []
                    self.log += ['========================================================================']
                    self.clusterer = db_scan_compare(self.file_count, self.thresh, self.metric)
                    self.clusterer.controller(file_list, k, log=False)
                    self.log += ['Cluster Sphericity Scores']
                    self.log += self.clusterer.sphericity_l

                if self.algor == 'T':
                    self.log += []
                    self.log += ['Initializing Iteration ' + str(count) + ' of ThreshHold Clustering Algorithm']
                    self.log += []
                    self.log += ['========================================================================']
                    self.clusterer = thresh_cluster(self.thresh, k)
                    self.structures = self.clusterer.kernel()
                if self.algor != 'T':
                    self.silh, self.silh_avg = self.silhoutte_scores(self.clusterer.centroid_list, self.clusterer.clusters)
                    self.sphere, self.sphere_avg = self.sphericity(self.clusterer.clusters)
                    self.inertia, self.inertia_avg = self.inertia_scores(self.clusterer.centroid_list, self.clusterer.clusters)
                    average_sphere_l.append(self.sphere_avg)
                    self.avg_silh_list.append(self.silh_avg)
                    silh_list.append(self.silh)
                    self.avg_inertia_list.append(self.inertia_avg)
                    inertia_list.append(self.inertia)
                    cluster_list.append(self.clusterer.clusters)
                    centroid_list.append(self.clusterer.centroids)
                    representative_clusters_list.append(self.clusterer.representative_clusters)
                    self.log.extend(self.clusterer.log)
                    self.log += ['Silhoutte Score | Inertia | Sphericity | Representative Structure | Cluster Size | Files']
                    self.clusters = []
                    counted = 0
                    for i in self.clusterer.clusters:
                        self.clusters += [[]]
                        for structure in i:
                            self.clusters[counted] += [structure[0]]
                        counted += 1
                    self.log += ['========================================================================']
                    self.log += []
                    for cluster, all, score, ine, sp in zip(self.clusterer.representative_clusters, self.clusters, self.silh, self.inertia, self.sphere):
                        self.log += [str(round(score,2)) + ' ' + str(round(ine,2)) + ' ' + str(sp)+' '+str(cluster) + ' ' + str(len(all)) + ' ' + str(all)]
                    self.log += ['========================================================================']
                    self.log += ['Total Silhoutte Score: ', str(round(self.silh_avg,2))]
                    self.log += ['Total Inertia: ', str(round(self.inertia_avg,2))]
                    self.log += ['Total Sphericity: ', str(round(self.sphere_avg,4))]
                    self.log += ['========================================================================']
                    self.all_cluster_list.append(self.clusters)
                    count+=1
            if self.algor != 'T':
                self.best_silh = max(self.avg_silh_list)
                self.best_inertia = min(self.avg_inertia_list)
                best_idx = self.avg_silh_list.index(self.best_silh)
                self.best_clusters = cluster_list[best_idx]
                self.avg_structures = self.average_structures(self.all_cluster_list[best_idx])
                best_centroids = centroid_list[best_idx]
                self.best_rep_clusters = representative_clusters_list[best_idx]
                self.cluster_count = len(self.best_rep_clusters)
                self.log += ['Overall Run Statistics']
                self.log += ['========================================================================']
                self.log += ['Clustering Performed ' + str(self.iter) +' Times']
                self.log += ['Total Silhoutte and Inertia Scores by Run']
                self.log += ['========================================================================']
                s = ['Silhoutte Scores']
                r_silh = [round(num, 2) for num in self.avg_silh_list]
                s.extend(r_silh)
                i = ['Inertia']
                r_iner = [round(num, 2) for num in self.avg_inertia_list]
                i.extend(r_iner)

                sp = ['Sphericity']
                sp.extend(round(num, 5) for num in average_sphere_l)
                self.log += s
                self.log += i
                self.log += sp
                self.log += ['Total Silhoutte and Inertia Scores by Run']
                self.log += ['========================================================================']
                self.log += ['Choosing Run ' + str(best_idx+1) + ' With Max Silhoutte Score ' + str(round(self.best_silh,5)) + ' to Write Representative Clusters!']
                self.log += ['Clusters with Average Rotated RMSD', self.total_RMSD]
            if self.verbosity > 0:
                self.write_output(self.filename)

        def write_output(self, log_name):
            if self.algor == 'T':
                names = []
                for structure in self.structures:
                    names.append(structure[0])
                self.best_rep_clusters = names
            with open('job_list', mode='w', newline='') as file1:
                for i in self.best_rep_clusters:
                    file1.write(str(i)+'\n')
            with open(log_name, mode='w', newline='') as file:
                writer = csv.writer(file, quoting=csv.QUOTE_NONE, escapechar='|')
                for i in self.log:
                    writer.writerow([i])
        def get_available_files(self):
            '''Find available files in the cwd'''
            with open(self.file_name, 'r', newline='') as file:
                csv_reader = csv.reader(file)
                file_list = []
                for file in csv_reader:
                    file_list += file
            return file_list

        def make_list(self, available_files):
            '''Calculate dihedral angles/interatomic distances for all conformers'''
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
                self.length = len(total_list)
                self.log += total_list
                input1 = self.file_count 
                title = 'test'
                angles = []
                for i in range(int(input1)): #iterating through initial files
                        print(available_files[i])
                        molecule = multi_conformer(title+str(int(i)), available_files[i], original_list)
                        molecule.replace_coordinates()
                        angles += [molecule.compute_planes()]
                if self.weights == True:
                    weighting_matrix = []
                    electronegativity = {'C':2.55, 'H':2.20, 'O':3.44, 'N':3.04, 'S':2.58}
                    for angle in total_list:
                        weight = 0
                        for char in angle:
                            if char.isalpha():
                                weight += electronegativity[char]
                        weighting_matrix.append(weight)
                    weighting_matrix = np.array(weighting_matrix)
                    weighting_matrix = weighting_matrix/max(weighting_matrix)
                    new_angles = []                        
                return angles
            elif self.metric == 'D':
                self.log += ['finding interatomic distances: ']
                input1 = self.file_count 
                title = 'test'
                all_dist = []
                for i in range(int(input1)): #iterating through initial files
                        distances = BondedStructure(available_files[i], 'title')
                        k = distances.calculate_matrix()
                        all_dist += [k[3]]
                self.length = 0
                for i in k[0]:
                    for distance in i:
                        self.length += 1
                self.log += [str(self.length) + ' unique interatomic distances found for ' + str(k[1]) + ' atoms!']
                return all_dist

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

        def average_structures(self, cluster_list):
            avg_structures = []
            clusters =[]
            count = 0
            cluster_count =0
            self.RMSD_list = []
            for filenames in cluster_list:
                if len(filenames) > 1:
                    cluster_count+=1
                    aligned = align_structure_list(self.file_name, len(filenames), write=False,avg=True, file_names=filenames)
                    avg_struct, atom_list, cluster, RMSD = aligned.kernel()
                    clusters.append(cluster)
                    self.RMSD_list.append(RMSD)
                else: 
                    avg_struct = 'None'
                avg_structures.append(avg_struct)
                count += 1
            if len(self.RMSD_list) > 0:
                self.total_RMSD = sum(self.RMSD_list)/len(self.RMSD_list)
            else:
                self.total_RMSD = 0
            if self.verbosity > 0:
                for i, structure in enumerate(avg_structures):
                    if not isinstance(structure, str):
                        self.write_file(atom_list, structure, 'cluster'+str(i), mode='average', cluster=0)
                for i, cluster in enumerate(clusters):
                    for structure in cluster:
                        self.write_file(atom_list, structure[1], structure[0][:-4], mode='individual', cluster=i)
        def write_file(self,atom_list, coordinates, filename, mode, cluster):
            if mode == 'average':
                filename += '_avg_.com'
            elif mode=='individual':
                filename+='cluster_'+str(cluster)+'__.com'
            
            with open(filename, mode='w') as file:
                writer = csv.writer(file, quoting=csv.QUOTE_NONE, )
                writer.writerow(['%chk='+filename+'.chk'])
                writer.writerow(['#p opt freq 3-21g'])
                writer.writerow([])
                writer.writerow(['Average Structure for Cluster '+filename[7:]])
                writer.writerow([])
                writer.writerow(['0 1'])
                for a, xyz in zip(atom_list[0], coordinates):
                    xyz = list(xyz)
                    xyz.insert(0, a)
                    writer.writerow(xyz)

        def inertia_scores(self, centroids, clusters):
            inertia_list = []
            for centroid, cluster in zip(centroids, clusters):
                inertia = 0
                for structure in cluster:
                    inertia += self.RMSD(centroid, structure)
                inertia_list.append(inertia)
            avg_inertia = sum(inertia_list)/(len(inertia_list))
            return inertia_list, avg_inertia
        def silhoutte_scores(self, centroids, clusters):
            if len(centroids) == 1:
                return [0], 0
            '''Calculate total and by cluster silhoutte scores'''
            cluster_list_ai = []
            cluster_list_si = [] 
            for indx, cluster in enumerate(clusters, start=0):
                list_ai = []
                list_si = []
                if len(cluster) == 1:
                    list_ai.append('na')
                    list_si.append('na')
                    cluster_list_ai.append(list_ai)
                    cluster_list_si.append(list_si)
                else:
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
            full_score_list = []
            for cluster_ai, cluster_si in zip(cluster_list_ai, cluster_list_si):
                score = 0
                for ai, si in zip(cluster_ai, cluster_si):
                    if ai == 0 and si == 0:
                        continue
                    if ai == 'na' and si == 'na':
                        new_score = 0
                    else:
                        new_score = (si - ai)/max(ai,si)
                    score += new_score
                    full_score_list.append(new_score)
                if len(cluster_ai) == 0:
                    continue
                score = score/len(cluster_ai)
                all_silh_scores.append(score)
            avg_silh = sum(full_score_list)/len(full_score_list)
            return all_silh_scores, avg_silh
        def PCA(self,file_list, filename=None, vis=True, mode=None):
            if mode != 'Sphericity':
                self.log+=['Initiating Principle Component Analysis']
                print('Initializing Principle Component Analysis', flush=True)
                self.log += ['========================================================================']
            all_dims = []
            if filename == None:
                filename = []
            #print(file_list[-1])
            for structure in file_list:
                dims = structure[1:]      
                if filename == None:
                    filename.append(structure[0])              
                all_dims.append(dims)
            all_dims = np.array(all_dims)
            norm_all_dims=[]
            if mode != 'Sphericity':
                self.log+=['Centering and Normalizing Feature Space']
            if self.metric == 'D':
                for feature in all_dims.T:
                    norm_feature = []
                    for value in feature:
                        if value != 0:
                            #print(np.max(feature), np.min(feature), value)
                            value = value - np.mean(feature) #center data
                            norm_feature.append((value-np.min(feature))/(np.max(feature)-np.min(feature))) #normalize
                        elif value == 0:
                            norm_feature.append(0)
                    norm_all_dims.append(norm_feature)
                all_dims = np.array(norm_all_dims)
            if self.metric == 'A':
                all_dims = np.array(all_dims).T
            if mode != 'Sphericity':
                self.log+=['Calculating Covariance Matrix Eigenvalues/Eigenvectors']
                self.log += ['========================================================================']
            if self.metric=='C':
                vectors = []
                for structure in all_dims:
                    structure = structure.flatten()
                    vectors.append(structure)
                all_dims = np.array(vectors)
            cov = np.cov(all_dims)
            eigen_vals, eigen_vectors = np.linalg.eigh(cov)
            if mode == 'Sphericity':
                return eigen_vals

            alpha = 0.01
            max_eigenval = np.max(eigen_vals)
            self.log += ['Keeping PCA Eigenvectors with EigenValue > ' + str(round(alpha*max_eigenval))]
            eigen_vects = []
            best_eigen_vals = []
            for eig_val, eig_vec in zip(eigen_vals, eigen_vectors):
                if eig_val > alpha*max_eigenval:
                    eigen_vects.append(eig_vec)
                    best_eigen_vals.append(eig_val)
            unit_vecs = []
            num = len(best_eigen_vals)
            self.log+=['Kept '+str(num) + ' Eigenvectors with Eigenvalues:']
            self.log+=best_eigen_vals[::-1]
            self.log += ['========================================================================']

            self.log+=['Transforming Features to PCA Basis']
            for eig_vec in np.array(eigen_vects):
                norm = np.linalg.norm(eig_vec)
                normalized_v = eig_vec/norm
                unit_vecs.append(normalized_v)
            unit_vecs = np.array(unit_vecs)
            transformed_data = unit_vecs@all_dims
            transformed_final = []
            for filename, structure in zip(filename, transformed_data.T):
                list_1 = [filename]
                list_1.extend(list(structure))
                transformed_final.append(list_1)
            if vis:
                self.log+=['Visualizing PCA1/PCA2 Distribution Function']
                self.log+=['Saved Plot to File distribution.png']
                unit_vecs_2d = unit_vecs[-2:]
                transformed_2d = np.array(unit_vecs_2d)@all_dims
                plt.scatter(x=transformed_2d[0], y=transformed_2d[1])
                plt.xlabel('PC1 with EigenVal: '+str(round(eigen_vals[-1],2)))
                plt.ylabel('PC2 with EigenVal: '+str(round(eigen_vals[-2],2)))
                plt.savefig('distribution.png')
                plt.close()
            self.log+=['Finished Principle Component Analysis']
            print('Finished Principle Component Analysis', flush=True)
            self.log += ['========================================================================']
            return transformed_final
        def sphericity(self, cluster_list):
            self.log+=['Calculating Sphericity of Cluster Distribution']
            sphericity_l = []
            for cluster in cluster_list:
                if len(cluster) >= 4:
                    eigen_vals = self.PCA(cluster, mode='Sphericity')
                    if abs(-len(cluster)+1) < len(eigen_vals):
                        eigen_val_n = eigen_vals[-len(cluster)+1:]
                    else:
                        eigen_val_n = eigen_vals
                    product = np.prod(eigen_val_n)
                    if product < 0:
                        product == abs(product)
                    geom_mean = product**(1/len(eigen_val_n))
                    arith_mean = np.mean(eigen_val_n)
                    sphericity = round(geom_mean/arith_mean,4)
                    sphericity_l.append(sphericity)
                else:
                    sphericity_l.append('nan')
            count = 0
            s_tot = 0
            for s_val in sphericity_l:
                if s_val != 'nan':
                    s_tot += s_val
                    count+=1
            if count != 0:
                avg_sphericity=s_tot/count
            else:
                avg_sphericity=0
            return sphericity_l, avg_sphericity

if __name__ == '__main__':
    algor = sys.argv[1]
    number_of_files = sys.argv[2]
    metric = sys.argv[3]
    clustering_thresh=sys.argv[4]
    number_of_expected_clusters = sys.argv[5]
    max_cycles = sys.argv[6]
    PCA = sys.argv[7]
    count = int(sys.argv[8])
    file_name = sys.argv[9]

    if metric.upper() in ['D', 'DISTANCE', 'DIST', 'DIS', 'DI' ]:
        metric = 'D'
    elif metric.upper() in ['A', 'ANGLE', 'ANG', 'AN', 'ANGL' ]:
        metric = 'A'
    
    new_object = Clusterer(file_name, algor, int(number_of_files), metric, float(clustering_thresh), int(number_of_expected_clusters), int(max_cycles),1, PCA=PCA, iterations=count)
    new_object.kernel()