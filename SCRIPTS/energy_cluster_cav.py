from optimized_cluster import Clusterer
import matplotlib 
matplotlib.use("TkAgg")
import os
import numpy as np
import shutil
import math
import subprocess
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.gridspec as gridspec
from align_structure_list import align_structure_list
import sys
import csv
import statistics
class energy_cluster():
    def __init__(self, file_name, file_count, algorithm, metric, PCA, iter1, energy_file_name, pop_thresh, param):
        self.algor = algorithm
        self.filename = file_name
        self.metric=metric
        self.PCA = PCA
        self.count = int(iter1)
        self.file_count=int(file_count)
        self.e_file_name = energy_file_name
        self.pop_thresh = float(pop_thresh)
        self.param = param
        self.log = []
    def kernel(self):
        dG = self.f_file_opener(self.e_file_name+'.gibbstherm')
        dH = self.f_file_opener(self.e_file_name+'.therm')
        dS = self.f_file_opener(self.e_file_name+'.entropy')
        model = Clusterer(self.filename, self.algor, self.file_count, self.metric, self.param, round(self.param), 100, 1, PCA=self.PCA, iterations=self.count) 
        model.kernel()
        self.best_rep_clusters = model.best_rep_clusters
        clust = model.best_clusters
        self.cluster_list = []
        for cluster in clust:
            c_l = []
            for structure in cluster:
                c_l.append(structure[0][:-5])
            self.cluster_list.append(c_l)
        average = model.average_structures
        E,l = self.energies()
        self.log += ['Representative Structure | Population | Highest Population Structure | All Structures | All Populations']
        P, P_l = self.populations(l, E, dG, dH,dS)
        print(P)
        for cluster, repre in zip(self.cluster_list, self.best_rep_clusters):
            populations = []
            max_P = 0
            max_struct = ''
            for structure in cluster:
                Pop = P[structure[5:]]
                if Pop > max_P:
                    max_P = Pop
                    max_struct = structure
                populations.append(P[structure[5:]])
         
            self.log.append([repre, P[repre[5:-5]], max_struct, max_P, cluster, populations])
        with open('energy_clust.log', mode='w', newline='') as file:
            writer = csv.writer(file, quoting=csv.QUOTE_NONE, escapechar='|')
            for i in self.log:
                writer.writerow([i])
        struct_ord, distances = self.distance_matrix(self.best_rep_clusters, P, P_l)
        self.calculate_dist(struct_ord, distances)

    def populations(self,name_list,E, dG, dH, dS):
        DeltaG_rel = {}
        print(dG)
        DeltaG_list = []
        for structure in name_list:
            DeltaG_list.append(E[structure] + dG[structure])
        for structure, G in zip(name_list, DeltaG_list):
            DeltaG_rel[structure] = (G - min(DeltaG_list))*4.184
        boltzmann={}
        boltzmann_sum = 0
        for structure in name_list:
            boltzman_num = math.e**(-DeltaG_rel[structure]/(298*0.008314))
            boltzmann[structure]=boltzman_num
            boltzmann_sum += boltzman_num
        population = {}
        pop_list = []
        for structure in name_list:
            population[structure]=(100*boltzmann[structure]/boltzmann_sum)
            pop_list.append(100*boltzmann[structure]/boltzmann_sum)
        return population, pop_list
    def f_file_opener(self,file_name):
        total_list = []
        filetype = ''
        index = 0
        for i in file_name:
            if i != '.':
                pass
            if i == '.':
                filetype = file_name[index+1:]
            index+=1
        with open(file_name, 'r', newline='') as ffiles:
            reader = csv.reader(ffiles)
            total_dict = {}
            if filetype == 'gibbstherm' or filetype=='therm':
                index = 0
                for row in reader:
                    for i, char in enumerate(row[0]):
                        if char == '=':
                            index = i
                    if filetype == 'gibbstherm':
                        total_dict[row[0][5:index-46]]=float(row[0][index+1:])*627.5095
                    if filetype == 'therm':
                        total_dict[row[0][5:index-37]]=float(row[0][index+1:])*627.5095

            if filetype == 'entropy':
                for row in reader:
                    row_list = row[0].split()
                    total_dict[row_list[0][5:]]= float(row_list[3])*627.5095
        return total_dict
    def distance_matrix(self, rep, P, P_l):
        rep_Es = []
        sorted_E = sorted(self.min_e_list)
        fin_rep = []
        self.pop_list = []
        for cluster in self.cluster_list:
            cluster_pop = 0
            for structure in cluster:
                cluster_pop += P[structure[5:]]
            self.pop_list.append(cluster_pop)
        for cluster, pop, rep in zip(self.cluster_list, self.pop_list, self.best_rep_clusters):
            if pop > self.pop_thresh:
                fin_rep.append(rep)
        if len(fin_rep) <= 1:
            print('Population Threshold Too High')
            print('Try Again with Lower Value')
            exit()
        aligned = align_structure_list(self.filename, len(fin_rep), write=False,avg=False, file_names=fin_rep, dm=True)
        DM = aligned.kernel()
        structure_order = [fin_rep[0][:-5]]
        distances = []
        for structure in DM[1:]:
            structure_sort = sorted(structure)
            flag = True
            i = 1
            while i <= len(structure)-1 and flag == True:
                val = structure_sort[i]
                if val > 0 and fin_rep[structure.index(val)][:-5] in structure_order:
                    i += 1
                else:
                    flag = False
            indx = structure.index(val)
            file = fin_rep[indx]
            structure_order.append(file[:-5])
            distances.append(val)

        return structure_order, distances
    def energies(self):
        with open(self.e_file_name+'d.results', 'r') as file:
            csv_reader = csv.reader(file)
            all_e = []
            list_of_names = []
            self.e_dict = {}
            self.name_dict = {}
            for row in csv_reader:
                line = row[0]
                test = line.split(':')
                self.e_dict[test[0]] = float(test[1])*627.5095
                all_e.append(float(test[1])*627.5095)
                list_of_names.append(test[0])
                self.name_dict[float(test[1])*627.5095]=test[0]
            self.min_e = min(all_e)
        self.min_e_list = []
        for cluster in self.cluster_list:
            cluster_e = []
            for file in cluster:
                cluster_e.append(self.e_dict[file[5:]])
            self.min_e_list.append(min(cluster_e))
        return self.e_dict, list_of_names



    def calculate_dist(self, structord, distance):
        energy = []
        cluster_ids = []
        for rep in structord:
            for i, cluster in enumerate(self.cluster_list):
                if rep in cluster:
                    e_c = []
                    for structure in cluster:
                        e_c.append(self.e_dict[structure[5:]]-self.min_e)
                    energy.append(e_c)
                    cluster_ids.append(i)
        new_d = [0]
        sum_d = 0
        for d in distance:
            d_n = d + sum_d
            new_d.append(round(d_n, 1))
            sum_d += d
        cmap = cm.get_cmap("tab20", len(cluster_ids))    # auto color palette
        cluster_to_color = {c: cmap(i) for i, c in enumerate(cluster_ids)}
        fig, ax = plt.subplots(figsize=(8,8))
        seen =[]
        # vp = ax.violinplot(energy,positions=new_d,widths=2.5,showmeans=True,showextrema=True)
        # for body, c in zip(vp['bodies'], cluster_ids):
        #     body.set_facecolor(cluster_to_color[c])
        #     body.set_alpha(0.7)
        # legend_elements = [Patch(facecolor=cluster_to_color[c], edgecolor='black', label=f'Cluster {c}') for c in cluster_ids]
        # ax.legend(handles=legend_elements, title='Clusters', bbox_to_anchor=(1.05, 1), loc='upper left') 
        # plt.show()
        for e, p, s in zip(energy, new_d, cluster_ids):
            n=len(e)
            pop = round(self.pop_list[s],1)
            if len(e)<=2:
                num = 0.3
                if len(e) == 2:
                    e = [sum(e)/len(e)]
                ax.scatter(p, e[0], color=cluster_to_color[s], s=100, zorder=3)
                bp = ax.boxplot([e], positions=[p], patch_artist=True, widths=2.5)
                if s not in seen:
                    ax.plot([], [], color=cluster_to_color[s], marker='o', linestyle='', label=f"Cluster {s}")
                    seen.append(s)  
            else:
                num=0.2
                bp = ax.boxplot([e], positions=[p], patch_artist=True, widths=2.5)
                bp['boxes'][0].set_facecolor(cluster_to_color[s])
                if s not in seen:
                    ax.plot([], [], color=cluster_to_color[s], label=f"Cluster {s}")
                    seen.append(s)
            ax.text(p,max(e) + 0.2,f"n={n}",ha='center',fontsize=7)
            ax.text(p,min(e) - num,f"p={pop}%",ha='center',fontsize=7)
        ax.legend(loc='upper left', bbox_to_anchor=(1,1))
        #ax.set_xticks(new_d)
        #ax.set_xlim(min(new_d) - 0.5, max(new_d) + 0.5)
        ax.set_xlabel('Rxn Coordinate A')
        ax.set_ylabel('Relative Energy Kcal/Mol')

        plt.xticks(rotation=90, ha='center')
        plt.tight_layout()
        plt.show()
        plt.savefig('boxplot.png')

if __name__ == '__main__':
    filename = sys.argv[1]
    count = sys.argv[2]
    algor = sys.argv[3]
    metric = sys.argv[4]
    PCA = sys.argv[5]
    iter1 = int(sys.argv[6])
    energy_file_name = sys.argv[7]
    keep_num = sys.argv[8]
    param = float(sys.argv[9])
    opt = energy_cluster(filename, count, algor, metric, PCA, iter1, energy_file_name, keep_num, param)
    opt.kernel()
        