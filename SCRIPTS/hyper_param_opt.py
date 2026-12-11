from optimized_cluster import Clusterer
import matplotlib 
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import sys
import statistics
class HPO():
    def __init__(self, r1, r2, step_count, file_name, file_count, algorithm, metric, PCA, count, do_der=False):
        self.r1 = float(min([r1,r2]))
        self.r2 = float(max([r1,r2]))
        self.algor = algorithm
        self.filename = file_name
        self.do_der=do_der
        self.metric=metric
        self.PCA = PCA
        self.count = int(count)
        self.file_count=int(file_count)
        self.step_count = int(step_count)
        self.step = abs(self.r1-self.r2)/int(step_count)
    def kernel(self):
        print('Starting Hyper Parameter Optimization', flush=True)
        if self.do_der:
            dS_list = []
            dI_list = []
        cc_l = []
        scores = []
        eps = []
        st_devs_s=[]
        inertias=[]
        sd_in=[]
        rmsd_l=[]
        print(self.r1, self.r2)
        while self.r1 <= self.r2:
            print('Running Hyper Parameter Optimization with HP: ' + str(self.r1), flush=True)
            print(self.filename, self.algor, self.file_count, self.metric, self.r1, round(self.r1), 100, 1, self.PCA, self.count)
            model = Clusterer(self.filename, self.algor, self.file_count, self.metric, self.r1, round(self.r1), 100, 1, PCA=self.PCA, iterations=self.count) 
            model.kernel()   
            eps.append(self.r1)
            silh_dev = statistics.stdev(model.avg_silh_list)
            scores.append(model.best_silh)
            st_devs_s.append(silh_dev)
            if self.algor == 'D':
                cc_l.append(model.cluster_count)
            in_dev = statistics.stdev(model.avg_inertia_list)
            inertias.append(model.best_inertia)
            sd_in.append(in_dev)

            r_best = model.total_RMSD
            rmsd_l.append(r_best)

            if self.do_der:
                d_eps_model = Clusterer(self.filename, self.algor, self.file_count, self.metric, self.r1+self.step/10, 100, 100, 0, PCA=self.PCA, iterations=self.count)
                d_eps_model.kernel()
                dSilh = (-model.best_silh + d_eps_model.best_silh)/(self.step/10)
                dInertia = (-model.best_inertia + d_eps_model.best_inertia)/(self.step/10)
                dS_list.append(dSilh)
                dI_list.append(dInertia)
            self.r1=self.r1+self.step
        if self.do_der:
            self.plot_der(scores, eps, st_devs_s, inertias, sd_in, dS_list, dI_list)
        else:
            self.plot(scores, eps, st_devs_s, inertias, sd_in, rmsd_l, cc_l)
    
    def plot_der(self, scores, eps, st_devs_s, inertias, sd_in, dS_list, dI_list):
        fig, (ax1, ax2, ax3,ax4) = plt.subplots(4,1, sharex=True, sharey=False, constrained_layout=True)
        ax1.errorbar(eps, scores, yerr=st_devs_s, fmt='o')
        ax2.scatter(eps, dS_list)
        ax3.errorbar(eps, inertias, yerr=sd_in, fmt='o')
        ax4.scatter(eps, dI_list)
        ax1.set_ylabel('Max Silh Score', fontsize=10)
        ax2.set_ylabel('dSilh/dEps', fontsize=10)
        ax3.set_ylabel('Min Inertia Score', fontsize=10)
        ax4.set_ylabel('dInertia/dEps', fontsize=10)
        ax4.set_xlabel('Search Radius (Epsilon)', fontsize=12)
        plt.show()
    def plot(self, scores, eps, st_dev_s, inertias, sd_in, rmsd_l, cc):
        if self.algor == 'K':
            fig, (ax1, ax2,ax3) = plt.subplots(3,1, sharex=True, sharey=False, constrained_layout=True)
            ax1.errorbar(eps, scores, yerr=st_dev_s, fmt='o')
            ax2.errorbar(eps, inertias, yerr=sd_in, fmt='o')
            ax3.scatter(eps, rmsd_l)
            ax1.set_ylabel('Max Silh Score')
            ax2.set_ylabel('Min Inertia Score')
            ax3.set_ylabel('Avg Cluster RMSD')
            ax3.set_xlabel('Number of Clusters (K)')
        elif self.algor == 'D':
            fig, (ax1, ax2,ax3,ax4) = plt.subplots(4,1, sharex=True, sharey=False, constrained_layout=True)
            ax1.errorbar(eps, scores, yerr=st_dev_s, fmt='o')
            ax2.errorbar(eps, inertias, yerr=sd_in, fmt='o')
            ax3.scatter(eps, rmsd_l)
            ax4.scatter(eps, cc)
            ax1.set_ylabel('Max Silh Score')
            ax2.set_ylabel('Min Inertia Score')
            ax3.set_ylabel('Avg Cluster RMSD')
            ax4.set_ylabel('Cluster Count')
            ax4.set_xlabel('Search Radius (Epsilon)')
        plt.figure(figsize=(8,10))
        plt.show()

r1 = sys.argv[1]
r2 = sys.argv[2]
step_count = sys.argv[3]
algor = sys.argv[4]
file_name = sys.argv[5]
number_of_files = sys.argv[6]
metric = sys.argv[7]
PCA = sys.argv[8]
count = int(sys.argv[9])
opt = HPO(float(r1), float(r2), step_count, file_name, number_of_files, algor, metric, PCA, count)
opt.kernel()