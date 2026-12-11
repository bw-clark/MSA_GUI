from rotater import Rotate
import matplotlib 
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
class thresh_cluster():
    def __init__(self, thresh, files):
        self.thresh = thresh
        self.files = files
    def kernel(self):
        print('here')
        good_files =[]
        remaining_files=self.files
        print(len(remaining_files))
        to_remove=[]
        saved_rmsd = []
        i = 0
        while i < len(remaining_files):
            file1 = remaining_files[i]
            goodfiles = self.files[i+1:]
            for j, file2 in enumerate(goodfiles):
                na, file2_new = Rotate(file1[1], file2[1]).kernel()
                rmsd = self.RMSD(file1[1], file2_new)
                print(file1[0], file2[0], rmsd)
                if rmsd > self.thresh:
                    continue
                else: 
                    to_remove.append(file2)
                    saved_rmsd.append(rmsd)
            i += 1
        for file in to_remove:
            if file in remaining_files:
                remaining_files.remove(file)
        return remaining_files
    def RMSD(self, i, q):
        '''Calcualte RMSD b/w two groups of angles/distances'''
        diff = 0
        for p1, p2 in zip(i,q):
            diff += (p1[0]-p2[0])**2+(p1[1]-p2[1])**2 +(p1[2]-p2[2])**2
        diff = diff/len(i)
        sum_ = diff**(1/2)
        return sum_