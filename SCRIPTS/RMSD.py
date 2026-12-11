import csv 
from math import sqrt
k = input('how many files: ')
d = input('basefilename: ')
allfiles = [] 
for i in range(int(k)):
    with open(d+str(i)+'.csv') as i:
        csvfile = csv.reader(i)
        allfiles+= [[line[1:] for line in csvfile]]

def RMS(allfiles):
    sum_squared=0
    count = 1
    rms = []
    while count < len(allfiles):
         counter = 0
         for i,j in zip(allfiles[0][1:], allfiles[count][1:]):
             counter+=1
             for k, f in zip(i, j):
                 print(k,f)
                 difference = float(k) - float(f)
                 squared = difference**2
                 sum_squared += squared
         print(counter)
         rms+= [sqrt(sum_squared/counter), 'basefile', 'compared with file:', 1]
         count+=1
         print(count)
    print('rms:', rms)

RMS(allfiles)
