import sys
import csv
import random
import numpy as np
filename = sys.argv[1]
cluster_name = sys.argv[2]
mode = sys.argv[3]
count = int(sys.argv[4])
with open(filename+'a.results', 'r') as file:
    reader = csv.reader(file)
    dict_l = {}
    for line in reader:
        dict_l[line[0][0:5]]=round(float(line[0][12:]),6)
if mode != 'R':
    with open(cluster_name, 'r') as file2:
        energies = []
        structures = []
        reader = csv.reader(file2)
        for line in reader:
            if line[0][0:5] in dict_l.keys():
                if dict_l[line[0][0:5]] not in energies:
                    energies.append(dict_l[line[0][0:5]])
                    structures.append(line[0][0:11])
        print('Number of Unique Found ', len(energies))
        print('Unique Structures')
        for i in structures:
            print(i)
    if mode == 'D':
        a_struct_list = []
        with open(filename+'a.sort', 'r') as file2:
            reader = csv.reader(file2)
            for line in reader:
                energy = round(float(line[0][12:]),6)
                for file in structures:
                    if energy == dict_l[file[0:5]]:
                            a_struct_list.append(line[0][0:5])
        with open(filename+'d.uniq', 'r') as file3:
            reader=csv.reader(file3)
            dfiles = []
            for line in reader:
                if line[0][0:5] in a_struct_list:
                    dfiles.append(line[0][0:5])
            print(dfiles)
            print(len(dfiles), 'files found')

if mode == 'R':
    total_energies = []
    for i in range(10000):
        choices = random.sample(list(dict_l.keys()), count)
        energies = []
        for file in choices:
            if file in dict_l.keys():
                if dict_l[file] not in energies:
                    energies.append(dict_l[file])
        total_energies.append(len(energies))
    avg_unique = sum(total_energies)/len(total_energies)
    np_arr = np.array(total_energies)
    std_dev = np.std(np_arr)
    print('Average Unique After 10000 Samples', avg_unique)
    print('Standard Deviation', std_dev)
