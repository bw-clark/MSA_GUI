import csv
import sys
import subprocess 

filename = sys.argv[1] #

files = [filename+'a.results', filename+'b.results', filename+'c.results', filename+'.gibbstherm', filename+'.entropy', filename+'.therm',filename+'d.results']

subprocess.run(['mkdir', 'transfer'])
subprocess.run(['cp','*d.log','transfer'])

def file_opener(file_name):
    total_list=[]
    with open(file_name, 'r', newline='') as afiles:
        reader = csv.reader(afiles)
        for row in reader:
            index = 0
            for i, char in enumerate(row[0]):
                if char == ':':
                     index = i
            total_list.append([row[0][0:index-5],row[0][index+1:]])
    return total_list, len(total_list)
def file_adder(total_list, new_files):
    for k in new_files:
        for i in total_list:
            if k[0] == i[0]:
                i.append(k[1])
    return total_list

def f_file_opener(file_name):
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
        if filetype == 'gibbstherm' or filetype=='therm':
            index = 0
            for row in reader:
                for i, char in enumerate(row[0]):
                    if char == '=':
                        index = i
                if filetype == 'gibbstherm':
                    total_list.append([row[0][0:index-46],row[0][index+1:]])
                if filetype == 'therm':
                    total_list.append([row[0][0:index-37],row[0][index+1:]])

        if filetype == 'entropy':
            for row in reader:
                row_list = row[0].split()
                total_list.append([row_list[0][:-6], row_list[3]])
    return total_list, len(total_list)

def sorter(files):
    sort_list = []
    a_list = []
    for file in files:
        if len(file) > 4:
            sort_list.append(file)
        else:
            a_list.append(file)
    sort_list.sort(key=lambda item: item[-1], reverse=True)
    for file in a_list:
        sort_list.append(file)
    return sort_list
def writer(files, filename):
    with open(filename+'.csv', 'w', newline='') as workup:
        writer = csv.writer(workup)
        writer.writerow(['Confomer #', 'a', 'b','c','h','g','s','d'])
        for row in files:
            writer.writerow(row)


afiles, len_a = file_opener(files[0])
bfiles, len_b = file_opener(files[1])
afiles = file_adder(afiles, bfiles)
cfiles, len_c = file_opener(files[2])
afiles = file_adder(afiles, cfiles)


gibbs, len_g = f_file_opener(files[3])
entropy, len_s = f_file_opener(files[4])
print(entropy)
therm, len_s  = f_file_opener(files[5])
dfiles, len_d = file_opener(files[6])


if len_d != len_c:
    print('ERROR: CFILE count does not equal DFILE Count')
    #exit()
if len_c != len_s:
    print('ERROR: CFILE count does not equal FFILE Count')
    #exit()
afiles = file_adder(afiles, therm)
afiles = file_adder(afiles, gibbs)
afiles = file_adder(afiles, entropy)
afiles = file_adder(afiles, dfiles)

sorted_afiles = sorter(afiles)
writer(sorted_afiles, filename)
subprocess.run(['mv', filename+'.csv', 'transfer'])
