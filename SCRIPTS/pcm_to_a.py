import csv
import os 
import sys

input = sys.argv[1]
file_name = input
charge = sys.argv[2]
spin = sys.argv[3]
with open(file_name, 'r') as file:
    csv_reader = csv.reader(file)
    conformers = [[]]
    conf_num = 0
    for row in csv_reader:
        if 'mmenergy' in row[0]:
            conf_num += 1
            conformers.append([])
        if 'AT ' in row[0]:
            conformers[conf_num].append(row[0])
    conformers = conformers[:-1]

ex = conformers[0]
edited_conf = []
atom_dict = {1:'C', 2:'C', 3:'C', 5:'H', 6:'O', 7:'O', 8: 'N', 9: 'N', 10:'N', 15:'S', 20:'None', 21:'H', 23:'H', 24:'H', 27:'H',  28:'H', 37:'N', 39:'N', 40:'N', 41:'N', 42:'O', 46:'O', 51:'O', 52:'H', 63:'C', 64:'C', 66:'O', 79:'O', 303:'Cs'}
for conformer in conformers:
    new_conf_list = []
    for atom in conformer:
        list = atom.split()
        atom_type = list[2]
        x = list[3]
        y = list[4]
        z = list[5]
        atom_name = atom_dict[int(atom_type)]
        if atom_name != 'None':
            new_conf_list.append([atom_name, x, y, z])
    edited_conf.append(new_conf_list)
count = 0
for conf in edited_conf:
    file_name = input[:-4]+'_'+str(count)+'a.com'
    with open(file_name, 'w') as file:
        writer = csv.writer(file)
        row1 = ['%chk='+file_name[:-4]+'.chk']
        row2 = ['#rhf 3-21g opt']
        row3 = []
        row4 = ['conformation ' + str(count) + ' from ' + file_name[:-4]]
        row5 = []
        row6 = [str(charge) + ' ' + str(spin)]
        writer.writerow(row1)
        writer.writerow(row2)
        writer.writerow(row3)
        writer.writerow(row4)
        writer.writerow(row5)
        writer.writerow(row6)
        for atom in conf:
            atom_row = '  '.join(atom)
            writer.writerow([atom_row])
        writer.writerow([])
    count += 1



