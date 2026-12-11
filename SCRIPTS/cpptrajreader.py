import csv as csv

with open('kmeans_info.dat', 'r') as file:
    csv_reader = csv.reader(file)
    for row in csv_reader:
        print(row[0][0])
        if row[0][0] == '#':
           file_list = row[0].split(' ')
           print(file_list)
    cluster_list = []
    for i in file_list[2:]:
        num = len(i)
        while num < 5:
            i = '0'+i
            num += 1
        i += 'a.com'
        cluster_list += [i]
    print(cluster_list)

with open('cluster_list', 'w', newline='') as file:
    csv_writer = csv.writer(file)
    for i in cluster_list:
        file.write(str(i) + '\n')