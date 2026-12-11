import csv
from math import sqrt
def prepare_matrix(filename):
    with open(filename, mode='r') as file:
        csvfile=csv.reader(file)
        fake_list = list(csvfile)
        true_list = []
        for line in fake_list: 
            text = line[0]
            output =[text.split()]
            true_list += output
        return true_list
def find_centroid(filename):
    list2 = prepare_matrix(filename)
    coordinates = []
    length = 0
    for i in list2:
        if len(i) > 5:
            coordinates += [i[5:8]]
            length += 1
    centroidx = 0
    centroidy = 0
    centroidz = 0
    for i in coordinates:
        centroidx +=float(i[0])
        centroidy +=float(i[1])
        centroidz +=float(i[2])
    centroid_coordinates = [centroidx/length, centroidy/length, centroidz/length]
    print(centroid_coordinates)
    return [centroid_coordinates, list2]
def calculate_new_coordinates(filename):
   k = find_centroid(filename)
   centroid = k[0]
   list2 = k[1]
   for i in list2:
       if len(i) > 5:
         i[5] = float(i[5])
         i[6] = float(i[6])
         i[7] = float(i[7])
         i[5] -= centroid[0]
         i[6] -= centroid[1]
         i[7] -= centroid[2]
         i[5] = str(round(i[5], 3))
         i[6] =str(round(i[6], 3))
         i[7] = str(round(i[7], 3))
         if float(i[5]) > 0:
             i[5] = ' ' + i[5]
         if  len(i[5]) <  6:
             while len(i[5]) < 6:
                 i[5] += '0'
         if float(i[6]) > 0:
             i[6] = ' ' + i[6]
         if  len(i[6]) <  6:
             while len(i[6]) < 6:
                 i[6] += '0'


         if float(i[7]) >  0:
             i[7] = ' ' + i[7]

         if  len(i[7]) <  6:
             while len(i[7]) < 6:
                 i[7] += '0'

   return list2

def format1(filename, basefile):
   rows = calculate_new_coordinates(filename)
   csvpath = basefile + '.pdb'
   
   with open('00000_Cool.pdb') as f_in, open(csvpath, mode='w', newline='') as file:
       csvfile = csv.reader(f_in)
       fake_list = list(csvfile)
       count = 0
       builder = []
       for i in fake_list[0:-2]:
          new_string = i[0][:32] + rows[count][5] +  '   '  + rows[count][6] + '   ' + rows[count][7] + i[0][54:]
          builder += [new_string]
          # i[0][33:39] = rows[count][5]
           #i[0][42:48] = rows[count][6]
           #i[0][51:57] = rows[count][7]
          count+=1
       builder += fake_list[count]
       builder += fake_list[count+1]
       writer = csv.writer(file, delimiter = ',', quotechar= '"', quoting=csv.QUOTE_MINIMAL)
       for i in builder:
           print(i)
           writer.writerow([i])
              
#prepare_matrix('00000_Cool.pdb')
def centerer(numberoffiles, basefilename):
    for i in range(int(numberoffiles)):
       k = str(i)
       while len(k) < 5:
           k = '0' + k
       format1(k+'_Cool.pdb',k+ basefilename)

number = input('number of files to center: ')
basename = input('base output file name: ')

centerer(number, basename)
