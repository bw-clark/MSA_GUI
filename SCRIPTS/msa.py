import threading
import sys
import time
import subprocess
from queue import Queue
import os
import csv
global log
log = []
output_directory_name = sys.argv[3]
filename = sys.argv[2]
loop_count = sys.argv[1]
batch_size = sys.argv[4]
heat1 = "$AMBERHOME/bin/sander -O -i "
heatinp = " -o "
heat2 =  "_Heat.out -p cap7 -c 0C_Min.ncrst -r " 
heat3 = "_Heat.ncrst -inf 02_Heat.mdinfo"
hold1 = "$AMBERHOME/bin/sander -O -i "
holdinp = " -o " 
hold2 = "_Hold.out -p cap7 -c "
hold3 = "_Heat.ncrst -r "
hold4 = "_Hold.ncrst -inf 03_Hold.mdinfo" 
cool1 = "$AMBERHOME/bin/sander -O -i "
coolinp = " -o "
cool2 = "_Cool.out -p cap7 -c "
cool3 = "_Hold.ncrst -r "
cool4 = "_Cool.nc -inf "
cool5 = "_Cool.mdinfo"
heatinput = '~/amber24/GUI/INPUTS/Defaults/' + filename + '_Heat.in'
holdinput = "~/amber24/GUI/INPUTS/Defaults/" + filename + "_Hold.in"
coolinput = "~/amber24/GUI/INPUTS/Defaults/" + filename + "_Cool.in"

subprocess.run(['mkdir', output_directory_name])
subprocess.run(['cp', '01_Min.ncrst', '0C_Min.ncrst'])
subprocess.run(['cp', 'pap7', 'cap7'])
subprocess.run(['mv', 'cap7', output_directory_name])

subprocess.run(['mv', '0C_Min.ncrst', output_directory_name])
curr_dir = os.getcwd()
os.chdir(curr_dir + '/'+output_directory_name)
subprocess.run(['mkdir', 'comfiles'])

def main_thread(iterations, batch_size, log):
    print('Starting MSA!', flush=True)
    log += ['Starting MSA!']
    global super_thread 
    super_thread = threading.Thread(target=build_job_queue, args=(iterations, batch_size, log, ))
    super_thread.start()
    checker(int(iterations), log)

def checker(iterations, log):
    count = 0
    while super_thread.is_alive():
        time.sleep(0.1)
        count += 1
    cleanup(iterations, log)

def build_job_queue(iterations, batch_size, log):
    q = Queue()
    for i in range(int(iterations)):
        q.put(i)
    manage_jobs(q, int(iterations), batch_size, log)

def manage_jobs(q, iterations, batch_size, log):
    count = batch_size
    active_threads = []
    while not q.empty() or any(thread.is_alive() for thread in active_threads):
        active_threads = [thread for thread in active_threads if thread.is_alive()]
        counter = 0
        while len(active_threads) < batch_size and not q.empty():
            counter += 1
            threads = run_job(q, active_threads, log)
            active_threads.append(threads)
    for thread in active_threads:
        thread.join()
def run_job(q, active_threads, log):
    curr = str(q.get())
    thread = threading.Thread(target=MSA_run, args=(curr, log, ))
    thread.start()
    return thread

def MSA_run(curr, log):
    print('Starting MSA Job: ' + curr, flush=True)
    str_cur = ''
    while len(str_cur + curr) < 5: 
        str_cur += '0'
    curr = str_cur + curr
    heat = heat1 + heatinput + heatinp + curr + heat2 + curr + heat3
    hold = hold1 + holdinput + holdinp + curr + hold2 + curr + hold3 + curr + hold4
    cool = cool1 + coolinput + coolinp + curr + cool2 + curr + cool3 + curr + cool4 + curr + cool5
    subprocess.run([heat], shell=True)
    subprocess.run([hold], shell=True)
    subprocess.run([cool], shell=True)
    print('Job ' + curr + ' complete!', flush=True)
    log += ['Job ' + curr + ' complete!']
def cleanup(iterations, log):
    count = 0
    file_list = []
    subprocess.run(['ls *_Cool.nc > listfile'], shell=True)
    with open('listfile', 'r', newline='') as listfile:
        reader = csv.reader(listfile)
        for row in reader:
            file_list += row
    for i in file_list:
        fileconversion = i + ' > ' + i[0:5] + '_Cool.pdb'
        subprocess.run(["$AMBERHOME/bin/ambpdb -p cap7 -c " + fileconversion], shell=True) 
        subprocess.run(['antechamber -i ' + i[0:5]+ '_Cool.pdb' + ' -fi pdb -o ' + i[0:5]+'_Cool.com -fo gcrt'], shell=True)
        subprocess.run(['mv ' + i[0:5] + '_Cool.com comfiles'], shell=True)
    if len(file_list) != iterations:
        log += [str(iterations - len(file_list)) + ' Jobs Failed! Consider Running at Lower Temperatures!']
    log += [str(len(file_list)) + 'total files']
    curr_dir = os.getcwd()
    os.chdir(curr_dir + '/comfiles')
    subprocess.run(['bash ~/amber24/GUI/SCRIPTS/file_convert_2 Cool a'], shell=True) # switching to HF 321g theory
    subprocess.run(['ls *a.com > afiles'], shell=True)
    subprocess.run(['split -50 afiles afiles'], shell=True)
    with open('msa.log', 'w', newline='') as logfile:
        writer = csv.writer(logfile)
        for i in log:
            writer.writerow([i])

main_thread(loop_count, int(batch_size), log)
