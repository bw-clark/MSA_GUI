import tkinter as tk
from tkinter import messagebox
from tkinter import ttk
from tkinter import filedialog
from tkinter import Menu, Toplevel
import threading
import sys
import os
import subprocess
from queue import Queue
import time
import csv
from filter_row import FilterRow

root = tk.Tk()
root.title('MSA')
original_dir = '/home/ionlab/amber24/GUI'
script_dir = original_dir+'/SCRIPTS/'
img_dir = original_dir+'/IMAGES/'
inp_dir = 'INPUTS/'
root.geometry('600x400')
root.configure(bg='#F5A3AE')
root.grid_rowconfigure(0, weight=1)
root.grid_rowconfigure(0,weight=1)
menu_bar = tk.Menu(root)
file_menu = tk.Menu(menu_bar, tearoff=0)
file_menu.add_command(label='Amino Acid Chart', command=lambda: display_aa_chart())
file_menu.add_command(label="Get Directory", command=lambda: cwd())
file_menu.add_command(label='Change Directory', command=lambda: browse_directory())
file_menu.add_command(label="Exit", command=lambda: on_close())
help_menu = tk.Menu(menu_bar, tearoff=0)
help_menu.add_command(label='Read the Docs', command=lambda: messages())
tools_menu = tk.Menu(menu_bar, tearoff=0)
tools_menu.add_command(label='Plot Dihedrals', command=lambda: open_plot_window())
tools_menu.add_command(label='Filter', command=lambda: open_filter_window())
tools_menu.add_command(label='Energy', command=lambda: open_energy_window())
tools_menu.add_command(label='HPO', command=lambda: open_HPO_window())

#plot_menu.add_command(label='distances')
#plot_menu.add_command(label='energies')
workup_menu = tk.Menu(menu_bar, tearoff=0)
workup_menu.add_command(label='WorkUp Data!', command=lambda: open_workup_window())
menu_bar.add_cascade(label='File', menu=file_menu)
menu_bar.add_cascade(label='Tools', menu=tools_menu)
menu_bar.add_cascade(label='Workup',menu=workup_menu)
menu_bar.add_cascade(label='Help', menu=help_menu)
root.config(menu=menu_bar)
notebook = ttk.Notebook(root)
notebook.pack(expand=True, fill="both")
root.config(menu=menu_bar)
style = ttk.Style(root)
style.theme_use('clam')

background_color = '#355E3B'
foreground_color = '#DAA520'

# -- drop down menu functions -- #

def open_plot_window():
    new_window = tk.Toplevel(root)
    new_window.title('Dihedral Angles')
    angle1 = tk.Label(new_window, text='Angle 1 Name:', background=background_color, fg=foreground_color)
    angle1.grid(row=1, column=1)
    angle1_entry = tk.Entry(new_window)
    angle1_entry.grid(row=2, column=1)
    angle2 = tk.Label(new_window, text='Angle 2 Name:', background=background_color, fg=foreground_color)
    angle2.grid(row=3, column=1)
    angle2_entry = tk.Entry(new_window)
    angle2_entry.grid(row=4, column=1)
    numc = tk.Label(new_window, text='File Name', background=background_color, fg=foreground_color)
    numc.grid(row=5, column=1)
    numc_entry = tk.Entry(new_window)
    numc_entry.grid(row=6, column=1)

    graph_butt = ttk.Button(new_window, text = 'Visualize Dihedrals', command=lambda:start_thread())
    graph_butt.grid(row=7,column=1)
    def start_thread():
        thread = threading.Thread(target=visualize_angles)
        thread.start()
        
    def visualize_angles():
        angle1 = angle1_entry.get()
        angle2 = angle2_entry.get()
        file_name = numc_entry.get()
        subprocess.Popen(['python', script_dir + 'plot_dihedrals.py', file_name, angle1, angle2], stdout=subprocess.PIPE, stderr=subprocess.PIPE)

def open_filter_window():
    new_window = tk.Toplevel(root)
    new_window.title('Dihedral/Distance Filters')
    container = ttk.Frame(new_window)
    container.pack(fill="both", expand=True, padx=10, pady=10)
    rows = []
    def add_row():
        row = FilterRow(container)
        row.frame.pack(fill='x', pady=3)
        rows.append(row)
    def apply_filters():
        file_name = name_entry.get()
        for r_obj in rows:
            r = r_obj.get()
            metric = str(r['type'])
            specifics = str(r['atoms'])
            val1 = str(r['max'])
            val2 = str(r['min'])
            def start_thread():
                thread = threading.Thread(target=filter_)
                stat.config(text='Running Filtering Job')
                thread.start()
                check(0, thread)
            def filter_():
                p=subprocess.run([sys.executable, script_dir + 'filter.py', file_name, specifics, val1, val2, metric])
            def check(count, thread_obj):
                if thread_obj.is_alive():
                    count += 1
                    container.after(100, lambda: check(count, thread_obj))
                else:
                    stat.config(text='Filtering Complete After ~'+ str(int(count/600))+ ' minutes')
            start_thread()

    ttk.Button(container, text="+ Add filter", command=add_row).pack(anchor="w", pady=5)
    ttk.Button(container, text="Apply filters", command=apply_filters).pack(anchor="e", pady=10)
    name_entry = ttk.Entry(container, textvariable='FileName', width=6)
    stat = ttk.Label(container, text="Filter Status")
    stat.pack(side='bottom')

    ttk.Label(container, text="Filename").pack(side="right")
    name_entry.pack(side='right')
    add_row()

def open_HPO_window():
    new_window = tk.Toplevel(root)
    new_window.title('Dihedral/Distance Filters')
    container = ttk.Frame(new_window)
    container.pack(fill="both", expand=True, padx=10, pady=10)
    name_entry = ttk.Entry(container, textvariable='FileName', width=10)
    name_entry.pack(side='left', padx=5)
    name_entry.insert(0,'File Name')
    File_count = ttk.Entry(container, textvariable='Filecount', width=10)
    File_count.pack(side='left', padx=5)
    File_count.insert(0,'File Count')
    # sub functions for drop down menus
    def on_select(event):
        selected_val = alg.get()
        if selected_val == 'K-Means':
            R1.delete(0, tk.END)
            R1.insert(0, 'K1')
            R2.delete(0, tk.END)
            R2.insert(0, 'K2')
        if selected_val == 'DBSCANS':
            R1.delete(0, tk.END)
            R1.insert(0, 'Eps1')
            R2.delete(0, tk.END)
            R2.insert(0, 'Eps2')
        if selected_val == 'Algorithm':
            R1.delete(0, tk.END)
            R2.delete(0, tk.END)
    def on_metric(event):
        metric = met.get()
        if metric == "Coordinates":
            pcavar.set(0)
            pca_check.config(state=tk.DISABLED)
        else:
            pca_check.config(state=tk.NORMAL)
    alg_str = tk.StringVar(value="Algorithm")
    alg = ttk.Combobox(container,textvariable=alg_str,values=["Algorithm", "K-Means", "DBSCANS"],width=10,state="readonly")
    alg.pack(side="left", padx=5)
    alg.current(0)
    alg.bind('<<ComboboxSelected>>', on_select)
    pcavar = tk.IntVar()
    pca_check = tk.Checkbutton(container, text='PCA', variable = pcavar, onvalue=1, offvalue=0)
    pca_check.pack(side='left', padx=5)

    R1 = ttk.Entry(container, textvariable='Value 1', width=4)
    R1.pack(side='left', padx=5)
    R2 = ttk.Entry(container, textvariable='Value 2', width=4)
    R2.pack(side='left', padx=5)
    Step_Count = ttk.Entry(container, textvariable='Value 3', width=4)
    Step_Count.pack(side='left', padx=5)
    Step_Count.insert(0, 'steps')
    R1.pack(side='left', padx=5)
    Iterations = ttk.Entry(container, textvariable = 'iter', width=4)
    Iterations.pack(side='left', padx=5)
    Iterations.insert(0, 'Iter')

    met_str = tk.StringVar(value='Metric')
    met = ttk.Combobox(container,textvariable=met_str,values=["Metric", "Angle", "Distance", "Coordinates"],width=10,state="readonly")
    met.pack(side="left", padx=5)
    met.bind('<<ComboboxSelected>>', on_metric)
    met.current(0)
    def run_hpo():
        print('here!')
        file_name = name_entry.get()
        file_count = File_count.get()
        R1_=R1.get()
        R2_=R2.get()
        steps = Step_Count.get()
        Iter = Iterations.get()
        metric = met.get()
        met_dict = {'Angle':'A', 'Distance':'D', 'Coordinates':'C'}
        metric = met_dict[metric]

        algorithm = alg.get()
        alg_dict = {'K-Means':'K', 'DBSCANS':'D'}
        algorithm = alg_dict[algorithm]
        pca_val = pcavar.get()
        PCA='False'
        if pca_val == 1:
            PCA = 'True'
        def start_thread():
            thread = threading.Thread(target=hpo)
            status_label.config(text='Running HPO Job')
            thread.start()
            check(0, thread)
        def hpo():
            result=subprocess.Popen([sys.executable, script_dir + 'hyper_param_opt.py', R1_, R2_, steps, algorithm, file_name, file_count, metric, PCA, Iter], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
            print(R1_, R2_, steps, algorithm, file_name, file_count, metric, PCA, Iter)
            for line in iter(result.stdout.readline, ''):
                status_label.config(text=line.strip())  # Update label
                container.update_idletasks() 
        def check(count, thread_obj):
            if thread_obj.is_alive():
                count += 1
                container.after(100, lambda: check(count, thread_obj))
            else:
                status_label.config(text='HPO Complete After ~'+ str(int(count/600))+ ' minutes')
        start_thread()

    ttk.Button(container, text="Run HPO", command=run_hpo).pack(side='left', padx=10)
    status_label = tk.Label(container, text='HPO Status!')
    status_label.pack(side='left', padx=20)

def open_energy_window():
    new_window = tk.Toplevel(root)
    new_window.title('Energy Clustering')
    container = ttk.Frame(new_window)
    container.pack(fill="both", expand=True, padx=10, pady=10)
    name_entry = ttk.Entry(container, textvariable='PeptideName', width=10)
    name_entry.pack(side='left', padx=5)
    name_entry.insert(0,'Base Name')
    File_count = ttk.Entry(container, textvariable='File Count', width=10)
    File_count.pack(side='left', padx=5)
    File_count.insert(0,'File Count')
    dir_name = ttk.Entry(container, textvariable='Dir Name', width=10)
    dir_name.pack(side='left', padx=5)
    dir_name.insert(0,'Output Directory')
    # sub functions for drop down menus
    def on_select(event):
        selected_val = alg.get()
        if selected_val == 'K-Means':
            R1.delete(0, tk.END)
            R1.insert(0, 'K')
        if selected_val == 'DBSCANS':
            R1.delete(0, tk.END)
            R1.insert(0, 'Eps')
        if selected_val == 'Algorithm':
            R1.delete(0, tk.END)
            R2.delete(0, tk.END)
    def on_metric(event):
        metric = met.get()
        if metric == "Coordinates":
            pcavar.set(0)
            pca_check.config(state=tk.DISABLED)
        else:
            pca_check.config(state=tk.NORMAL)
    alg_str = tk.StringVar(value="Algorithm")
    alg = ttk.Combobox(container,textvariable=alg_str,values=["Algorithm", "K-Means", "DBSCANS"],width=10,state="readonly")
    alg.pack(side="left", padx=5)
    alg.current(0)
    alg.bind('<<ComboboxSelected>>', on_select)
    pcavar = tk.IntVar()
    pca_check = tk.Checkbutton(container, text='PCA', variable = pcavar, onvalue=1, offvalue=0)
    pca_check.pack(side='left', padx=5)

    R1 = ttk.Entry(container, textvariable='Param', width=4)
    R1.pack(side='left', padx=5)

    Iterations = ttk.Entry(container, textvariable = 'iter', width=4)
    Iterations.pack(side='left', padx=5)
    Iterations.insert(0, 'Iter')

    met_str = tk.StringVar(value='Metric')
    met = ttk.Combobox(container,textvariable=met_str,values=["Metric", "Angle", "Distance", "Coordinates"],width=10,state="readonly")
    met.pack(side="left", padx=5)
    met.bind('<<ComboboxSelected>>', on_metric)
    met.current(0)

    keep_thresh = ttk.Entry(container, textvariable='percent', width=6)
    keep_thresh.pack(side='left', padx=4)
    keep_thresh.insert(0, 'Thresh')
    lab = tk.Label(container, text='%', width=2)
    lab.pack(side='left', padx=1)

    def run_ec():
        dir_n = dir_name.get()
        file_name = name_entry.get()
        file_count = File_count.get()
        param=R1.get()
        Iter = Iterations.get()
        metric = met.get()
        thresh = keep_thresh.get()
        met_dict = {'Angle':'A', 'Distance':'D', 'Coordinates':'C'}
        metric = met_dict[metric]
        algorithm = alg.get()
        alg_dict = {'K-Means':'K', 'DBSCANS':'D'}
        algorithm = alg_dict[algorithm]
        pca_val = pcavar.get()
        PCA='False'
        if pca_val == 1:
            PCA = 'True'
        def start_thread():
            thread = threading.Thread(target=e_c)
            status_label.config(text='Running Energy Cluster Job')
            thread.start()
            check(0, thread)
        def e_c():
            result=subprocess.Popen(['bash', dir_n, file_name+'_energy_cluster', file_count, algorithm, metric, PCA, Iter, file_name, thresh], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
            for line in iter(result.stdout.readline, ''):
                status_label.config(text=line.strip())  # Update label
                container.update_idletasks() 
        def check(count, thread_obj):
            if thread_obj.is_alive():
                count += 1
                container.after(100, lambda: check(count, thread_obj))
            else:
                status_label.config(text='HPO Complete After ~'+ str(int(count/600))+ ' minutes')
        start_thread()
    ttk.Button(container, text="Run Energy Cluster", command=run_ec).pack(side='left', padx=10)
    status_label = tk.Label(container, text='Energy Cluster Status!')
    status_label.pack(side='left', padx=20)
def open_workup_window():
    new_window = tk.Toplevel(root)
    new_window.title('WorkUp')
    name = tk.Label(new_window, text='Conformer Name (ie. glypip)', background=background_color, fg=foreground_color)
    name.grid(row=5, column=1)
    name_entry = tk.Entry(new_window)
    name_entry.grid(row=6, column=1)

    butt = ttk.Button(new_window, text = 'Workup Data', command=lambda:run())
    butt.grid(row=7,column=1)
    def run():
        thread = threading.Thread(target=workup)
        thread.start()
        
    def workup():
        name = name_entry.get()
        p=subprocess.Popen(['python', script_dir + 'workup.py', name], stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def messages():
    new_window = tk.Toplevel(root)
    new_window.configure(bg=background_color)
    new_window.title('MSA Documentation')
    with open('/home/ionlab/amber24/GUI/README_0_3', mode='r') as docs:
        csv_reader = csv.reader(docs)
        for row_idx, row in enumerate(csv_reader):
            label = tk.Label(new_window, text=row, background=background_color, fg=foreground_color)
            label.grid(row=row_idx + 1, column=0, sticky='W', padx=5, pady=2)
    #label.config(yscrollcommand=scrollbar.set)
    #scrollbar = ttk.Scrollbar(new_window, orient='Vertical', command=label.yview)
    #scrollbar.grid(row=1, column=0, sticky='E')

def on_close():
    job_queue.put(None)
    k.join()
    root.destroy()

root.protocol('WM_DELETE_WINDOW', on_close)

def display_aa_chart(): #shamelessly used chatgpt here, too complicated and niche, everything else is human made tho
    chart_window = Toplevel(root)
    chart_window.title("Amino Acid Chart!")
    chart_window.geometry('350x700')
    chart_window.grid_rowconfigure(0, weight=1)
    chart_window.grid_columnconfigure(0, weight=1)
    canvas = tk.Canvas(chart_window)
    scrollbar = tk.Scrollbar(chart_window, orient='vertical', command=canvas.yview)
    scrollable_frame = tk.Frame(canvas)

    scrollable_frame.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox('all')))
    
    canvas.create_window((0, 0), window=scrollable_frame, anchor='nw')
    canvas.configure(yscrollcommand=scrollbar.set)

    imagefile = [img_dir + '1.GIF', img_dir + '2.GIF', img_dir + '3.GIF']
    images = []
    for i, img_file in enumerate(imagefile):
        photo = tk.PhotoImage(file=img_file)
        photolabel = tk.Label(scrollable_frame, image=photo, borderwidth=2)
        photolabel.grid(row=i, column=0, pady=0, padx=10, sticky="w")
        images.append(photo)
    canvas.grid(row=0, column=0, sticky="nsew")
    scrollbar.grid(row=0, column=1, sticky="ns")
    chart_window.images=images

    

# ---------------- HOME PAGE ------------------#
frame1 = tk.Frame(notebook, bg=background_color)
frame1.grid(row=2, column=0)
label = tk.Label(frame1, text='Welcome to the Multiple Simulated Annealing Interactive User Interface', background=background_color, fg=foreground_color, wraplength=500, font=('Arial',20))
label.grid(row=0, column=0, padx=10, pady=5)
label1 = tk.Label(frame1, text='This program was designed to automate workflow and streamline the MSA proccess for AMBERMD24', background=background_color, fg=foreground_color, wraplength=600)
label2 = tk.Label(frame1, text='Email Bennett Clark: @ bwclark01@wm.edu with any questions or concerns', background=background_color, fg=foreground_color, wraplength=600)
label1.grid(row=1, column=0, padx=10, pady=5)
label2.grid(row=2, column=0, padx=10, pady=5)



active_thread_list = []
job_queue = Queue()
# ----------------- PEPTIDE BUILDER ---------------- #
peptide_frame = tk.Frame(notebook, bg=background_color)
peptide_frame.grid(row=2, column=1)
peptide_label = tk.Label(peptide_frame, text = 'Build Your Peptide by typing the three letter peptide sequence into the box below!', background=background_color, fg=foreground_color, wraplength=500, font=('Arial',12))
peptide_label.grid(row=0, column=1)
peptide_sequence = ttk.Entry(peptide_frame)
peptide_sequence.grid(row=1, column=1)
folder_label = tk.Label(peptide_frame, text = 'Output Directory Name: ', background=background_color, fg=foreground_color, wraplength=500, font=('Arial',12))
folder_label.grid(row=2, column=1)
folder_entry = ttk.Entry(peptide_frame)
folder_entry.grid(row=3, column=1)
build_butt = ttk.Button(peptide_frame, text='Build Your Peptide!', command=lambda:builder())
build_butt.grid(row=4, column=1)
status_of_build = tk.Label(peptide_frame, text = 'Current Status of Build?', background=background_color, fg=foreground_color, wraplength=500, font=('Arial',12))
status_of_build.grid(row=5, column=1)
visualize_butt = ttk.Button(peptide_frame, text = 'Visualize Output with VMD!', command=lambda:visualize())
visualize_butt.grid(row=6, column=1)
output_frame0 = tk.Label(peptide_frame, text = '', background=background_color, fg=foreground_color, wraplength=500, font=('Arial',12))
output_frame0.grid(row=8)
n_term = tk.IntVar()
c_term = tk.IntVar()
n_term_check = tk.Checkbutton(peptide_frame, text='NH3+', variable = n_term, onvalue=1, offvalue=0, command=lambda:checkfunc())
n_term_check.grid(row=1, column=0)
c_term_check = tk.Checkbutton(peptide_frame, text='COO-', variable = c_term, onvalue=1, offvalue=0, command=lambda:checkfunc())
c_term_check.grid(row=2, column=0)



def builder():
    cooh = str(c_term.get())
    nh3 = str(n_term.get())
    peptide_sequence1 = peptide_sequence.get()
    folder_name = folder_entry.get()
    result = subprocess.run(['bash', 'SCRIPTS/file_peptide_make', peptide_sequence1, folder_name, nh3, cooh, '0'],  capture_output=True, text = True)
    result = result.stdout.split('.')
    output_frame0.config(text=f"{result[0]}")

    status_of_build.config(text=str(peptide_sequence1)+' build complete. Output directory: ' + str(folder_name) + ' in data!')  
    
def visualize():
    thread = threading.Thread(target=visualizer)
    thread.start()

def visualizer():
    directory = 'data/'+folder_entry.get()
    result = subprocess.run(['vmd', '-parm7', directory + '/pap7', '-rst7', directory + '/rst7'])
# ----------------- MAKING INPUT FILES ----------#
inputframe = tk.Frame(notebook, bg=background_color)
inputframe.grid(row=0, column=0)
description = tk.Label(inputframe, text = 'Welcome to the Input File Generator. This is where .in files are created for SANDER MSA-MD Simulations!',background=background_color, fg=foreground_color, wraplength=550, font=('Arial',20))
description.grid(row=0, column=1)
heat = tk.Label(inputframe, text='Max Simulation Temperature',background=background_color, fg=foreground_color, wraplength=400)
heat.grid(row=1, column=1)
heat_max = ttk.Entry(inputframe)
heat_max.grid(row=3, column=1)
scheme = tk.Label(inputframe, text='Custom File Name', background=background_color, fg=foreground_color, wraplength=600)
scheme.grid(row=4, column=1)
name2 = ttk.Entry(inputframe, background=background_color)
name2.grid(row=5,column=1)
heat_mode = tk.Label(inputframe, text='Heating Scheme (Linear, Quadratic, Exponential)', background=background_color, fg=foreground_color, wraplength=600)
heat_mode.grid(row=6, column=1)
heat_model = ttk.Entry(inputframe,background=background_color)
heat_model.grid(row=7,column=1)
cool_mode = tk.Label(inputframe, text='Cooling Scheme (Linear, Quadratic, Exponential)', background=background_color, fg=foreground_color, wraplength=600)
cool_mode.grid(row=8, column=1)
cool_model = ttk.Entry(inputframe, background=background_color)
cool_model.grid(row=9,column=1)
button1 = ttk.Button(inputframe, text='Generate .in Files', command=lambda:runner())
empty = tk.Label(inputframe, background=background_color)
empty.grid(row=10, column=1)
button1.grid(row=11, column=1)

plot_var=tk.IntVar()
plot_butt = tk.Checkbutton(inputframe, text='Plot T(K) vs t(ps)', variable = plot_var, onvalue=1, offvalue=0)
plot_butt.grid(row=15, column=1)

output_frame1=tk.Label(inputframe, text='Output: ', background=background_color, fg=foreground_color, wraplength=600)
output_frame1.grid(row=12, column=1)
output_frame2=tk.Label(inputframe, text='', background=background_color, fg=foreground_color, wraplength=600)
output_frame2.grid(row=13, column=1)
output_frame3=tk.Label(inputframe, text='', background=background_color, fg=foreground_color, wraplength=600)
output_frame3.grid(row=14, column=1)
extra = tk.Label(inputframe, text='Ensure CWD is home/ionlab/amber24/GUI. For Extra Info on Input File Generation Use the Help Tab',background=background_color, fg=foreground_color, wraplength=600)
extra.grid(row=16, column=1)
def runner():
    temp = heat_max.get()
    name1 = name2.get()
    heat_model1 = heat_model.get()
    cool_model1 = cool_model.get()
    i = os.getcwd()
    if plot_var.get() == 1:
        plot = 'True'
    else:
        plot = 'False'
    result = subprocess.run(['python', 'filemaker.py', temp, name1, heat_model1, cool_model1, plot], capture_output=True, text = True, cwd= inp_dir + 'Defaults')
    result = result.stdout.split('  ')
    output_frame1.config(text=f"{result[0]}")
#--------------------RUNNING MSA------------------#
msaframe = tk.Frame(notebook, bg=background_color)
msaframe.grid(row=0, column=0)
title = tk.Label(msaframe, bg=background_color, fg=foreground_color, text='Run Multiple Simulated Annealing Experiment', font=['Arial', 20], wraplength=600)
title.grid(row=0, column=1, sticky='nw')
basefilename = tk.Label(msaframe, text='Base Input File Name', bg=background_color, fg=foreground_color)
basefilename.grid(row=2, column=1, sticky='nw')
entry1 = ttk.Entry(msaframe, background=background_color)
entry1.grid(row=3, column=1, sticky='nw')
numberofinterations = tk.Label(msaframe, text='Number of Iterations', bg=background_color, fg=foreground_color)
numberofinterations.grid(row=4, column=1,sticky='nw')
entry2 = ttk.Entry(msaframe, background=background_color)
entry2.grid(row=5, column=1, sticky='nw')
batchsize = tk.Label(msaframe, text='Submission Batch Size', bg=background_color, fg=foreground_color)
batchsize.grid(row=6, column=1, sticky='nw')
sizeentry = ttk.Entry(msaframe)
sizeentry.grid(row=7, column=1, sticky='nw')
outputdirname = tk.Label(msaframe, text='Output Directory Name', bg=background_color, fg=foreground_color)
outputdirname.grid(row=8, column=1, sticky='nw')
outputdirentry = ttk.Entry(msaframe)
outputdirentry.grid(row=9, column=1, sticky='nw')
button2 = ttk.Button(msaframe, text='Run MSA', command=lambda:add_to_queue('MSA'))
button2.grid(row=10, column=1, sticky='nw')
status = tk.Label(msaframe, text='', bg=background_color, fg=foreground_color)
status.grid(row=11, column=1, sticky='nw')
browse_button = ttk.Button(msaframe, text='Select Your Current Working Directory', command=lambda:browse_directory('MSA'))
browse_button.grid(row=1, column=1, sticky='nw')

def add_to_queue(job_type):
    if job_type == 'MSA':
        number_of_runs = entry2.get()
        batch_size = sizeentry.get()
        outputdir = outputdirentry.get()
        filename = entry1.get()
        identifier = ['MSA Job: '+ outputdir, time.strftime("%H:%M:%S"), 'status=Waiting'] 
        active_thread_list.append(identifier)
        job_queue.put(['MSA', number_of_runs, batch_size, outputdir, filename, identifier])
    if job_type == 'Gaussian':
        base_list = listname_entry.get()
        batch_size = batch_entry.get()
        identifier = ['Gaussian Job', time.strftime("%H:%M:%S"), 'status=Waiting']
        active_thread_list.append(identifier)
        job_queue.put(['Gaussian', base_list, batch_size, identifier])


def super_threader():
    while True:
        job = job_queue.get()
        if job is None:
            break
        if job[0] == 'MSA':
            active_thread_list.remove(job[5])
            job_thread = threader(job[1], job[2], job[3], job[4])
            thread_name = ['MSA Job: ' + job[3], time.ctime(), 'Status=Running']
            active_thread_list.append(thread_name)
            job_thread.start()
            msa_check(0, thread_name, job_thread)
            job_thread.join()  # Wait for job (and its subprocess) to finish
        if job[0] == 'Gaussian':
           active_thread_list.remove(job[3])
           job_thread = main_threader(job[1], job[2])
           thread_name = ['Gaussian Job',time.ctime(), 'Status=Running']
           active_thread_list.append(thread_name)
           job_thread.start()
           checker(0, thread_name)
           job_thread.join()
        job_queue.task_done()

k = threading.Thread(target=super_threader)
k.start()

def threader(number_of_runs, batch_size, outputdir, filename):
    job_thread = threading.Thread(
        target=msa,
        args=(number_of_runs, batch_size, outputdir, filename)
    )
    return job_thread

def msa(number_of_runs, batch_size, outputdir, filename):
    cwd = '/home/ionlab/amber24/GUI/SCRIPTS/msa.py'
    result = subprocess.Popen(['python', script_dir + '/msa.py', number_of_runs, filename, outputdir, batch_size], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
    for line in iter(result.stdout.readline, ''):
        status.config(text=line.strip())  # Update label
        msaframe.update_idletasks()  # Refresh GUI

    status.config(text="Task Complete!")  # Final update when done
def msa_check(count, thread_name, thread_obj):
    if thread_obj.is_alive():
        count += 1
        msaframe.after(100, lambda: msa_check(count, thread_name, thread_obj))
    else:
        status.config(text='MSA Complete After ~'+ str(int(count/600))+ ' minutes')
        if thread_name in active_thread_list:
            active_thread_list.remove(thread_name)
        #os.chdir(original_dir)

def browse_directory(status='notMSA'):
    global directory
    directory = filedialog.askdirectory()
    os.chdir(directory)
    return directory

#--------------------CLUSTERING-------------------#
clusterframe = tk.Frame(notebook, bg=background_color)
status1 = tk.Label(clusterframe, text = 'Current Status: ',  bg=background_color, fg=foreground_color )
status1.grid(row=0, column=1)
filenum = tk.Label(clusterframe, text='Input File Count: ', bg=background_color, fg=foreground_color)
filenum.grid(row=1, column=1)
outputfolder = tk.Label(clusterframe, text='Cluster Output Folder Name: ', bg=background_color, fg=foreground_color)
outputfolder.grid(row=5, column=1)
num = ttk.Entry(clusterframe, background=background_color)
num.grid(row=2, column=1, sticky='nw')
name = ttk.Entry(clusterframe, background=background_color)
name.grid(row=6, column=1, sticky='nw')
list_file_lab = tk.Label(clusterframe, text='List File Name: ', bg=background_color, fg=foreground_color)
list_file_lab.grid(row=3, column=1)
list_file_name = ttk.Entry(clusterframe, background=background_color)
list_file_name.grid(row=4, column=1, sticky='nw')

subnotebook = ttk.Notebook(clusterframe)
subnotebook.grid(column=0, row=0)

angle = tk.Frame(subnotebook, bg = background_color)
subnotebook.add(angle, text='Dihedral Angle')

distance = tk.Frame(subnotebook, bg = background_color)
subnotebook.add(distance, text='IA Distance')

coords = tk.Frame(subnotebook, bg = background_color)
subnotebook.add(coords, text='Coordinate Based')

button1 = tk.Button(clusterframe, text = 'Choose your directory for Clustering', command=lambda:browse_directory('Cluster'))
button1 = button1.grid(row=5, column=0)

#--------Angle Clustering---------------#
labelx = tk.Label(angle, text='No Mode Selected', bg=background_color, fg=foreground_color)
labelx.grid(row=0, column=0)
entry_label = tk.Label(angle, text='', bg= background_color, fg=foreground_color)
entry_label.grid(row=1, column=1)
number_of_clusters_angle = ttk.Entry(angle, background=background_color)
number_of_clusters_angle.grid_remove()
entry_labelcycle = tk.Label(angle, text='', bg= background_color, fg=foreground_color)
entry_labelcycle.grid(row=3, column=1)
maxcycles_angle = ttk.Entry(angle, background=background_color)
maxcycles_angle.grid_remove()
angle_threshold = ttk.Entry(angle, background=background_color)
angle_threshold.grid_remove()
run_sim = ttk.Button(angle, text='Run Clustering Analysis', command=lambda:threader_cluster('A'))
run_sim.grid(row=5, column=1)

#------Distance Clustering---------------#
labeldist = tk.Label(distance, text='No Mode Selected', bg= background_color, fg=foreground_color)
labeldist.grid(row=0, column=0)
entry_labeldist = tk.Label(distance, text='', bg= background_color, fg=foreground_color)
entry_labeldist.grid(row=1, column=1)
number_of_clusters_dist = ttk.Entry(distance, background=background_color)
number_of_clusters_dist.grid_remove()
entry_labelcycledist = tk.Label(distance, text='', bg= background_color, fg=foreground_color)
entry_labelcycledist.grid(row=3, column=1)
maxcycles_dist = ttk.Entry(distance, background=background_color)
maxcycles_dist.grid_remove()
dist_threshold = ttk.Entry(distance, background=background_color)
dist_threshold.grid_remove()
run_sim1 = ttk.Button(distance, text='Run Clustering Analysis', command=lambda:threader_cluster('D'))
run_sim1.grid(row=5, column=1)
#-------Coordinate Clustering-----------#
labelcoords = tk.Label(coords, text='No Mode Selected', bg= background_color, fg=foreground_color)
labelcoords.grid(row=0, column=0)
entry_labelcoords = tk.Label(coords, text='', bg= background_color, fg=foreground_color)
entry_labelcoords.grid(row=1, column=1)
number_of_clusters_coords = ttk.Entry(coords, background=background_color)
number_of_clusters_coords.grid_remove()
entry_labelcyclecoords= tk.Label(coords, text='', bg= background_color, fg=foreground_color)
entry_labelcyclecoords.grid(row=3, column=1)
maxcycles_coords= ttk.Entry(coords, background=background_color)
maxcycles_coords.grid_remove()
coords_threshold = ttk.Entry(coords, background=background_color)
coords_threshold.grid_remove()
run_sim1 = ttk.Button(coords, text='Run Clustering Analysis', command=lambda:threader_cluster('C'))
run_sim1.grid(row=5, column=1)

var = tk.IntVar()
var2 = tk.IntVar()
var3 = tk.IntVar()

checkbutton = tk.Checkbutton(clusterframe, text='K-Means', variable = var, onvalue=1, offvalue=0, command=lambda:checkfunc())
checkbutton.grid(row=1, column=0)

checkbutton1 = tk.Checkbutton(clusterframe , text='DBSCANS', variable = var2, onvalue=1, offvalue=0, command=lambda:checkfunc())
checkbutton1.grid(row=3, column=0)

checkbutton2 = tk.Checkbutton(clusterframe , text='Do PCA?', variable = var3, onvalue=1, offvalue=0, command=lambda:checkfunc())
checkbutton2.grid(row=1, column=4)

iter_count_label = tk.Label(clusterframe, text='Run Count', bg= background_color, fg=foreground_color)

iter_count_label.grid(row=2, column=4)
iter_entry = ttk.Entry(clusterframe, background=background_color)
iter_entry.grid(row=3, column=4)

def checkfunc():
    if var.get() == 1 and var2.get() == 1:
        labelx.config(text='Only One Mode at A Time')
        entry_label.config(text='')
        number_of_clusters_angle.grid_remove()
        angle_threshold.grid_remove()
        maxcycles_angle.grid_remove()
        entry_labelcycle.config(text='')

        labeldist.config(text='Only One Mode at A Time')
        entry_labeldist.config(text='')
        number_of_clusters_dist.grid_remove()
        dist_threshold.grid_remove()
        maxcycles_dist.grid_remove()
        entry_labelcycledist.config(text='')

        labelcoords.config(text='Only One Mode at A Time')
        entry_labelcoords.config(text='')
        number_of_clusters_coords.grid_remove()
        coords_threshold.grid_remove()
        maxcycles_coords.grid_remove()
        entry_labelcyclecoords.config(text='')

    elif var.get() == 1:
        labelx.config(text='K-Means')
        entry_label.config(text='Number of Expected Clusters: ')
        number_of_clusters_angle.grid(row=2, column=1)
        entry_labelcycle.config(text='Max Cycles:' ) 
        maxcycles_angle.grid(row=4, column=1)
        
        labeldist.config(text='K-Means')
        entry_labeldist.config(text='Number of Expected Clusters: ')
        number_of_clusters_dist.grid(row=2, column=1)
        entry_labelcycledist.config(text='Max Cycles:' ) 
        maxcycles_dist.grid(row=4, column=1)

        labelcoords.config(text='K-Means')
        entry_labelcoords.config(text='Number of Expected Clusters: ')
        number_of_clusters_coords.grid(row=2, column=1)
        entry_labelcyclecoords.config(text='Max Cycles:' ) 
        maxcycles_coords.grid(row=4, column=1)

    elif var2.get() == 1:
        entry_label.config(text='Clustering Threshold: ')
        angle_threshold.grid(row=2, column=1)
        labelx.config(text='DBSCANS')

        entry_labeldist.config(text='Clustering Threshold: ')
        dist_threshold.grid(row=2, column=1)
        labeldist.config(text='DBSCANS')

        entry_labelcoords.config(text='Clustering Threshold: ')
        coords_threshold.grid(row=2, column=1)
        labelcoords.config(text='DBSCANS')

    else:
        labelx.config(text='No Mode Selected')
        entry_label.config(text='')
        number_of_clusters_angle.grid_remove()
        angle_threshold.grid_remove()
        entry_labelcycle.config(text='')
        maxcycles_angle.grid_remove()

        labeldist.config(text='No Mode Selected')
        entry_labeldist.config(text='')
        number_of_clusters_dist.grid_remove()
        dist_threshold.grid_remove()
        entry_labelcycledist.config(text='')
        maxcycles_dist.grid_remove()

        labelcoords.config(text='No Mode Selected')
        entry_labelcoords.config(text='')
        number_of_clusters_coords.grid_remove()
        coords_threshold.grid_remove()
        entry_labelcyclecoords.config(text='')
        maxcycles_coords.grid_remove()

def threader_cluster(metric):
    global thread1
    if metric == 'A':
        thread1 = threading.Thread(target=angle_cluster)
    if metric == 'D':
        thread1 = threading.Thread(target=distance_cluster)
    if metric == 'C':
        thread1 = threading.Thread(target=coordinate_cluster)
    thread1.start()
    thread_name = ['Clustering Job: ' + name.get(), time.strftime("%H:%M:%S")]
    active_thread_list.append(thread_name)
    cluster_check(0, thread_name)

def cluster_check(count, thread_name):
    if thread1.is_alive():
        count += 1
        clusterframe.after(100, lambda:cluster_check(count, thread_name))
    else:
        active_thread_list.remove(thread_name)
        status1.config(text='Clustering Complete After ~'+ str(int(count/600))+ ' minutes')
        #os.chdir(original_dir)

def angle_cluster():
    list_file = list_file_name.get()
    if var3.get()==1:
        PCA='True'
    else:
        PCA='False'
    print('in angle_cluster, kmeans')
    if var.get() == 1:
        status1.config(text='Finding K++Means Starting Points')
        number_of_clusters = number_of_clusters_angle.get()
        max_cycles= maxcycles_angle.get()
        folder_name = name.get()
        number_of_files = num.get()
        run_count = iter_entry.get()
        result = subprocess.Popen(['bash', script_dir + 'file_sort_kmeansplus', number_of_files, number_of_clusters, max_cycles, 'A', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI
    if var2.get() == 1:
        threshold = angle_threshold.get()
        number_of_files = num.get()
        metric = 'A'
        folder_name = name.get()
        run_count = iter_entry.get()
        result = subprocess.Popen(['bash', script_dir + 'file_sort_dbscan', number_of_files, threshold, 'A', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI
	
def distance_cluster():
    list_file = list_file_name.get()
    print('in distance cluster')
    if var3.get()==1:
        PCA='True'
    else:
        PCA='False'
    if var.get() == 1:
        number_of_clusters = number_of_clusters_dist.get()
        max_cycles = maxcycles_dist.get()
        folder_name = name.get()
        number_of_files = num.get()
        run_count = iter_entry.get()
        status1.config(text='Finding K++Means Starting Points')
        result = subprocess.Popen(['bash', script_dir + 'file_sort_kmeansplus', number_of_files, number_of_clusters, max_cycles, 'D', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI
    if var2.get() == 1:
        print('in dbscans')
        threshold = dist_threshold.get()
        number_of_files = num.get()
        folder_name = name.get()
        run_count = iter_entry.get()
        print(threshold, number_of_files, folder_name, run_count)
        result = subprocess.Popen(['bash', script_dir + 'file_sort_dbscan', number_of_files, threshold, 'D', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI
	
def coordinate_cluster():
    list_file = list_file_name.get()
    if var3.get()==1:
        PCA='False'
        print('Cannot Do PCA on Coordinates so Running with no PCA')
    else:
        PCA='False'
    if var.get() == 1:
        number_of_clusters = number_of_clusters_coords.get()
        max_cycles = maxcycles_coords.get()
        folder_name = name.get()
        number_of_files = num.get()
        run_count = iter_entry.get()
        status1.config(text='Finding K++Means Starting Points')
        result = subprocess.Popen(['bash', script_dir + 'file_sort_kmeansplus', number_of_files, number_of_clusters, max_cycles, 'C', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI
    if var2.get() == 1:
        threshold = coords_threshold.get()
        number_of_files = num.get()
        folder_name = name.get()
        run_count = iter_entry.get()
        result = subprocess.Popen(['bash', script_dir + 'file_sort_dbscan', number_of_files, threshold, 'C', folder_name, PCA, run_count, list_file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in iter(result.stdout.readline, ''):
            status1.config(text=line.strip())  # Update label
            clusterframe.update_idletasks()  # Refresh GUI


checkbutton.flash()
checkbutton1.flash()
checkbutton2.flash()

labelx.grid(row=0, column=0)

#--------------------GAUSSIAN---------------------#
gaussian = tk.Frame(notebook, bg=background_color)
listname = tk.Label(gaussian, text='Welcome To Gaussian File Submission Interface!', bg = background_color, fg=foreground_color, font=('Arial',20))
listname.grid(row=0, column=2)
baselabel = tk.Label(gaussian, text='Enter List File Name: ', bg = background_color, fg=foreground_color, font=('Arial',12))
baselabel.grid(row=1, column=2)
listname_entry = ttk.Entry(gaussian, background=background_color)
listname_entry.grid(row=2, column=2)
batchlabel = tk.Label(gaussian, text='Enter Batch Size: ', bg = background_color, fg=foreground_color, font=('Arial',12))
batchlabel.grid(row=3, column=2)
batch_entry = ttk.Entry(gaussian, background=background_color)
batch_entry.grid(row=4, column=2)
button4 = tk.Button(gaussian, text = 'Choose your directory for Gaussian', command=lambda:browse_directory('Gaussian'))
button4 = button4.grid(row=5, column=2)
submitbutt = tk.Button(gaussian, text = 'Submit File List to Queue', command=lambda:add_to_queue('Gaussian'))
submitbutt.grid(row=7, column=2)
gaussstat = tk.Label(gaussian, text='Current Job Status',  bg = background_color, fg=foreground_color)
gaussstat.grid(row = 9, column=2)
progresslabel = tk.Label(gaussian, text='Job Submission Progress: ',  bg = background_color, fg=foreground_color)
progresslabel.grid(row=10, column=2)
progress = ttk.Progressbar(gaussian, length = 200)
progress.place(x=185, y=210, height=15)

    

def main_threader(base_list, batch_size):
    global mainthread
    mainthread = threading.Thread(target=build_queue, args=(base_list, batch_size, ))
    return mainthread

def build_queue(base_list, batch_size): 
    progress["value"]=0
    with open(base_list, 'r') as queuefile1:
        q = Queue()
        total_file_count = 0
        file_list = csv.reader(queuefile1)
        for file in file_list:
            total_file_count += 1
            q.put(file)
    thread_manager(q, total_file_count, batch_size)

def progressor(total_file_count, batch_size, count):
    fraction = 1/total_file_count
    progress.step(fraction*99.99)
    return

def thread_manager(q, total_file_count, batch_size):
    submission_count = 0
    active_threads = []
    while not q.empty() or any(thread.is_alive() for thread in active_threads):
        active_threads = [thread for thread in active_threads if thread.is_alive()]
        while len(active_threads) < int(batch_size) and not q.empty():
            start_thread(q, active_threads)
            submission_count += 1
            progressor(total_file_count, int(batch_size), submission_count)
    return

def checker(count, thread_name):
    if mainthread.is_alive():
        count += 1
        gaussian.after(100, lambda:checker(count, thread_name))
    else:
        gaussstat.config(text='Gaussian Jobs Complete After ~'+ str(int(count/600))+ ' minutes')
        active_thread_list.remove(thread_name)

def start_thread(q, active_threads):
    curr = q.get()
    gaussstat.config(text='Submitting File: ' + curr[0])
    thread = threading.Thread(target=file_submit, args=(curr[0],))
    thread.start()
    active_threads += [thread]

def file_submit(file):
    subprocess.run(['g16', file], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

#-------------------ACTIVE THREADS----------------#
monitor = tk.Frame(notebook, bg=background_color)
activelabel = tk.Label(monitor, text='Monitor Active Threads',  bg = background_color, fg=foreground_color, font=('Arial',24))
activelabel.grid(row=0,column=0)
all_labels = {}
label_list = []

def start():
    monitor_thread = threading.Thread(target=checklist)
    monitor_thread.start()
def checklist():
    for file_name in all_labels:
        label = all_labels[file_name]
        if file_name not in active_thread_list:
            label.destroy()
    for i, job_name in enumerate(active_thread_list, start=1):
            label = tk.Label(monitor, text=job_name,  bg = background_color, fg=foreground_color, font=('Arial',12))
            label.grid(row=i, column=0, sticky='w')
            all_labels[job_name[1]] = label
            label_list.append(job_name)
    monitor.after(10000, lambda:checklist())

start()
#--------------------NOTEBOOK---------------------#
notebook.add(frame1,text='Home')
notebook.add(peptide_frame, text = 'Peptide Builder')
notebook.add(inputframe,text='Input Files')
notebook.add(msaframe,text='Run MSA')
notebook.add(clusterframe,text='Clustering')
notebook.add(gaussian,text='Submit to Gaussian')
notebook.add(monitor, text='Active Jobs')


#MISC FUNCTIONS
def cwd():
    k = subprocess.Popen(['pwd'])
    messagebox.showinfo("Current Working Directory", os.getcwd())


root.mainloop()
