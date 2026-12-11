import sys
import math
import numpy as np
from math import e
import matplotlib 
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt

def create_linear(total_step_count, line, saved, final, initial):
            slope=((int(final)-int(initial)))/(int(total_step_count))
            intercept = int(final)-slope*int(total_step_count)
            list_line = line.split(',')
            step = ''
            for i in [list_line]:
                for j in i:
                    if 'istep2' in j:
                        for char in j[8:]:
                            step += char
            tempi = saved
            temp0 = int((slope*(int(step))) + intercept)
            value1 = [' value1='+str(tempi)]
            value2 = [' value2='+str(temp0)+' / \n']
            saved = temp0
            new_row = list_line[0:3] + value1 + value2
            linetowrite = ','.join(new_row)
            return  [linetowrite,saved], float(tempi), float(step), float(temp0)
def create_exponential(total_step_count, line, saved, final, initial):
    b = math.log(int(initial)/float(final))/(-int(total_step_count))
    b = math.exp(b)
    A = float(final)/(b**(int(total_step_count)))
    step = ''
    list_line = line.split(',')
    for i in [list_line]:
        for j in i:
            if 'istep2' in j:
                for char in j[8:]:
                    step += char
    tempi = saved
    temp0 = int(A*b**(int(step)))
    value1 = [' value1='+str(tempi)]
    value2 = [' value2='+str(temp0)+' / \n']
    saved = temp0
    new_row = list_line[0:3] + value1 + value2
    linetowrite = ','.join(new_row)  
    return [linetowrite,saved], float(tempi), float(step), float(temp0)
def create_quadratic(total_step_count, line, saved, final, initial):
    a = -int(total_step_count)/(int(initial)**2-int(final)**2)
    b = int(total_step_count)-a*int(final)**2
    intercept = int(total_step_count)-a*int(final)**2
    step = ''
    list_line = line.split(',')
    for i in [list_line]:
        for j in i:
            if 'istep2' in j:
                for char in j[8:]:
                    step += char
    tempi = saved
    temp0 = int(math.sqrt((int(step)-b)/a))
    value1 = [' value1='+str(tempi)]
    value2 = [' value2='+str(temp0)+' / \n']
    saved = temp0
    new_row = list_line[0:3] + value1 + value2
    linetowrite = ','.join(new_row)  
    return [linetowrite,saved], float(tempi), float(step), float(temp0)
def create_hold(line, settemp):
    step = ''
    list_line = line.split(',')
    for i in [list_line]:
        for j in i:
            if 'istep2' in j:
                for char in j[8:]:
                    step += char
    tempi = settemp
    temp0 = settemp
    value1 = [' value1='+str(tempi)]
    value2 = [' value2='+str(temp0)+' / \n']
    new_row = list_line[0:3] + value1 + value2
    linetowrite = ','.join(new_row)  
    return linetowrite, step
def modify_heat(user_temp, output_file, mode, input_file):
    with open(input_file, "r") as f:
        lines = f.readlines()
    
    # Replace temp0 value
    new_lines = []
    saved = 10
    total_step_count= ''
    all_temps = []
    all_steps = []
    for line in lines:
        if "temp0=" in line:
            line = f"  temp0={user_temp},\n"  # Replace temp0 line
        if 'nstlim' in line:
            for i in line[9:]:
                if i != ',':
                    total_step_count += i
        elif "&wt" in line and mode == "L" and 'END' not in line:
            lines, tempi, step, temp0 =create_linear(total_step_count, line, saved, user_temp, 10)
            line=lines[0]
            saved=lines[1]
            heating_mode = 'Linear'
        elif "&wt" in line and mode == "E" and 'END' not in line:
            lines, tempi, step,temp0=create_exponential(total_step_count, line, saved, user_temp, 10)
            line=lines[0]
            saved=lines[1]
            heating_mode = 'Exponential'
        elif "&wt" in line and mode == "Q" and 'END' not in line:
            lines, tempi, step, temp0=create_quadratic(total_step_count, line, saved, user_temp, 10)
            line=lines[0]
            saved=lines[1]
            heating_mode = 'Quadratic'
        if "&wt" in line:
            all_temps.append(tempi)
            all_steps.append(step)
        #all_temps.append(temp0)
        new_lines.append(line)
    all_temps[-1]=temp0
    all_steps=all_steps[:-1]
    all_steps.insert(0,0)
    # Write to the new output file
    output_file_name = output_file+'_Heat.in'
    with open(output_file_name, "w") as f:
        f.writelines(new_lines)

    print(f"New file '{output_file_name}' created with temp0={user_temp} and {heating_mode} heating mode")
    return all_temps, all_steps
def modify_cool(user_temp, output_file, mode, input_file):
    with open(input_file, "r") as f:
        lines = f.readlines()
    
    # Replace temp0 value
    new_lines = []
    saved = user_temp
    all_temps =[]
    all_steps=[]
    total_step_count= ''
    for line in lines:
        if "tempi=" in line:
            line = f"  tempi={user_temp},\n"  # Replace temp0 line
        if 'nstlim' in line:
            for i in line[9:]:
                if i != ',':
                    total_step_count += i
        elif "&wt" in line and mode == "L" and 'END' not in line:
            lines, tempi, step, temp0=create_linear(total_step_count, line, saved, 0, user_temp)
            line=lines[0]
            saved=lines[1]
            cooling_mode = 'Linear'
        elif "&wt" in line and mode == "E" and 'END' not in line:
            lines, tempi, step, temp0=create_exponential(total_step_count, line, saved, 1, user_temp)
            line=lines[0]
            saved=lines[1]
            cooling_mode = 'Exponential'

        elif "&wt" in line and mode == "Q" and 'END' not in line:
            lines, tempi, step, temp0=create_quadratic(total_step_count, line, saved, 0, user_temp)
            line=lines[0]
            saved=lines[1]
            cooling_mode = 'Quadratic'
        if "&wt" in line:
            all_temps.append(tempi)
            all_steps.append(step)
        new_lines.append(line)
    # Write to the new output file
    output_file_name = output_file+'_Cool.in'
    all_temps[-1]=temp0
    all_steps=all_steps[:-1]
    all_steps.insert(0,0)
    with open(output_file_name, "w") as f:
        f.writelines(new_lines)
    print(f"New file '{output_file_name}' created with temp0={user_temp} and {cooling_mode} cooling mode")
    return all_temps, all_steps
def modify_hold(user_temp, output_file, input_file):
    with open(input_file, "r") as f:
        lines = f.readlines()
    # Replace temp0 value
    new_lines = []
    for line in lines:
        if "tempi=" in line:
            line = f"  tempi={user_temp},\n"  # Replace temp0 line
        if "temp0=" in line:
            line = f"  temp0={user_temp}, \n"
        elif '&wt' in line:
            line, step = create_hold(line, user_temp)
        new_lines.append(line)
    output_file_name = output_file+'_Hold.in'
    with open(output_file_name, "w") as f:
        f.writelines(new_lines)
    print(f"New file '{output_file_name}' created with temp0={user_temp}")
    return user_temp, step

if len(sys.argv) != 6:
    print("Usage: python filemaker.py temp0 outputfile heatmode coolmode plot")
    sys.exit(1)

user_temp = sys.argv[1]
output_filename = sys.argv[2]
mode=sys.argv[3]
cool_mode = sys.argv[4]
plot = sys.argv[5]
schemes = ['L', 'Q', 'E']
special_characters = [' ', '*', '-', '=', '%', '&', '{', '}','<', '>', '?', '/', '$', '!', "'", ':', '@', '+', '`', '|']
#if output_filename in ['01_', '02_', 03_']:
#    print('invalid filename', output_filename)
#    print('switching to default filename: test)
#    output_filename = 'test'
if user_temp.isnumeric() == False:
    print('Temperature Must Be A String')
    sys.exit(1)
if any(i in output_filename for i in special_characters) == True:
    print('No Special Characters in File Names')
    sys.exit(1)
if mode[0].upper() not in schemes:
    print('Invalid Heating Mode ', mode)
    sys.exit(1)
if cool_mode[0].upper() not in schemes:
    print('Invalid Cooling Mode ', cool_mode)
    sys.exit(1)

temp1, step1 = modify_heat(user_temp, output_filename,mode[0].upper(), '02_Heat.in')
temp3, step3 = modify_cool(user_temp, output_filename,cool_mode[0].upper(), '04_Cool.in')
temp2, step2 = modify_hold(user_temp, output_filename, '03_Hold.in')

if plot=='True':
    step1 = np.array(step1)/10000
    step3 = np.array(step3)/10000 + 65

    all_steps = np.concatenate((step1, step3))
    all_vals = np.concatenate((temp1, temp3))

    fig, (ax1, ax2) = plt.subplots(1,2, sharey=True)
    fig.subplots_adjust(hspace=0.0)
    ax1.plot(all_steps, all_vals, '-o')
    ax2.plot(all_steps, all_vals, '-o')

    ax1.set_xlim(0,6)
    ax2.set_xlim(64,75)

    ax2.spines.left.set_visible(False)
    ax1.spines.right.set_visible(False)
    ax1.tick_params(labelleft=True, left=True) 
    ax2.tick_params(labelleft=False, left=False)
    ax1.xaxis.tick_bottom()
    ax2.xaxis.tick_bottom()

    d = 0.5  # proportion of vertical to horizontal extent of the slanted line
    kwargs = dict(marker=[(-d, -1), (d, 1)], markersize=12,
                linestyle="none", color='k', mec='k', mew=1, clip_on=False)
    ax1.plot([1,1], [1, 0], transform=ax1.transAxes, **kwargs)
    ax2.plot([0,0],[0,1], transform=ax2.transAxes, **kwargs)
    ax2.set_xlabel('Run Time (ps)')
    ax1.set_ylabel('Temperature (K)')
    plt.show()