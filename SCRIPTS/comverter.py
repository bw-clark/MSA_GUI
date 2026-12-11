import os 
import re
import sys

base_name = sys.argv[1]
element_map = {1:'H', 6: 'C', 7:'N', 8:'O', 16:'S', 15:'P'}

for filename in os.listdir('.'):
    if not filename.endswith(base_name):
        continue
    with open(filename, 'r', encoding='latin-1') as f:
        content = f.read()
    m = re.search(r'Charge\s*=\s(-?\d+)\s+Multiplicity\s*=\s*(\d+)', content)
    if m:
        charge, mult = m.groups()
    else:
        charge, mult = "0", "1"
    
    blocks = re.findall(r'Standard orientation.\s*\n(.*?)(?:\n\s*\n|\Z)',
    content, re.S
    )
    last_block = blocks
    list1 = blocks[0].split('\n')
    start_idx = 0
    for i, line in enumerate(list1):
        if i != 0 and '---' in line and start_idx == 0:
            start_idx = i+1
        elif start_idx != 0 and '---' in line:
            end_idx = i
    list1 = list1[start_idx:end_idx]
    coords = []
    for atom in list1:
        parts = atom.split('   ')
        new_parts = []
        for i in parts:
            if i != '':
                new_parts.append(i)
        x,y,z = map(str, new_parts[3:])
        el = new_parts[1]
        coords.append([element_map[int(el[-1])], x,  y, z])
    base = filename.replace('.log', '')
    com_filename = f"{base}.com"
    
    with open(com_filename,  'w') as out:
        out.write(f'%chk={base}.chk\n')
        out.write("#p opt b3lyp/6-31g(d)\n\n")
        out.write(f"{base}\n\n")
        out.write(f"{charge} {mult}\n")
        for line in coords:
            sep = "   "
            line = sep.join(line)
            out.write(line)
            out.write('\n')
        #out.write("\n".join(coords))
        out.write("\n\n")