import csv as csv 
import sys
class Tleap_files:
    def __init__(self, peptide_sequence, output_filename, n_term, c_term, co):
        self.charge = 0
        self.n_term = n_term
        self.c_term = c_term
        self.co = co
        self.peptide_sequence = peptide_sequence
        self.name = output_filename
        self.charge_dict_amber = {'SER':0, 'TYR':0, 'THR':0, 'ASN':0, 'GLN':0, 'ASP':-1, 'GLU':-1, 'LYS':+1, 'ARG':+1, 'HIS':+1, 'GLY':0, 'ALA':0, 'VAL':0, 'CYS':0, 'PRO':0, 'LEU':0, 'ILE':0, 'MET':0, 'TRP':0, 'PHE':0}
        self.charge_dict_non_amber = {'PIP':0, 'NPIP':0, 'CPIP':0, 'COH':0, 'NH3':0, 'PROH':1}
        self.amber_residues = ['SER', 'TYR', 'THR', 'ASN', 'GLN', 'ASP', 'GLU', 'LYS', 'ARG', 'HIS', 'GLY', 'ALA', 'VAL', 'CYS', 'PRO', 'LEU', 'ILE', 'MET', 'TRP', 'PHE']
        self.non_standards = ['PIP', 'NPIP', 'CPIP', 'COH', 'NH3', 'PROH']
        self.pip_standards = []
        self.lines = ['source leaprc.protein.ff14SB', 'loadamberprep ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/COH/COH.prepin', 'loadamberparams ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/COH/COH_gaff.frcmod', 'loadamberprep ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/NH3/NH3.prepin', 'loadamberparams ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/NH3/NH3_gaff.frcmod']
        self.sequence = ''
        self.sequence_str = 'peptide = sequence { '
        if self.n_term == 0:
            self.sequence_str = 'peptide = sequence { NH3'
        else:
            self.sequence_str = 'peptide = sequence { '
    def inputmaker(self):
        current_peptide = ''
        peptide_list = ['NH3']
        peptide_count = 0
        for i in self.peptide_sequence:
            current_peptide += i
            if current_peptide in self.amber_residues or current_peptide in self.non_standards:
                if current_peptide == 'PRO' and self.co == 1 and peptide_count == 0:
                    current_peptide = 'PROH'
                peptide_count += 1
                if peptide_count == 1:
                    if self.n_term == 1:
                        self.charge += 1
                        current_peptide = 'N'+current_peptide
                        self.sequence_str += ' ' + current_peptide + ' '
                    else:
                        self.sequence_str += ' ' + current_peptide + ' '
                if peptide_count == len(self.peptide_sequence)//3:
                    if self.c_term == 1:
                        self.charge -= 1
                        current_peptide = 'C'+current_peptide
                        self.sequence_str += ' ' + current_peptide + ' '  
                    else:
                        self.sequence_str += ' ' + current_peptide + ' '
                if peptide_count != 1 and peptide_count != len(self.peptide_sequence)//3:
                    self.sequence_str += ' ' + current_peptide + ' '
                peptide_list.append(current_peptide)
                if current_peptide in self.non_standards:
                    self.pip_standards += [current_peptide]
                current_peptide=''
        
        if self.c_term == 0:
            self.sequence_str += 'COH }'
        else:
            self.sequence_str += ' }'
        for i in peptide_list:
            if i in self.amber_residues:
                self.charge += self.charge_dict_amber[i]
            elif i in self.non_standards:
                self.charge += self.charge_dict_non_amber[i]
        print('CHARGE: ', self.charge)
        return self.charge

    def writer(self):
        for i in self.pip_standards: 
    
            self.lines += ['loadamberprep' + ' ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/' + i +'/' + i + '.prepin']
            self.lines += ['loadamberparams' + ' ~/amber24/GUI/INPUTS/NON_STANDARD_PARAMS/' + i +'/' + i + '_gaff.frcmod']

        self.lines += [self.sequence_str]
        self.lines += ['saveAmberParm peptide pap7 rst7']
        self.lines += ['quit']
        name = self.name + 'Tleap.in'
        with open(name, 'w', newline='') as file:
            writer = csv.writer(file)
            for i in self.lines:
                writer.writerow([[i][0]])
peptide_sequence = sys.argv[1]
n_term = sys.argv[2]
c_term = sys.argv[3]
co = sys.argv[4]
test = Tleap_files(peptide_sequence, peptide_sequence, int(n_term), int(c_term), int(co))
charge = test.inputmaker()
test.writer()