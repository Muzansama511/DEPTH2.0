import pandas as pd
import numpy as np
import os
import sys

import re
'''
Written by Deep Shah
deep.viren_shah@students.iiserpune.ac.in
'''
def is_numeric(string):
    pattern = r"^-?\d+(\.\d+)?$"
    return bool(re.match(pattern, string))

class CIF():
    def __init__(self, path):
        '''
        The dataframe has the default_columns. All the dtatypes are string
        '''
        self.path = path[:68] + '/' + path[68:-13] + '.cif'
        # print(f"line 21 path - {path}")
        self.columns = []
        self.atoms=[]
        self.df = None
        self.div_df = None
        self.default_columns = ["group_PDB" ,"id" ,"type_symbol" ,"label_atom_id" ,"label_alt_id", "label_comp_id" ,"label_asym_id" ,"label_entity_id" ,"label_seq_id", "pdbx_PDB_ins_code" ,"Cartn_x" ,"Cartn_y" ,"Cartn_z", "occupancy", "B_iso_or_equiv", "pdbx_formal_charge" ,"auth_seq_id" ,"auth_comp_id" ,"auth_asym_id" ,"auth_atom_id", "pdbx_PDB_model_num"]
        self.int_columns = ["id","label_entity_id","label_seq_id","pdbx_PDB_model_num","auth_seq_id"]
        self.float_columns = ["Cartn_x","Cartn_y","Cartn_z","occupancy","B_iso_or_equiv"]

        if path.find('.cif')!=-1:
            self.read_file()
        elif path.find('.pdb')!=-1:
            self.from_pdb(path)
        else:
            print("Invalid file format")
            sys.exit(1)
        self.update_datatype()
        # self.re_index()
        self.divide_df()
    def read_file(self):
        with open(self.path,'r') as f:
            ls = f.readlines()
        for l in ls:
            l = l.strip()
            if l.startswith('_atom_site.'):
                column_name = l.split('.')[1]
                self.columns.append(column_name)
                continue
            elif l.startswith("ATOM") or l.startswith("HETATM"):
                arr = list(filter(lambda x:x!="",l.split(" ")))
                atom = {}
                for i,c in enumerate(self.columns):
                    atom[c] = arr[i]
                if (atom["label_alt_id"]=="." or atom["label_alt_id"]=="A"):
                    self.atoms.append(atom)
        df = pd.DataFrame(self.atoms)
        # print(df)
        self.df = df
        # return df
    def write_file(self,out_path):
        assert self.df is not None

        with open(out_path,'w')as f:
            f.write("loop_\n")
            for cn in self.default_columns:
                f.write("_atom_site."+cn+"\n")
            for i,row in self.df.iterrows():
                for cn in self.default_columns:
                    f.write(str(row[cn])+" ")
                f.write("\n")
        print("File written at ",out_path)
    
    def from_pdb(self,pdb_path):
        pdb = PDB(pdb_path)
        df = pdb.df
        # print(df)
        pdb_to_cif = {
            "record_name":"group_PDB",
            "serial_num":"id",
            "atom":"label_atom_id",
            "alt_loc":"label_alt_id",
            "res_name":"label_comp_id",
            "chain_id":"label_asym_id",
            "res_seq":"label_seq_id",
            "i_code":"pdbx_PDB_ins_code",
            "x":"Cartn_x",
            "y":"Cartn_y",
            "z":"Cartn_z",
            "occupancy":"occupancy",
            "temp_factor":"B_iso_or_equiv",
            "element":"type_symbol",
            "charge":"pdbx_formal_charge"
        }
        df = df.rename(columns=pdb_to_cif)
        df["label_entity_id"] = 1
        df["auth_seq_id"] = df["label_seq_id"]
        df["auth_comp_id"] = df["label_comp_id"]
        df["auth_asym_id"] = df["label_asym_id"]
        df["auth_atom_id"] = df["label_atom_id"]
        df["pdbx_PDB_model_num"] = 1
        df.replace("",".",inplace=True)
        df = df.loc[:,self.default_columns]
        self.df = df
    def divide_df(self):
        self.div_df = {}
        unique_records = self.df["group_PDB"].unique()
        for record in unique_records:
            self.div_df[record] = self.df[self.df["group_PDB"]==record]
    
    def update_df_from_div(self):
        self.df = pd.concat(list(self.div_df.values()))
        self.df.reset_index(drop=True,inplace=True)
    def update_datatype(self):
        for cn in self.int_columns:
            self.df[cn] = self.df[cn].apply(catch_int)
        for cn in self.float_columns:
            self.df[cn] = self.df[cn].apply(catch_float)
    def re_index(self):
        self.df["id"] = range(1,len(self.df)+1)

class PDB():
    def __init__(self, path):
        '''
        The dataframe has the default_columns. All the dtatypes are string
        '''
        self.path = path
        self.columns = []
        self.atoms=[]
        self.df = None
        self.div_df=None
        self.int_columns = ["serial_num","res_seq"]
        self.float_columns = ["x","y","z","occupancy","temp_factor"]
        self.default_columns = ["record_name", "serial_num", "atom", "alt_loc", "res_name", "chain_id", "res_seq", "i_code", "x", "y", "z", "occupancy", "temp_factor", "element", "charge"]
        self.indices = ["1-6","7-11","13-16","17","18-20","22","23-26","27","31-38","39-46","47-54","55-60","61-66","77-78","79-80"]
        self.atoms=[]
        if path.find('.pdb')!=-1:
            self.read_file()
        elif path.find('.cif')!=-1:
            self.from_cif(path)
        else:
            print("Invalid file format")
            sys.exit(1)
        print(self.df)
        
        self.update_datatype()
        # self.re_index()
        self.divide_df()
    def read_file(self):
        with open(self.path,'r') as f:
            ls = f.readlines()
        
        for l in ls:
            l = l.strip()
            atom={}
            if l.startswith('ATOM') or l.startswith('HETATM'):
                for cn,id in zip(self.default_columns,self.indices):
                    if id.find("-")!=-1:
                        atom[cn] = l[int(id.split("-")[0])-1:int(id.split("-")[1])].strip()
                    else:
                        atom[cn] = l[int(id)-1].strip()
                if atom["alt_loc"]=="" or atom["alt_loc"]=="A":
                    self.atoms.append(atom)
        df = pd.DataFrame(self.atoms)
        # print(df)
        self.df = df
        # return df
    def write_file(self,out_path):
        assert self.df is not None
        with open(out_path,'w')as f:
            for i,row in self.df.iterrows():
                line = ' '*80
                for cn,id in zip(self.default_columns,self.indices):
                    if id.find("-")!=-1:
                        # print(row[cn], " ", row[cn].isdecimal(), " ", row[cn].isnumeric())
                        if is_numeric(row[cn]) or cn=="element":
                            # print(row[cn])
                            # print('"'+str(row[cn]).rjust(int(id.split("-")[1])-int(id.split("-")[0])+1)+'"')
                            line = line[:int(id.split("-")[0])-1]+str(row[cn]).rjust(int(id.split("-")[1])-int(id.split("-")[0])+1)+line[int(id.split("-")[1]):]
                        else:
                            # print('"'+str(row[cn]).ljust(int(id.split("-")[1])-int(id.split("-")[0])+1)+'"')
                            line = line[:int(id.split("-")[0])-1]+str(row[cn]).ljust(int(id.split("-")[1])-int(id.split("-")[0])+1)+line[int(id.split("-")[1]):]
                    else:
                        # print('"' + row[cn]+'"')
                        if row[cn]!="":
                            line = line[:int(id)-1]+row[cn]+line[int(id):]
                        else:
                            line = line[:int(id)-1]+" "+line[int(id):]
                f.write(line)
                f.write("\n")
        print("File written at ",out_path)
    def from_cif(self,cif_path):
        cif = CIF(cif_path)
        df = cif.df
        cs = df.columns
        cif_to_pdb = {
            "group_PDB":"record_name",
            "id":"serial_num",
            "label_atom_id":"atom",
            "label_alt_id":"alt_loc",
            "label_comp_id":"res_name",
            "label_asym_id":"chain_id",
            "label_seq_id":"res_seq",
            "pdbx_PDB_ins_code":"i_code",
            "Cartn_x":"x",
            "Cartn_y":"y",
            "Cartn_z":"z",
            "occupancy":"occupancy",
            "B_iso_or_equiv":"temp_factor",
            "type_symbol":"element",
            "pdbx_formal_charge":"charge"
        }
        drop_cs = list(filter(lambda x : x not in cif_to_pdb.keys(),cs))
        df.drop(columns=drop_cs,inplace=True)
        df = df.rename(columns=cif_to_pdb)
        df.replace(".","",inplace=True)
        df.replace("?","",inplace=True)
        self.df = df
    
    def divide_df(self):
        self.div_df = {}
        unique_records = self.df["record_name"].unique()
        for record in unique_records:
            self.div_df[record] = self.df[self.df["record_name"]==record]
    
    def update_df_from_div(self):
        self.df = pd.concat(list(self.div_df.values()))
        self.df.reset_index(drop=True,inplace=True)
    def update_datatype(self):
        for cn in self.int_columns:
            self.df[cn] = self.df[cn].apply(catch_int)
        for cn in self.float_columns:
            self.df[cn] = self.df[cn].apply(catch_float)
    def re_index(self):
        self.df["serial_num"] = range(1,len(self.df)+1)

def catch_int(s):
    try:
        return int(s)
    except:
        return 0
def catch_float(s):
    try:
        return float(s)
    except:
        return 0.0
    