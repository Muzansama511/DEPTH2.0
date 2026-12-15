'''
By Deep Shah
deep.viren_shah@students.iiserpune.ac.in 
Edited by Saksham Shrimali
'''

import os
import subprocess
import pandas as pd
from ..readers_writers import CIF, PDB
import numpy as np
from scipy.spatial import cKDTree

'''
Dependencies:
readers_writers.py : CIF and PDB classes

compiled using:
1. SciPy == 1.14.0
2. NumPy == 1.26.0
3. Pandas == 2.2.2
4. Python == 3.10.14

Example usage:
from make_depth_db_module import Make_depth_db
mdb = Make_depth_db()
mdb.generate_atom_depth_file('1a0m.pdb','/tmp') # generates the depth files for 1a0m.pdb in /tmp which uses globular depth
mdb.generate_atom_memb_depth_file('1a0m.pdb','/tmp', DISTANCE, DIVISIONS, TIMES_PARAM) # generates the depth files for 1a0m.pdb in /tmp which uses membrane depth
mdb.generate_atom_mono_depth_file('1a0m.pdb','/tmp','A') # generates the depth files for 1a0m.pdb in /tmp which uses globular depth isolating the input chain 'A'
mdb.generate_atom_mono_memb_depth_file('1a0m.pdb','/tmp','A', DIVISIONS, TIMES_PARAM) # generates the depth files for 1a0m.pdb in /tmp which uses membrane depth isolating the input chain 'A'
mdb.generate_atom_no_memb_depth_file('1a0m.pdb','/tmp') # generates the depth files for 1a0m.pdb in /tmp (Same as globular depth)
'''


def check_curved_memb(dum_df):
    return len(np.unique(dum_df['z_coord'].values))>2

def check_if_any_memb(z_lim,atm_df):
    l = list((((np.abs(atm_df['z_coord'].values)))>z_lim))

    return np.min(((np.abs(atm_df['z_coord'].values)))>z_lim)
    
def add_tm_info_to_charge_column(z_lim,atm_df:pd.DataFrame):
    atm_df = atm_df.copy()
    atm_df['charge']=(atm_df['z_coord'].values <= z_lim).astype(int)

    return atm_df

def add_nitrogen_atoms_block(dum_df:pd.DataFrame,xyz_max,xyz_min, DIVISIONS, TIMES_PARAM):
    z_lim = abs(dum_df['z_coord'].values[0])
    n_sheet = dum_df
    divisions = DIVISIONS
    num_across =int((((xyz_max-xyz_min+(2*(z_lim*TIMES_PARAM)))+1)/divisions))

    xs = np.linspace(xyz_min-(z_lim*TIMES_PARAM),xyz_max+(z_lim*TIMES_PARAM),num_across)
    ys = np.linspace(xyz_min-(z_lim*TIMES_PARAM),xyz_max+(z_lim*TIMES_PARAM),num_across)
    zs = np.linspace(-z_lim,z_lim,int(((((2*z_lim)+1))/divisions)))
    xv,yv = np.meshgrid(xs,ys)
    xvf = xv.flatten()
    yvf = yv.flatten()
    one_sheet = n_sheet.iloc[0].copy()
    n_sheet = pd.concat([n_sheet.iloc[:1],pd.DataFrame([one_sheet]*len(xvf))],ignore_index=True).iloc[1:]
    n_sheet['atom_name']='CX'
    n_sheet['x_coord']=xvf
    n_sheet['y_coord']=yvf
    one_sheet = n_sheet.copy()
    first=True
    for z in zs:
        if first:
            n_sheet['z_coord']=z
            if abs(z)==z_lim:
                n_sheet["res_name"] = "DUX"
            first=False
        else:
            one_sheet_copy = one_sheet.copy()
            one_sheet_copy['z_coord']=z
            if abs(z)==z_lim:
                one_sheet_copy["res_name"] = "DUX"
            n_sheet = pd.concat([n_sheet,one_sheet_copy],ignore_index=True)
    n_sheet['element_symbol'] = 'C'
    try:
        n_sheet['atom_number']=range(n_sheet['atom_number'].iloc[0],n_sheet['atom_number'].iloc[0]+len(n_sheet))
    except:
        n_sheet['atom_number']=n_sheet['atom_number'].iloc[0]
    return n_sheet,num_across

# DFS ITER VERSION
from collections import deque
def dfs_iterative(matrix, x, y, z, visited,directions):
    # Define the stack for the iterative DFS
    stack = deque([(x, y, z)])

    while stack:
        cx, cy, cz = stack.pop()
        # Check if the current position is out of bounds or already visited
        if cx < 0 or cy < 0 or cz < 0 or cx >= len(matrix[0][0]) or cy >= len(matrix[0]) or cz >= len(matrix) or visited[cz][cy][cx] or matrix[cz][cy][cx] == 0:
            continue
        # Mark the current position as visited
        visited[cz][cy][cx] = True

        # Add all neighboring positions to the stack
        for dx, dy, dz in directions:
            stack.append((cx + dx, cy + dy, cz + dz))
    return visited


def make_circular(matrix):
    '''
    takes a 3d/2d matrix and makes it so that the square shape becomes circle
    '''
    side_lim = len(matrix[0])
    mask = np.ones_like(matrix[0])
    for i in range(len(mask)):
        for j in range(len(mask[0])):
            if (i-(side_lim/2))**2 + (j-(side_lim/2))**2 > (side_lim//2)**2:
                mask[i][j] = 0 
    for i in range(len(matrix)):
        matrix[i] = matrix[i]*mask
    return matrix


def check_curved_memb_cif(dum_df):
    return len(np.unique(dum_df['Cartn_z'].values))>2

def check_if_any_memb_cif(z_lim,atm_df):
    l = list((((np.abs(atm_df['Cartn_z'].values)))>z_lim))

    return np.min(((np.abs(atm_df['Cartn_z'].values)))>z_lim)
    
def add_tm_info_to_charge_column_cif(z_lim,atm_df:pd.DataFrame):
    atm_df = atm_df.copy()
    atm_df["pdbx_formal_charge"]=(atm_df['Cartn_z'].values <= z_lim).astype(int)

    return atm_df

def add_nitrogen_atoms_block_cif(dum_df:pd.DataFrame,xyz_max,xyz_min, DIVISIONS, TIMES_PARAM):
    z_lim = abs(dum_df['Cartn_z'].values[0])
    n_sheet = dum_df
    divisions = DIVISIONS
    num_across =int((((xyz_max-xyz_min+(2*(z_lim*TIMES_PARAM)))+1)/divisions))

    xs = np.linspace(xyz_min-(z_lim*TIMES_PARAM),xyz_max+(z_lim*TIMES_PARAM),num_across)
    ys = np.linspace(xyz_min-(z_lim*TIMES_PARAM),xyz_max+(z_lim*TIMES_PARAM),num_across)
    zs = np.linspace(-z_lim,z_lim,int(((((2*z_lim)+1))/divisions)))
    xv,yv = np.meshgrid(xs,ys)
    xvf = xv.flatten()
    yvf = yv.flatten()
    one_sheet = n_sheet.iloc[0].copy()
    n_sheet = pd.concat([n_sheet.iloc[:1],pd.DataFrame([one_sheet]*len(xvf))],ignore_index=True).iloc[1:]

    n_sheet["label_atom_id"]='CX'
    n_sheet['Cartn_x']=xvf
    n_sheet['Cartn_y']=yvf
    one_sheet = n_sheet.copy()
    first=True
    for z in zs:
        if first:
            n_sheet['Cartn_z']=z
            if abs(z)==z_lim:
                n_sheet["label_comp_id"] = "DUX"
            first=False
        else:
            one_sheet_copy = one_sheet.copy()
            one_sheet_copy['Cartn_z']=z
            if abs(z)==z_lim:
                one_sheet_copy["label_comp_id"] = "DUX"
            n_sheet = pd.concat([n_sheet,one_sheet_copy],ignore_index=True)
    n_sheet["type_symbol"] = 'C'
    try:
        n_sheet['id']=range(n_sheet['id'].iloc[0],n_sheet['id'].iloc[0]+len(n_sheet))
    except:
        n_sheet['id']=n_sheet['id'].iloc[0]
    return n_sheet,num_across


def find_islands(matrix):
    

    # Initialize the visited 3D matrix with False
    visited = np.array([[[False for _ in range(len(matrix[0][0]))] for _ in range(len(matrix[0]))] for _ in range(len(matrix))])
    directions = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    visited = dfs_iterative(matrix,0,0,0,visited,directions)
    visited = make_circular(visited)
    return visited.flatten()

class Make_depth_db:
    def __init__(self,work_id='',work_dir='/tmp/work_dir',depth_exe='./DEPTH',keep="",cav=""):
        self.keep = keep
        self.cav = cav
        self.work_id = work_id
        self.work_dir = str(work_dir) + str(work_id)
        self.depth_exe = '/home/sitemaster/depth_server/tools/depthScripts/deep_depth/DEPTH'

        self.overwrite = False
        # if depth_exe!='./DEPTH':
        #     self.depth_exe = depth_exe
        # else:
        #     self.depth_exe = os.getcwd()+'/DEPTH'
        self.req_file_ends = ['atom.depth','residue.depth','.pdb','.cif']
        pass
    def calc_depth_for_pdb_list(self,pdb_list,out_dir):
        existing_completed_pdbs = self.get_completed_pdbs(out_dir)
        for pdb in pdb_list:
            if not self.overwrite and os.path.basename(pdb)[:-4] in existing_completed_pdbs:
               print(pdb,'Already computed! skipping.') 
               continue
            try:
                self.generate_atom_depth_file(pdb,out_dir)
            except:
                print('#::#',pdb,'Not processed')
    
    def get_completed_pdbs(self,out_dir):
        files = os.listdir(out_dir)
        di = {}
        for x in files:
            if x[:4] not in di:
                di[x[:4]] = 0
            di[x[:4]]+=1
        return [x for x in di if di[x] == len(self.req_file_ends)]
    def remove_sheet_islands(self,bin_matr):
        visited  = find_islands(bin_matr)
        return visited
        
    def remove_coinciding_atoms(self,df_hetatm,df_atm,num_across, DISTANCE):
        data = df_atm[['x_coord','y_coord','z_coord']].values
        kdt = cKDTree(data)
        dist = DISTANCE
        hetatm_values = df_hetatm[['x_coord','y_coord','z_coord']].values
        coinciding = kdt.query_ball_point(hetatm_values,dist)
        c = list(map(lambda x:True if len(x)==0 else False,coinciding))
        bin_matr = np.array(list(map(lambda x:1 if len(x)==0 else 0,coinciding))).reshape((-1,num_across,num_across))
        visited = self.remove_sheet_islands(bin_matr)
        
        updated_df = (df_hetatm[visited])
        return updated_df
    
    def remove_coinciding_atoms_cif(self,df_hetatm,df_atm,num_across, DISTANCE):
        data = df_atm[['Cartn_x','Cartn_y','Cartn_z']].values
        kdt = cKDTree(data)
        dist = DISTANCE
        hetatm_values = df_hetatm[['Cartn_x','Cartn_y','Cartn_z']].values
        coinciding = kdt.query_ball_point(hetatm_values,dist)
        c = list(map(lambda x:True if len(x)==0 else False,coinciding))
        bin_matr = np.array(list(map(lambda x:1 if len(x)==0 else 0,coinciding))).reshape((-1,num_across,num_across))
        visited = self.remove_sheet_islands(bin_matr)
        updated_df = (df_hetatm[visited])
        return updated_df
        
    def make_mono_pdb_file(self,pdb_path,chain):
        pdb_name = pdb_path.split('/')[-1].split('.')[0]
        pl1 = PDB(pdb_path)
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']

        pl1.div_df['ATOM'] = atm_df[atm_df['chain_id']==chain.upper()]
        if len(df_dict['ATOM'])==0:
            print(f'No chain {chain} found in pdb {pdb_name}')
            return None
        # print(pl1.df)
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_mono.pdb')
        out_path=self.work_dir+f'/{pdb_name}_mono.pdb'
        print(f'Monomer PDB file made at {out_path}')
        return out_path

     
    def make_mono_cif_file(self,cif_path,chain):
        pdb_name = cif_path.split('/')[-1].split('.')[0]
        pl1 = CIF(cif_path)
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']

        pl1.div_df['ATOM'] = atm_df[atm_df["label_asym_id"]==chain.upper()]
        # print(df_dict['ATOM'])
        if len(df_dict['ATOM'])==0:
            print(f'No chain {chain} found in pdb {pdb_name}')
            return None
        # print(pl1.df)
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_mono.cif')
        out_path=self.work_dir+f'/{pdb_name}_mono.cif'
        print(f'Monomer CIF file made at {out_path}')
        return out_path

    def make_memb_pdb_file(self,pdb_path, DISTANCE, DIVISIONS, TIMES_PARAM):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = pdb_path.split('/')[-1].split('.')[0]
        pl1 = PDB(pdb_path)
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df['res_name']!='DUM']
        dummy_atoms = hetatm_df[hetatm_df['res_name']=='DUM']
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        elif check_if_any_memb(max(abs(dummy_atoms['z_coord'])),atm_df):
            print(f'ERROR COMPLETELY GLOBULAR {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column(max(abs(dummy_atoms['z_coord'])),atm_df)
        tm_region = atm_df[atm_df['charge']==1]
        x_max = max((tm_region['x_coord']))
        x_min = min((tm_region['x_coord']))
        y_max = max((tm_region['y_coord']))
        y_min = min((tm_region['y_coord']))
        z_max = max((tm_region['z_coord']))
        z_min = min((tm_region['z_coord']))

        xyz_max = max(x_max,y_max,z_max,x_min,y_min,z_min)
        xyz_min = min(x_max,y_max,z_max,x_min,y_min,z_min)
        n_sheet,num_across = add_nitrogen_atoms_block(dummy_atoms,xyz_max,xyz_min, DIVISIONS, TIMES_PARAM)
        n_sheet = self.remove_coinciding_atoms(n_sheet,atm_df,num_across, DISTANCE)
        n_sheet['record_name'] = 'ATOM'
        try:
            n_sheet.drop('index',axis=1)
        except:
            pass

        atm_df = pd.concat([atm_df,n_sheet],ignore_index=True)
        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}.pdb')
        out_path=self.work_dir+f'/{pdb_name}.pdb'
        print(f'Membrane PDB file made at {out_path}')
        return out_path

    def make_memb_cif_file(self,cif_path, DISTANCE, DIVISIONS, TIMES_PARAM):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = cif_path.split('/')[-1].split('.')[0]
        pl1 = CIF(cif_path)
        print(len(pl1.df))
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df["label_comp_id"]!='DUM']
        dummy_atoms = hetatm_df[hetatm_df["label_comp_id"]=='DUM']
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb_cif(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        elif check_if_any_memb_cif(max(abs(dummy_atoms["Cartn_z"])),atm_df):
            print(f'ERROR COMPLETELY GLOBULAR {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column_cif(max(abs(dummy_atoms["Cartn_z"])),atm_df)
        tm_region = atm_df[atm_df["pdbx_formal_charge"]==1]
        x_max = max((tm_region["Cartn_x"]))
        x_min = min((tm_region["Cartn_x"]))
        y_max = max((tm_region["Cartn_y"]))
        y_min = min((tm_region["Cartn_y"]))
        z_max = max((tm_region["Cartn_z"]))
        z_min = min((tm_region["Cartn_z"]))

        xyz_max = max(x_max,y_max,z_max,x_min,y_min,z_min)
        xyz_min = min(x_max,y_max,z_max,x_min,y_min,z_min)
        n_sheet,num_across = add_nitrogen_atoms_block_cif(dummy_atoms,xyz_max,xyz_min, DIVISIONS, TIMES_PARAM)
        n_sheet = self.remove_coinciding_atoms_cif(n_sheet,atm_df,num_across, DISTANCE)
        n_sheet['group_PDB'] = 'ATOM'

        atm_df = pd.concat([atm_df,n_sheet],ignore_index=True)
        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}.cif')
        out_path=self.work_dir+f'/{pdb_name}.cif'
        print(f'Membrane CIF file made at {out_path}')
        return out_path

    def make_mono_memb_pdb_file(self,pdb_path,chain, DISTANCE, DIVISIONS, TIMES_PARAM):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = pdb_path.split('/')[-1].split('.')[0]
        pl1 = PDB(pdb_path)
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        atm_df = atm_df[atm_df["label_asym_id"] == chain.upper()]
        if len(atm_df)==0:
            print(f'No chain {chain} found in pdb {pdb_name}')
            return None
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df["label_comp_id"]!='DUM']
        dummy_atoms = hetatm_df[hetatm_df["label_comp_id"]=='DUM']
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb_cif(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column_cif(max(abs(dummy_atoms['z_coord'])),atm_df)
        x_max = max(abs(atm_df['x_coord']))
        x_min = min(abs(atm_df['x_coord']))
        y_max = max(abs(atm_df['y_coord']))
        y_min = min(abs(atm_df['y_coord']))
        z_max = max(abs(atm_df['z_coord']))
        z_min = min(abs(atm_df['z_coord']))

        xyz_max = max(x_max,y_max,z_max,x_min,y_min,z_min)
        n_sheet,num_across = add_nitrogen_atoms_block_cif(dummy_atoms,xyz_max,-xyz_max, DIVISIONS, TIMES_PARAM)
        n_sheet = self.remove_coinciding_atoms_cif(n_sheet,atm_df,num_across, DISTANCE
                                                   )
        n_sheet['record_name'] = 'ATOM'
        atm_df = pd.concat([atm_df,n_sheet],ignore_index=True)

        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_mono_memb.pdb')
        out_path=self.work_dir+f'/{pdb_name}_mono_memb.pdb'
        print(f'Monomer Membrane PDB file made at {out_path}')
        return out_path


    def make_mono_memb_cif_file(self,pdb_path,chain, DISTANCE, DIVISIONS, TIMES_PARAM):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = pdb_path.split('/')[-1].split('.')[0]
        pl1 = CIF(pdb_path)
        df_dict = pl1.div_df
        atm_df = df_dict['ATOM']
        atm_df = atm_df[atm_df['chain_id'] == chain.upper()]
        if len(atm_df)==0:
            print(f'No chain {chain} found in cif {pdb_name}')
            return None
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df['res_name']!='DUM']
        dummy_atoms = hetatm_df[hetatm_df['res_name']=='DUM']
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb_cif(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column_cif(max(abs(dummy_atoms["Cartn_z"])),atm_df)
        x_max = max((atm_df["Cartn_x"]))
        x_min = min((atm_df["Cartn_x"]))
        y_max = max((atm_df["Cartn_y"]))
        y_min = min((atm_df["Cartn_y"]))
        z_max = max((atm_df["Cartn_z"]))
        z_min = min((atm_df["Cartn_z"]))


        xyz_max = max(x_max,y_max,z_max,x_min,y_min,z_min)
        n_sheet,num_across = add_nitrogen_atoms_block_cif(dummy_atoms,xyz_max,-xyz_max, DIVISIONS, TIMES_PARAM)
        # print(n_sheet)
        n_sheet = self.remove_coinciding_atoms_cif(n_sheet,atm_df,num_across, DISTANCE)
        n_sheet['group_PDB'] = 'ATOM'
        atm_df = pd.concat([atm_df,n_sheet],ignore_index=True)

        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        # print(pl1.df)
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_mono_memb.cif')
        out_path=self.work_dir+f'/{pdb_name}_mono_memb.cif'
        print(f'Monomer Membrane CIF file made at {out_path}')
        return out_path

    def make_no_memb_pdb_file(self,pdb_path):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = pdb_path.split('/')[-1].split('.')[0]
        pl1 = PDB(pdb_path)
        df_dict = pl1.df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df['res_name']!='DUM']
        dummy_atoms = hetatm_df[hetatm_df['res_name']=='DUM']
        # print(dummy_atoms[['line_idx','atom_number']])
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column(max(abs(dummy_atoms['z_coord'])),atm_df)
        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_nonmemb.pdb')
        out_path=self.work_dir+f'/{pdb_name}_nonmemb.pdb'
        print(f'membraneless PDB file made at {out_path}')

        return out_path

    def make_no_memb_cif_file(self,cif_path):
        '''
        Requires to have a DUM-N face an a DUM-O face for membranes and will make a corrected membrane-pdb file
        '''
        pdb_name = cif_path.split('/')[-1].split('.')[0]
        pl1 = CIF(cif_path)
        df_dict = pl1.df
        atm_df = df_dict['ATOM']
        hetatm_df = df_dict['HETATM']
        not_dummy_atoms = hetatm_df[hetatm_df['group_PDB']!='DUM']
        dummy_atoms = hetatm_df[hetatm_df['group_PDB']=='DUM']
        
        if len(dummy_atoms)==0:
            print(f'ERROR NO MEMBRANE PRESENT {pdb_name}')
            return None
        elif check_curved_memb_cif(dummy_atoms):
            print(f'ERROR CURVED MEMBRANE {pdb_name}')
            return None
        atm_df = add_tm_info_to_charge_column_cif(max(abs(dummy_atoms["Cartn_z"])),atm_df)
        pl1.div_df['HETATM']=not_dummy_atoms
        pl1.div_df['ATOM'] = atm_df
        pl1.update_df_from_div()
        pl1.write_file(self.work_dir+f'/{pdb_name}_nonmemb.cif')
        out_path=self.work_dir+f'/{pdb_name}_nonmemb.cif'
        print(f'membraneless CIF file made at {out_path}')

        return out_path


    def generate_atom_memb_depth_file(self,pdb,out_dir, DISTANCE, DIVISIONS, TIMES_PARAM):
        self.setup_work_dir()
        op = self.make_memb_cif_file(pdb, DISTANCE, DIVISIONS, TIMES_PARAM)
        # assert 1==2
        if op==None:
            self.clean_up()
            return
        self.run_depth(op)
        self.move_files(out_dir)
        self.clean_up()

    def generate_atom_mono_depth_file(self,pdb,chain,out_dir):        
        self.setup_work_dir()
        op = self.make_mono_cif_file(pdb,chain)
        if op==None:
            self.clean_up()
            return
        self.run_depth(op)
        self.move_files(out_dir)
        self.clean_up()

    def generate_atom_no_memb_depth_file(self,pdb,out_dir):
        self.setup_work_dir()
        op = self.make_no_memb_cif_file(pdb)
        if op==None:
            self.clean_up()
            return
        self.run_depth(op)
        self.move_files(out_dir)
        self.clean_up()
    
    def generate_atom_mono_memb_depth_file(self,pdb,chain,out_dir, DISTANCE, DIVISIONS, TIMES_PARAM):
        self.setup_work_dir()
        op = self.make_mono_memb_cif_file(pdb,chain, DISTANCE, DIVISIONS, TIMES_PARAM)
        if op==None:
            self.clean_up()
            return
        self.run_depth(op)
        self.move_files(out_dir)
        self.clean_up()
    

    def generate_atom_depth_file(self,pdb,out_dir):
        self.setup_work_dir()
        self.run_depth(pdb)
        self.move_files(out_dir)
        self.clean_up()
    
    def setup_work_dir(self):
        try:
            os.makedirs(self.work_dir)

            os.system(f'scp {self.depth_exe} {self.work_dir}')
        except:
            pass

    def run_depth(self,pdb):
        pwd = os.getcwd()
        # print(pwd)
        print(f'cd {self.work_dir}')
        os.chdir(self.work_dir)
        if self.keep!="":
            self.keep = "-keep "+self.keep
        if self.cav!="":
            self.cav = "-cav "+self.cav
        depth_cmd = self.depth_exe+' -i '+ pdb + ' -o '+os.path.basename(pdb)[:-4] + ' '+self.keep+' '+self.cav
        print(depth_cmd)
        subprocess.run(depth_cmd.split(" "))
        os.chdir(pwd)
        print(f'cd {pwd}')


    def move_files(self,out_dir):
        pass
        # file_list = os.listdir(self.work_dir)

        # self.required_files = [x for x in file_list if self.in_req_list(x)]

        # for file in self.required_files:
        #     cmd = 'cp '+self.work_dir+'/'+file.replace('(',r'\(').replace(')',r'\)')+' '+out_dir+'/'+file.replace('(',r'\(').replace(')',r'\)')
        #     os.makedirs(out_dir, exist_ok=True)
        #     print(cmd)
        #     os.system(cmd)
    
    def clean_up(self):
        pass
        # if self.work_dir.find('tmp')==-1:
        #     return
        # cmd = 'rm -r '+self.work_dir
        # print(cmd)
        # os.system(cmd)
    def in_req_list(self,x):
        for y in self.req_file_ends:
            if x.endswith(y):
                return True
        return False


# trial = Make_depth_db(work_dir = '/Users/deepshah/Downloads/make_depth_db_module/tmp', keep='trial_sol')
# # trial.generate_atom_memb_depth_file('/Users/deepshah/Downloads/make_depth_db_module/9PNA.cif','/Users/deepshah/Downloads/make_depth_db_module/9PNA_files', DISTANCE, DIVISIONS, TIMES_PARAM)
# trial.generate_atom_memb_depth_file('/Users/deepshah/Downloads/make_depth_db_module/oriented_with_membrane(1).pdb','/Users/deepshah/Downloads/make_depth_db_module/9PNA_files', DISTANCE, DIVISIONS, TIMES_PARAM)
