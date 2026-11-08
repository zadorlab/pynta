from molecule.molecule import Molecule,Atom,Bond
from ase.io import read, write
from ase import Atoms
from ase.data import covalent_radii, atomic_numbers
from ase.geometry import get_distances, find_mic
from ase.geometry.analysis import Analysis
from ase.calculators.mixing import SumCalculator
from ase.constraints import FixAtoms
from ase.io.trajectory import Trajectory
from ase.vibrations import VibrationsData
from ase.thermochemistry import HarmonicThermo, IdealGasThermo
from pynta.utils import get_unique_sym, get_occupied_sites, sites_match, SiteOccupationException, to_ase_software, name_to_ase_opt, construct_constraint
from pynta.calculator import SpringCalculator, get_energy_forces_springs, get_energy_forces_nonbonded_repulsion, get_energy_forces_atom_retention
from pynta.mol import *
from copy import deepcopy
import itertools
from scipy.optimize import least_squares
from molecule.exceptions import AtomTypeError
from molecule.molecule.atomtype import ATOMTYPES
import numpy as np
import json
import shutil
import os
import logging

def generate_site_molecule(slab, target_sites, sites, site_adjacency, max_dist=None):
    
    #find overall neighboring sites
    if max_dist:
        neighbor_sites = []
        ninds = []
        for i,site in enumerate(sites):
            for target_site in target_sites:
                v,dist = get_distances([site["position"]], [target_site["position"]], cell=slab.cell, pbc=slab.pbc)

                if np.linalg.norm(v[:2]) < max_dist:
                    neighbor_sites.append(site)
                    ninds.append(i)
                    break
    else:
        neighbor_sites = sites[:]
        ninds = list(range(len(sites)))
    
    atoms = []
    
    for nsite in neighbor_sites:
        atoms.append(Atom(element="X", lone_pairs=0, site=nsite["site"], morphology=nsite["morphology"]))
    
    mol = Molecule(atoms=atoms,multiplicity=1)
    
    
    for i,nind in enumerate(ninds):
        adjinds = site_adjacency[nind]
        for adjind in adjinds:
            if adjind in ninds:
                j = ninds.index(adjind)
                if not mol.has_bond(mol.atoms[i],mol.atoms[j]):
                    mol.add_bond(Bond(mol.atoms[i],mol.atoms[j],1.0))
    
    return mol,neighbor_sites,ninds


def generate_adsorbate_molecule(adslab, sites, site_adjacency, nslab, max_dist=None, allowed_site_dict=dict()):
    #adsorbate
    ad = adslab[nslab:]
    adanalysis = Analysis(ad)
    adadj = adanalysis.adjacency_matrix[0]
    adatoms = []
    for at in ad:
        sym = at.symbol
        if sym in ['N','P']:
            adatoms.append(Atom(element=sym, lone_pairs=1))
        elif sym in ['O','S']:
            adatoms.append(Atom(element=sym, lone_pairs=2))
        elif sym in ["F","Cl","Br","I"]:
            adatoms.append(Atom(element=sym, lone_pairs=3))
        elif sym in ["Si","C","H","Li"]:
            adatoms.append(Atom(element=sym, lone_pairs=0))
        else:
            raise ValueError("Cannot handle atom {}".format(sym))
            
    admol = Molecule(atoms=adatoms)
    for i in range(len(adatoms)):
        for j in range(len(adatoms)):
            if i == j:
                continue
            if adadj[i,j] and not admol.has_bond(admol.atoms[i],admol.atoms[j]):
                admol.add_bond(Bond(admol.atoms[i],admol.atoms[j],1.0))
    
    #slab
    occ = get_occupied_sites(adslab,sites,nslab,allowed_site_dict=allowed_site_dict)
    target_sites = [site for site in sites if any((oc["position"] == site["position"]).all() for oc in occ)]
    
    #find overall neighboring sites
    if max_dist:
        neighbor_sites = []
        ninds = []
        for i,site in enumerate(sites):
            for target_site in target_sites:
                v,dist = get_distances([site["position"]], [target_site["position"]], cell=adslab.cell, pbc=adslab.pbc)
                if np.linalg.norm(v[:2]) < max_dist:
                    neighbor_sites.append(site)
                    ninds.append(i)
                    break
    else:
        neighbor_sites = sites[:]
        ninds = list(range(len(sites)))
        
    atoms = []
    
    for nsite in neighbor_sites:
        atoms.append(Atom(element="X", lone_pairs=0, site=nsite["site"], morphology=nsite["morphology"]))
    
    mol = Molecule(atoms=atoms,multiplicity=1)
    
    
    for i,nind in enumerate(ninds):
        adjinds = site_adjacency[nind]
        for adjind in adjinds:
            if adjind in ninds:
                j = ninds.index(adjind)
                if not mol.has_bond(mol.atoms[i],mol.atoms[j]):
                    mol.add_bond(Bond(mol.atoms[i],mol.atoms[j],1.0))
    
    #merge adsorbate and slab
    fullmol = Molecule(atoms=mol.atoms+admol.atoms)
    fullmol.multiplicity = 1
    
    for oc in occ:
        adind = oc["bonding_index"] - nslab + len(neighbor_sites)
        nind = [ninds[i] for i,nsite in enumerate(neighbor_sites) if (nsite["position"]==oc["position"]).all()][0]
        site_index = ninds.index(nind)
        fullmol.add_bond(Bond(fullmol.atoms[site_index],fullmol.atoms[adind],0))
    
    return fullmol,neighbor_sites,ninds

def fix_bond_orders(mol,allow_failure=False,keep_binding_vdW_bonds=False,keep_vdW_surface_bonds=False):
    atom_order = ["C","Si","N","P","O","S","F","Cl","Br","I","Li","H"]#["H","Li","I","Br","Cl","F","S","O","P","N","Si","C"]#["C","Si","N","P","O","S","F","Cl","Br","I","Li","H"]
    finished = False
    cleanup_surface_bonds = not (keep_vdW_surface_bonds or keep_binding_vdW_bonds)
    atoms_to_fix = [a for a in mol.atoms if not a.is_surface_site()]
    while len(atoms_to_fix) > 0:
        atoms_to_remove = []
        atoms_modified = False
        
        for a in atoms_to_fix:
            boo = fix_atom_only_required(mol,a,allow_failure=allow_failure,cleanup_surface_bonds=cleanup_surface_bonds)
            if boo:
                atoms_modified = True
                atoms_to_remove.append(a)
                
        for a in atoms_to_remove:
            atoms_to_fix.remove(a)
        
        if not atoms_modified: 
            atoms_modified = False
            a_to_remove = None
            for target in atom_order:
                for a in atoms_to_fix:
                    if a.symbol == target:
                        boo = fix_atom(mol,a,allow_failure=allow_failure,cleanup_surface_bonds=cleanup_surface_bonds)
                        if boo:
                            atoms_modified = True
                            a_to_remove = a
                            break
                if atoms_modified:
                    break
            
            if a_to_remove is not None:
                atoms_to_fix.remove(a_to_remove)     
    
    if keep_vdW_surface_bonds:
        vdW_bonds = []
        for bd in mol.get_all_edges():
            if bd.order == 0:
                if not bd.atom1.is_surface_site() and not bd.atom2.is_surface_site():
                    vdW_bonds.append(bd)
        for bd in vdW_bonds:
            mol.remove_bond(bd)
            
    elif keep_binding_vdW_bonds:
        mtest = mol.copy(deep=True)
        
        vdW_bonds = []
        for bd in mtest.get_all_edges():
            if bd.order == 0:
                vdW_bonds.append(bd)
        for bd in vdW_bonds:
            mtest.remove_bond(bd)
            
        split_structs,atom_mapping = split_adsorbed_structures(mtest,clear_site_info=True,atom_mapping=True)
        
        gas_cluster_inds = []
        for sstruct in split_structs:
            if not any(a.is_surface_site() for a in sstruct.atoms): #nominal gas phase construct
                gas_cluster_inds.extend([atom_mapping[a] for a in sstruct.atoms])
        
        bd_to_remove = []
        for bd in mol.get_all_edges():
            if bd.order == 0:
                if (bd.atom1.is_surface_site() and mol.atoms.index(bd.atom2) in gas_cluster_inds) or (bd.atom2.is_surface_site() and mol.atoms.index(bd.atom1) in gas_cluster_inds):
                    pass
                else:
                    bd_to_remove.append(bd)
        
        for bd in bd_to_remove:
            mol.remove_bond(bd)
    
    return None

def get_octet_deviation(atom):
    if atom.symbol in ["Li","H"]:
        return 2 - (atom.lone_pairs*2 + 2*sum(x.order for x in atom.bonds.values() if x.order >= 0.5))
    else:
        return 8 - (atom.lone_pairs*2 + 2*sum(x.order for x in atom.bonds.values() if x.order >= 0.5))
    

def choose_bond_to_fix(symbols,octets,orders,bonded_to_surface):
    atom_order = [["X"],["C","Si"],["N","P"],["O","S"]]
    priority = []
    for i in range(len(symbols)):
        sym = symbols[i]
        if (sym != "X" and octets[i] <= 0) or orders[i] == "R":
            priority.append(0)
        else:
            for j,atoms in enumerate(atom_order):
                if sym in atoms:
                    if not bonded_to_surface[i]:
                        priority.append(j+11)
                    else:
                        priority.append(j+1)
    return np.argmax(priority),np.max(priority)

class TooManyElectronsException(Exception):
    pass

class FailedFixBondsException(Exception):
    pass 

def fix_atom_only_required(mol,atom,allow_failure=False,cleanup_surface_bonds=True):
    """
    Only increment bonds for which there is no other way to achieve octet
    """
    fixed = False
    if atom.is_bonded_to_surface(): #can always pull electrons from surface
        return False
    
    delta = get_octet_deviation(atom)
    
    if delta < 0: #too many electrons
        raise TooManyElectronsException("Cannot solve problem of too many electrons not counting surface bonds and all ad bonds are 1: {}".format(mol.to_adjacency_list()))
    elif delta > 0: #too few electrons
        atoms = [k for k,v in atom.bonds.items()] #none of these will be sites
        octets = [get_octet_deviation(k) for k in atoms]
        if len([oct for oct in octets if oct > 0]) != 1 and sum(octets) > delta: #if there is more than enough electrons and multiple ways to distribute them exit
            return False
        
        symbols = [k.symbol for k in atoms]
        
        orders = [v.get_order_str() for k,v in atom.bonds.items()]
        bonded_to_surface = [a.is_bonded_to_surface() for a in atoms]

        while delta > 0:
            ind,val = choose_bond_to_fix(symbols,octets,orders,bonded_to_surface)
            fixed = True
            if val == 0:
                if allow_failure:
                    break
                else:
                    logging.error(mol.to_adjacency_list())
                    logging.error(mol.atoms.index(atom))
                    raise FailedFixBondsException
            bd = atom.bonds[atoms[ind]]
            bd.increment_order()
            delta -= 2
            octets[ind] -= 2
    
    else:
        fixed = True #we're happy with this 
        
    #at end clean up improper surface bonds
    if cleanup_surface_bonds:
        to_remove = []
        for k,v in atom.bonds.items():
            if k.symbol == 'X' and v.order == 0:    
                to_remove.append(v)
        
        for v in to_remove:
            mol.remove_bond(v)
    
    return fixed
            
def fix_atom(mol,atom,allow_failure=False,cleanup_surface_bonds=True):
    
    fixed = False
    delta = get_octet_deviation(atom)
    
    if delta < 0: #too many electrons
        raise TooManyElectronsException("Cannot solve problem of too many electrons not counting surface bonds and all ad bonds are 1: {}".format(mol.to_adjacency_list()))
    elif delta > 0: #too few electrons
        atoms = [k for k,v in atom.bonds.items()]
        symbols = [k.symbol for k in atoms]
        octets = [get_octet_deviation(k) for k in atoms]
        orders = [v.get_order_str() for k,v in atom.bonds.items()]
        bonded_to_surface = [a.is_bonded_to_surface() for a in atoms]
        while delta > 0:
            ind,val = choose_bond_to_fix(symbols,octets,orders,bonded_to_surface)
            fixed = True
            if val == 0:
                if allow_failure:
                    break
                else:
                    raise FailedFixBondsException
            bd = atom.bonds[atoms[ind]]
            bd.increment_order()
            delta -= 2
            octets[ind] -= 2
    else:
        fixed = True
        
    #at end clean up improper surface bonds
    if cleanup_surface_bonds:
        to_remove = []
        for k,v in atom.bonds.items():
            if k.symbol == 'X' and v.order == 0:    
                to_remove.append(v)
        
        for v in to_remove:
            mol.remove_bond(v)
    
    return fixed

def generate_adsorbate_2D(atoms, sites, site_adjacency, nslab, max_dist=3.0, cut_off_num=None, allowed_structure_site_structures=None,
                          keep_binding_vdW_bonds=False, keep_vdW_surface_bonds=False):
    admol,neighbor_sites,ninds = generate_adsorbate_molecule(atoms, sites, site_adjacency, nslab, max_dist=max_dist)

    if cut_off_num:
        bds_to_remove = []
        for i in range(len(admol.atoms)-cut_off_num,len(admol.atoms)):         
            for a,b in admol.atoms[i].edges.items():
                if not a.is_surface_site() and (a.is_bonded_to_surface() or admol.atoms.index(a) < len(admol.atoms)-cut_off_num):
                    if b not in bds_to_remove:
                        bds_to_remove.append(b)
        for b in bds_to_remove:
            admol.remove_bond(b)
    
    fix_bond_orders(admol,keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
    
    if allowed_structure_site_structures: #we are going to analyze the initial occupational analysis and update it based on expectations
        allowed_site_dict = dict()
        slabless = remove_slab(admol)
        for site_structs in allowed_structure_site_structures:
            struct = generate_without_site_info(site_structs[0])
            grp_struct = struct.to_group()
            mappings = slabless.find_subgraph_isomorphisms(grp_struct,save_order=True)
            considered_sites = []
            for mapping in mappings:
                atouts = [at for at in mapping.keys() if at.is_surface_site()]
                if set(atouts) in considered_sites:
                    continue
                else:
                    considered_sites.append(set(atouts))
                
                subgraph,inds = pluck_subgraph(slabless,atouts[0])
                for site_struct in site_structs:
                    if subgraph.is_isomorphic(site_struct,save_order=True):
                        break
                else:
                    for atout in atouts:
                        adatom = [a for a in atout.bonds.keys() if not a.is_surface_site()][0]
                        ind = slabless.atoms.index(adatom) - len([a for a in slabless.atoms if a.is_surface_site()])
                        struct_ind = [grp_struct.atoms.index(a) for aout,a in mapping.items() if aout==atout][0]
                        sitetype = [(site_struct.atoms[struct_ind].site,site_struct.atoms[struct_ind].morphology) for site_struct in site_structs]
                        if ind+nslab in allowed_site_dict.keys():
                            allowed_site_dict[ind+nslab].extend(sitetype)
                        else:
                            allowed_site_dict[ind+nslab] = sitetype

        admol,neighbor_sites,ninds = generate_adsorbate_molecule(atoms, sites, site_adjacency, nslab, max_dist=max_dist, allowed_site_dict=allowed_site_dict)

        if cut_off_num:
            bds_to_remove = []
            for i in range(len(admol.atoms)-cut_off_num,len(admol.atoms)):        
                for a,b in admol.atoms[i].edges.items():
                    if not a.is_surface_site() and (a.is_bonded_to_surface() or admol.atoms.index(a) < len(admol.atoms)-cut_off_num):
                        if b not in bds_to_remove:
                            bds_to_remove.append(b)
            for b in bds_to_remove:
                admol.remove_bond(b)
            
        fix_bond_orders(admol,keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
    
    admol.update_multiplicity()
    admol.update_atomtypes()
    admol.update_connectivity_values()
    admol.identify_ring_membership()
    
    return admol,neighbor_sites,ninds

def generate_TS_2D(atoms, info_path,  metal, facet, sites, site_adjacency, nslab, imag_freq_path=None,
                     max_dist=3.0, cut_off_num=None, allowed_structure_site_structures=None,
                     site_bond_cutoff=3.0,keep_binding_vdW_bonds=False,keep_vdW_surface_bonds=False,reaction_adsorbate_bond_cutoff=2.3):

    admol,neighbor_sites,ninds = generate_adsorbate_molecule(atoms, sites, site_adjacency, 
                                                             nslab, max_dist=max_dist)

    if cut_off_num:
        bds_to_remove = []
        for i in range(len(admol.atoms)-cut_off_num,len(admol.atoms)):
            for a,b in admol.atoms[i].edges.items():
                if not a.is_surface_site() and (a.is_bonded_to_surface() or admol.atoms.index(a) < len(admol.atoms)-cut_off_num):
                    if b not in bds_to_remove:
                        bds_to_remove.append(b)
        for b in bds_to_remove:
            admol.remove_bond(b)

    with open(info_path) as f:
        info = json.load(f)
    
    occ = get_occupied_sites(atoms,sites,nslab,site_bond_cutoff=site_bond_cutoff)
    
    template_mol_map = [{int(k):v for k,v in x.items()}  for x in info["template_mol_map"]]
    molecule_to_atom_maps = [{int(k):v for k,v in x.items()}  for x in info["molecule_to_atom_maps"]]
    broken_bonds,formed_bonds = get_broken_formed_bonds(Molecule().from_adjacency_list(info["reactants"]),
                                                        Molecule().from_adjacency_list(info["products"]))
    rbonds = broken_bonds | formed_bonds
    if info["forward"]:
        template = Molecule().from_adjacency_list(info["reactants"])
    else:
        template = Molecule().from_adjacency_list(info["products"])
    
    for bd in rbonds:
        inds2D = []
        inds3D = []
        for label in bd:
            a = template.get_labeled_atoms(label)[0]
            aind = template.atoms.index(a)
            aseind = get_ase_index(aind,template_mol_map,molecule_to_atom_maps,nslab,info["ads_sizes"])
            if aseind:
                inds3D.append(aseind)
                inds2D.append(aseind - nslab + len(neighbor_sites))

        if len(inds2D) == 1:
            i = inds2D[0]
            for batom in admol.atoms[i].bonds.keys(): #try to find a surface bond
                if batom.is_surface_site():
                    inds2D.append(admol.atoms.index(batom))
                    break
            else: #didn't find surface bond, need to identify the site
                pos = None
                for site in occ:
                    if site['bonding_index'] == i - len(neighbor_sites) + nslab:
                        pos = site["position"]
                        break
                else:
                    raise SiteOccupationException("couldn't find right site bond")
                for j,s in enumerate(neighbor_sites):
                    if (s["position"] == pos).all():
                        inds2D.append(j)
                        break
                else:
                    raise IndexError("could not find matching site")

        if admol.has_bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]]):
            b = admol.get_bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]])
            if b.get_order_str() != "R":
                b.set_order_str("R")
            else: 
                b.set_order_str("S") #this ensures the the split_ts leaves this bond connected 
        else:
            if len(inds3D) == 2:
                v,dist = get_distances(atoms.positions[inds3D[0]],atoms.positions[inds3D[1]],cell=atoms.cell,pbc=atoms.pbc)
                if dist < reaction_adsorbate_bond_cutoff:
                    admol.add_bond(Bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]],"R"))
            else:
                admol.add_bond(Bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]],"R"))
            
    fix_bond_orders(admol,allow_failure=True,keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)

    
    if allowed_structure_site_structures: #we are going to analyze the initial occupational analysis and update it based on expectations
        allowed_site_dicts = []
        restricted_inds = set()
        rs = split_ts_to_reactants(admol) #get reactants/products
        for r in rs:
            allowed_site_dict = dict()
            slabless = remove_slab(r) #take the individual component
            for site_structs in allowed_structure_site_structures:
                struct = generate_without_site_info(site_structs[0])
                grp_struct = struct.to_group() #known stable adsorbates
                mappings = slabless.find_subgraph_isomorphisms(grp_struct,save_order=True) #try to find mappings to known stable structures 
                for mapping in mappings: #go through each mapping
                    atouts = [at for at in mapping.keys() if at.is_surface_site()]
                    subgraph,inds = pluck_subgraph(slabless,atouts[0]) #extract the matching subgraph
                    for site_struct in site_structs: #go through the known stable structures
                        if subgraph.is_isomorphic(site_struct,save_order=True):
                            break
                    else:
                        
                        for atout in atouts:
                            adatom = [a for a in atout.bonds.keys() if not a.is_surface_site()][0]
                            ind = slabless.atoms.index(adatom) - len([a for a in slabless.atoms if a.is_surface_site()])
                            struct_ind = [grp_struct.atoms.index(a) for aout,a in mapping.items() if aout==atout][0]
                            assert site_structs[0].atoms[struct_ind].is_surface_site()
                            sitetype = [(site_struct.atoms[struct_ind].site,site_struct.atoms[struct_ind].morphology) for site_struct in site_structs]
                            if ind+nslab in allowed_site_dict.keys():
                                allowed_site_dict[ind+nslab].extend(sitetype)
                            else:
                                allowed_site_dict[ind+nslab] = sitetype

            allowed_site_dicts.append(allowed_site_dict)
            restricted_inds |= set(allowed_site_dict.keys())
            
        allowed_site_dict = dict()
        for ind in restricted_inds:
            for d in allowed_site_dicts:
                if ind in d.keys():
                    if ind not in allowed_site_dict.keys():
                        allowed_site_dict[ind] = set(d[ind])
                    else:
                        allowed_site_dict[ind] &= set(d[ind])

        allowed_site_dict = {k: list(v) for k,v in allowed_site_dict.items()}
    else:
        allowed_site_dict = dict()

    admol,neighbor_sites,ninds = generate_adsorbate_molecule(atoms, sites, site_adjacency, 
                                                             nslab, max_dist=max_dist, allowed_site_dict=allowed_site_dict) 

    if cut_off_num:
        bds_to_remove = []
        for i in range(len(admol.atoms)-cut_off_num,len(admol.atoms)):  
            for a,b in admol.atoms[i].edges.items():
                if not a.is_surface_site() and (a.is_bonded_to_surface() or admol.atoms.index(a) < len(admol.atoms)-cut_off_num):
                    if b not in bds_to_remove:
                        bds_to_remove.append(b)
        for b in bds_to_remove:
            admol.remove_bond(b)

    for bd in rbonds:
        inds2D = []
        inds3D = []
        for label in bd:
            a = template.get_labeled_atoms(label)[0]
            aind = template.atoms.index(a)
            aseind = get_ase_index(aind,template_mol_map,molecule_to_atom_maps,nslab,info["ads_sizes"])
            if aseind:
                inds2D.append(aseind - nslab + len(neighbor_sites))
                inds3D.append(aseind)

        if len(inds2D) == 1:
            i = inds2D[0]
            for batom in admol.atoms[i].bonds.keys(): #try to find a surface bond
                if batom.is_surface_site():
                    inds2D.append(admol.atoms.index(batom))
                    break
            else: #didn't find surface bond, need to identify the site
                pos = None
                for site in occ:
                    if site['bonding_index'] == i - len(neighbor_sites) + nslab:
                        pos = site["position"]
                        break
                else:
                    raise ValueError("didn't find occupied site")
                for j,s in enumerate(neighbor_sites):
                    if (s["position"] == pos).all():
                        inds2D.append(j)
                        break
                else:
                    raise IndexError("could not find matching site")

        if admol.has_bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]]):
            b = admol.get_bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]])
            if b.get_order_str() != "R":
                b.set_order_str("R")
            else: #diffusion on surface results in two R bonds to different sites
                if imag_freq_path is None:
                    logging.warning("Could not resolve diffusion type R-bonds due to lack of imaginary frequency info")
                    continue
                if admol.atoms[inds2D[0]].is_surface_site():
                    site_atom_center = admol.atoms[inds2D[0]]
                    Ratom = admol.atoms[inds2D[1]]
                    if allowed_structure_site_structures:
                        valid_sites = allowed_site_dict[inds2D[1] - len(neighbor_sites) + nslab]
                else:
                    site_atom_center = admol.atoms[inds2D[1]]
                    Ratom = admol.atoms[inds2D[0]]
                    if allowed_structure_site_structures:
                        valid_sites = allowed_site_dict[inds2D[0] - len(neighbor_sites) + nslab]
                site_center_ind = admol.atoms.index(site_atom_center)
                
                #get imaginary frequency motion
                tr_ts = Trajectory(imag_freq_path)
                v_ts,_ = get_distances(tr_ts[15].positions[admol.atoms.index(Ratom) - len(neighbor_sites) + nslab], tr_ts[16].positions[admol.atoms.index(Ratom) - len(neighbor_sites) + nslab], cell=atoms.cell, pbc=atoms.pbc)
                v_ts = v_ts[0,0,:]
                v_ts /= np.linalg.norm(v_ts)
                #position of atom
                target_pos = atoms.positions[admol.atoms.index(Ratom) - len(neighbor_sites) + nslab]
                site_pair = None
                best_metric = None
                iters = 1
                for i,site1 in enumerate(neighbor_sites):
                    pos1 = site1["position"]
                    site1_id = (site1["site"],site1["morphology"])
                    for j in range(i):
                        site2 = neighbor_sites[j]
                        if i == j:
                            continue
                        site2_id = (site2["site"],site2["morphology"])
                        pos2 = site2["position"]
                        v,dist = get_distances([pos1],[pos2],cell=atoms.cell,pbc=atoms.pbc)
                        dist = dist[0][0]
                        v = v[0,0,:]
                        v /= np.linalg.norm(v)
                        motion_alignment = abs(np.dot(v_ts,v))
                        v1t,dist1t = get_distances([pos1],[target_pos],cell=atoms.cell,pbc=atoms.pbc)
                        dist1t = dist1t[0][0]
                        v1t = v1t[0,0,:]
                        v2t,dist2t = get_distances([pos2],[target_pos],cell=atoms.cell,pbc=atoms.pbc)
                        v2t = v2t[0,0,:]
                        dist2t = dist2t[0][0]
                        halfwayness = np.linalg.norm(v1t+v2t)/(dist2t+dist1t)
                        dist_site = max(dist1t,dist2t)
                        if not np.isnan(motion_alignment) and motion_alignment > 0.95 and dist < 3.0 and dist_site < 2.0 and (not allowed_structure_site_structures or (site1_id in valid_sites and site2_id in valid_sites)):
                            iters += 1
                            metric = 1.0 / (halfwayness*dist_site)
                            if site_pair is None:
                                site_pair = [i,j]
                                best_metric = metric
                            elif metric > best_metric:
                                site_pair = [i,j]
                                best_metric = metric
                if site_pair is None:
                    raise ValueError("Imaginary frequency doesn't mean minimal constraints for proper TS motion")
                admol.remove_bond(b)
                admol.add_bond(Bond(admol.atoms[site_pair[0]],Ratom,"R"))
                admol.add_bond(Bond(admol.atoms[site_pair[1]],Ratom,"R")) 
        else:
            if len(inds3D) == 2:
                v,dist = get_distances(atoms.positions[inds3D[0]],atoms.positions[inds3D[1]],cell=atoms.cell,pbc=atoms.pbc)
                if dist < reaction_adsorbate_bond_cutoff:
                    admol.add_bond(Bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]],"R"))
            else:
                admol.add_bond(Bond(admol.atoms[inds2D[0]],admol.atoms[inds2D[1]],"R"))

    fix_bond_orders(admol,allow_failure=True,keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds) #Reaction bonds prevent proper octet completion
    
    #remove surface bonds that abused for octet completion in reactions
    for atom in admol.atoms:
        surfbds = [bd for at,bd in atom.bonds.items() if at.is_surface_site() and bd.get_order_str() != 'R']
        if len(surfbds) == 1:
            Nrxnbd = len([bd for at,bd in atom.bonds.items() if bd.get_order_str() == 'R' and not at.is_surface_site()])
            if Nrxnbd >= 2 and abs(Nrxnbd/2 - surfbds[0].order) < 1e-3:
                admol.remove_edge(surfbds[0])
        
    admol.update_multiplicity()
    admol.update_atomtypes()
    admol.update_connectivity_values()
    admol.identify_ring_membership()
    
    for i in range(len(neighbor_sites)):
        assert neighbor_sites[i]["site"] == admol.atoms[i].site
        assert neighbor_sites[i]["morphology"] == admol.atoms[i].morphology
    return admol,neighbor_sites,ninds

def tagsites(atoms,sites):
    aview = deepcopy(atoms)
    anames = ['He','Ne','Ar','Kr','Xe','Rn']
    for i,site in enumerate(sites):
        add_adsorbate_to_site(aview,Atoms(anames[i], [(0, 0, 0)]), 0, sites[i], height=1.0)
    return aview

def split_ts_to_reactants(ts2d,tagatoms=False,keep_binding_vdW_bonds=False,keep_vdW_surface_bonds=False):
    rs = []
    rbondnum = 0
    for bd in ts2d.get_all_edges():
        if bd.is_reaction_bond():
            rbondnum += 1
    
    combs = list(itertools.product([0,1],repeat=rbondnum))

    for comb in combs:
        r = deepcopy(ts2d)
        iters = 0
        for i,bd in enumerate(r.get_all_edges()):
            if bd.is_reaction_bond():
                if tagatoms:
                    if not bd.atom1.is_surface_site() and bd.atom1.is_bonded_to_surface():
                        bd.atom1.label = "*"
                    if not bd.atom2.is_surface_site() and bd.atom2.is_bonded_to_surface():
                        bd.atom2.label = "*"
                    
                if comb[iters] == 0:
                    r.remove_bond(bd)
                else:
                    bd.set_order_str('S')
                iters += 1
            else:
                bd.set_order_str('S')
        try:
            fix_bond_orders(r,keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
            r.update(sort_atoms=False)
            r.update_connectivity_values()
            r.identify_ring_membership()
            rs.append(r)
        except (TooManyElectronsException,ValueError,FailedFixBondsException):
            pass
    
    return rs
      
def generate_allowed_structure_site_structures(adsorbate_dir,sites,site_adjacency,nslab,max_dist=3.0,cut_off_num=None):
    allowed_structure_site_structures = []
    for ad in os.listdir(adsorbate_dir):
        if not os.path.isdir(os.path.join(adsorbate_dir,ad)):
            continue
        with open(os.path.join(adsorbate_dir,ad,"info.json"),'r') as f:
            info = json.load(f)
            target_mol = Molecule().from_adjacency_list(info["adjlist"])
            atom_to_molecule_surface_atom_map = {int(k): int(v) for k,v in info["gratom_to_molecule_surface_atom_map"].items()}
        if not target_mol.contains_surface_site():
            continue
        geoms = get_adsorbate_geometries(os.path.join(adsorbate_dir,ad),target_mol,sites,atom_to_molecule_surface_atom_map,nslab)
        mols = []
        for geom in geoms:
            try:
                admol,neighbor_sites,ninds = generate_adsorbate_2D(geom, sites, site_adjacency, nslab, max_dist=max_dist, cut_off_num=cut_off_num)
            except (FailedFixBondsException,TooManyElectronsException,ValueError):
                continue
            m = remove_slab(admol)
            if not generate_without_site_info(m).is_isomorphic(target_mol,save_order=True): #geom didn't optimize to target
                continue
            for mol in mols:
                if mol.is_isomorphic(m,save_order=True):
                    break
            else:
                m.update_atomtypes()
                m.update_connectivity_values()
                m.identify_ring_membership()
                mols.append(m)
        if mols:
            allowed_structure_site_structures.append(mols)
        
    return allowed_structure_site_structures

def get_best_adsorbate_geometries(adsorbate_path,aseinds,siteinfo,sites,site_adjacency,imag_freq_max=150.0):
    """
    load the adsorbates geometries find the best matching unique optimized
    adsorbate structures for each species
    siteinfo = [("ontop","terrace"),("edge","terrace")]
    aseinds = [37,38]
    """
    info_path = os.path.join(adsorbate_path,"info.json")
    with open(info_path,"r") as f:
        info = json.load(f)
    nslab = info["nslab"]
    atom_to_molecule_surface_atom_map = {int(k):int(v) for k,v in info["gratom_to_molecule_surface_atom_map"].items()}
    mol = Molecule().from_adjacency_list(info["adjlist"])
    prefixes = os.listdir(adsorbate_path)
    if len(prefixes) == 2: #includes info.json
        return read(os.path.join(adsorbate_path,"0","0.xyz")),os.path.join(adsorbate_path,"0","0.xyz")
    geoms = []
    bestxyz = None
    best = None
    best_fingerprint = None
    best_score = None
    best_energy = None
    target_fingerprint = [d for x in siteinfo for d in x]
    for prefix in prefixes:
        if prefix == "info.json":
            continue
        path = os.path.join(adsorbate_path,prefix,prefix+".xyz")
        freq_path = os.path.join(adsorbate_path,prefix,"vib.json_vib.json")
        if os.path.exists(path) and os.path.exists(freq_path):
            with open(freq_path,"r") as f:
                freq_dict = json.load(f)
            freq = np.complex128(freq_dict["frequencies"][0])
            if (np.isreal(freq) or freq.imag < imag_freq_max):
                geoms.append(path)
                
    xyzs = geoms
    
    adsorbates = []
    for xyz in xyzs:
        geo = read(xyz)
        occ = get_occupied_sites(geo,sites,nslab)
        required_surface_inds = set([ind+nslab for ind in atom_to_molecule_surface_atom_map.keys()])
        found_surface_inds = set([site["bonding_index"] for site in occ])
        if len(occ) >= len(mol.get_adatoms()) and required_surface_inds.issubset(found_surface_inds):
            if best is None:
                best = geo
                bestxyz = xyz
                best_energy = geo.get_potential_energy()
                assert len(siteinfo) <= len(occ)
                for slist in itertools.permutations(occ,r=len(siteinfo)):
                    sinfo = [(site["site"],site["morphology"]) for site in slist]
                    fingerprint = [d for x in sinfo for d in x]
                    if best_fingerprint is None:
                        best_fingerprint = fingerprint
                        best_score = np.equal(np.array(best_fingerprint),np.array(target_fingerprint)).sum()
                    else:
                        score = np.equal(np.array(fingerprint),np.array(target_fingerprint)).sum()
                        if score > best_score:
                            best_fingerprint = fingerprint
                            best_score = score
                                  
            else:
                for slist in itertools.permutations(occ,r=len(siteinfo)):
                    sinfo = [(site["site"],site["morphology"]) for site in slist]
                    fingerprint = [d for x in sinfo for d in x]
                    score = np.equal(np.array(fingerprint),np.array(target_fingerprint)).sum()
                    if score > best_score or score == best_score and geo.get_potential_energy() < best_energy:
                        best = geo
                        bestxyz = xyz
                        best_energy = geo.get_potential_energy()
                        best_fingerprint = fingerprint
                        best_score = score
    
    return best,bestxyz

def get_best_reaction_adsorbate_geometries(admol,admol_neighbors,nslab2D,adsorbates_path,info,sites,
                                           site_adjacency,imag_freq_max=150.0,
                                           assume_reactant_product_templates_same_order=False):

    assert assume_reactant_product_templates_same_order #otherwise tricky to get formed bonds
    
    #get reverse template map
    if info["forward"]:
        template = Molecule().from_adjacency_list(info["reactants"])
        rev_template = Molecule().from_adjacency_list(info["products"])
    else:
        template = Molecule().from_adjacency_list(info["products"])
        rev_template = Molecule().from_adjacency_list(info["reactants"])
    
    broken_bonds,formed_bonds = get_broken_formed_bonds(template,rev_template)
    
    rev_mols = []
    for n in info["reverse_names"]:
        molinfo_path = os.path.join(adsorbates_path,n,"info.json")
        with open(molinfo_path,"r") as f:
            molinfo = json.load(f)
        mol = Molecule().from_adjacency_list(molinfo["adjlist"])
        rev_mols.append(mol)
    
    
    rev_ads_sizes = [ads_size(m) for m in rev_mols]
    molecule_to_atom_rev_maps = []
    for m in rev_mols:
        ads,mol_to_atoms_map = get_adsorbate(mol)
        molecule_to_atom_rev_maps.append(mol_to_atoms_map)
    molecule_to_atom_rev_maps_invert = [{int(v):int(k) for k,v in x.items()} for x in molecule_to_atom_rev_maps]
    
    template_rev_mol_map = get_template_mol_map(rev_template,rev_mols)
    
    template_rev_mol_map = get_template_mol_map(rev_template,rev_mols)
    template_rev_mol_map_invert = [{int(v):int(k) for k,v in x.items()} for x in template_rev_mol_map]
    template_mol_map = [{int(k):int(v) for k,v in x.items()} for x in info["template_mol_map"]]
    template_mol_map_invert = [{int(v):int(k) for k,v in x.items()} for x in info["template_mol_map"]]
    molecule_to_atom_maps = [{int(k):int(v) for k,v in x.items()} for x in info["molecule_to_atom_maps"]]
    molecule_to_atom_maps_invert = [{int(v):int(k) for k,v in x.items()} for x in info["molecule_to_atom_maps"]]
    ads_sizes = info["ads_sizes"]
    nslab = info["nslab"]
    mols = [Molecule().from_adjacency_list(x) for x in info["mols"]]
    
    #map adsorbed atoms on admol to templates
    adatoms = np.unique(np.array([a for a in admol.get_adatoms() if not a.is_surface_site()])).tolist()
    adinds = [admol.atoms.index(adatom) - nslab2D for adatom in adatoms] #aseinds
    template_adinds = [ase_to_template_index(a,template_mol_map_invert,molecule_to_atom_maps_invert,
                                             ads_sizes) for a in adinds]
    forward_geoms = []
    for i,ad in enumerate(info["species_names"]):
        tempinds = [k for k in template_adinds if k in template_mol_map[i].keys()] 
        aseinds = [get_ase_index(k,template_mol_map,molecule_to_atom_maps,info["nslab"],ads_sizes) for k in tempinds]
        siteinfo = []
        for j,a in enumerate(adatoms):
            for bd in admol.get_bonds(a).values():
                if bd.atom1.is_surface_site():
                    ind = admol.atoms.index(bd.atom1)
                    indad = admol.atoms.index(bd.atom2)
                    break
                elif bd.atom2.is_surface_site():
                    ind = admol.atoms.index(bd.atom2)
                    indad = admol.atoms.index(bd.atom1)
                    break
            indtmp = ase_to_template_index(indad-nslab2D,template_mol_map_invert, 
                                           molecule_to_atom_maps_invert, ads_sizes)
            molind,mind = get_mol_index(indtmp,template_mol_map)
            
            if molind == i and mols[i].atoms[mind].is_bonded_to_surface():
                site = admol_neighbors[ind]
                siteinfo.append((site["site"],site["morphology"]))
        
        best = get_best_adsorbate_geometries(os.path.join(adsorbates_path,ad),aseinds,siteinfo,sites,site_adjacency,
                                             imag_freq_max=imag_freq_max)[0]
        forward_geoms.append(best)
        
    reverse_geoms = []  
    for j,ad in enumerate(info["reverse_names"]):
        tempinds = [k for k in template_adinds if k in template_rev_mol_map[j].keys()] 
        aseinds = [get_ase_index(k,template_mol_map,molecule_to_atom_maps,info["nslab"],ads_sizes) for k in tempinds]
        siteinfo = []
        for i,a in enumerate(adatoms):
            for bd in admol.get_bonds(a).values():
                if bd.atom1.is_surface_site():
                    ind = admol.atoms.index(bd.atom1)
                    indad = admol.atoms.index(bd.atom2)
                    break
                elif bd.atom2.is_surface_site():
                    ind = admol.atoms.index(bd.atom2)
                    indad = admol.atoms.index(bd.atom1)
                    break
            #assuming rev and forward template indices are the same
            indtmp = ase_to_template_index(indad-nslab2D,template_mol_map_invert, 
                                           molecule_to_atom_maps_invert, ads_sizes)

            molind,mind = get_mol_index(indtmp,template_rev_mol_map)
            if molind == j and rev_mols[j].atoms[mind].is_bonded_to_surface():
                site = admol_neighbors[ind]
                siteinfo.append((site["site"],site["morphology"]))

        best = get_best_adsorbate_geometries(os.path.join(adsorbates_path,ad),aseinds,siteinfo,sites,site_adjacency,
                                             imag_freq_max=imag_freq_max)[0]
        reverse_geoms.append(best)
    
    return forward_geoms,reverse_geoms

def ase_to_template_index(aseind, template_mol_map_invert, molecule_to_atom_maps_invert, ads_sizes, nslab=None, ):
    if nslab:
        aseind = aseind - nslab
        
    #go to molind
    n = 0
    for i,d in enumerate(molecule_to_atom_maps_invert):
        if aseind > n + len(d) - 1:
            n += ads_sizes[i]
            continue
        else:
            molnum = i
            molind = molecule_to_atom_maps_invert[molnum][aseind-n]
            break
    else:
        raise ValueError
    
    return template_mol_map_invert[molnum][molind]

def get_bond_factors(ts_path,adsorbates_path,metal,facet,sites,site_adjacency,max_dist=3.0,imag_freq_max=150.0):
    
    info_path = os.path.join(os.path.split(os.path.split(ts_path)[0])[0],"info.json")
    with open(info_path,"r") as f:
        info = json.load(f)
    
    template_mol_map = [{int(k):v for k,v in x.items()}  for x in info["template_mol_map"]]
    molecule_to_atom_maps = [{int(k):v for k,v in x.items()}  for x in info["molecule_to_atom_maps"]]
    broken_bonds,formed_bonds = get_broken_formed_bonds(Molecule().from_adjacency_list(info["reactants"]),
                                                        Molecule().from_adjacency_list(info["products"]))
    rbonds = broken_bonds | formed_bonds
    nslab = info["nslab"]
    
    atms = read(ts_path)
    
    admol,neighbor_sites,ninds = generate_TS_2D(atms, info_path, metal, facet, sites, site_adjacency, 
                                                nslab, max_dist=max_dist)
        
    occ = get_occupied_sites(atms,sites,nslab)
    occ_bd_lengths = {site["bonding_index"]:site['bond_length'] for site in occ}
    
    reactants,products = get_best_reaction_adsorbate_geometries(admol,neighbor_sites,len([a for a in admol.atoms if a.is_surface_site()]),
                                                adsorbates_path,info,sites,site_adjacency,
                                                                imag_freq_max=imag_freq_max,
                                               assume_reactant_product_templates_same_order=True)

    if info["forward"]:
        template = Molecule().from_adjacency_list(info["reactants"])
        rev_template = Molecule().from_adjacency_list(info["products"])
    else:
        template = Molecule().from_adjacency_list(info["products"])
        rev_template = Molecule().from_adjacency_list(info["reactants"])

    rev_mols = []
    molecule_to_atom_rev_maps = []
    for n in info["reverse_names"]:
        molinfo_path = os.path.join(adsorbates_path,n,"info.json")
        with open(molinfo_path,"r") as f:
            molinfo = json.load(f)
        mol = Molecule().from_adjacency_list(molinfo["adjlist"])
        rev_mols.append(mol)
        molecule_to_atom_rev_maps.append({int(v):int(k) for k,v in molinfo["atom_to_molecule_atom_map"].items()})

    template_rev_mol_map = get_template_mol_map(rev_template,rev_mols)
    rev_ads_sizes = [ads_size(mol) for mol in rev_mols]

    template_mol_map_invert = [{int(v):int(k) for k,v in x.items()} for x in info["template_mol_map"]]
    molecule_to_atom_maps_invert = [{int(v):int(k) for k,v in x.items()} for x in info["molecule_to_atom_maps"]]
    ads_sizes = info["ads_sizes"]
    mols = [Molecule().from_adjacency_list(x) for x in info["mols"]]
    
    adjlist_to_length = dict()
    adjlist_to_well_length = dict()
    
    for bd in rbonds:
        aseinds = []
        inds2D = []
            
        for label in bd:
            a = template.get_labeled_atoms(label)[0]
            aind = template.atoms.index(a)
            aseind = get_ase_index(aind,template_mol_map,molecule_to_atom_maps,nslab,info["ads_sizes"])
            if aseind:
                aseinds.append(aseind)
                inds2D.append(aseind - nslab + len(neighbor_sites))

        if len(inds2D) == 1:
            i = inds2D[0]
            for batom in admol.atoms[i].bonds.keys(): #try to find a surface bond
                if batom.is_surface_site():
                    inds2D.append(admol.atoms.index(batom))
                    break
            else: #didn't find surface bond, need to identify the site
                pos = None
                for site in occ:
                    if site['bonding_index'] == i - len(neighbor_sites) + nslab:
                        pos = site["position"]
                        break
                else:
                    raise SiteOccupationException(admol.to_adjacency_list())
                for j,s in enumerate(neighbor_sites):
                    if (s["position"] == pos).all():
                        inds2D.append(j)
                        break
        
        m = admol.copy(deep=True)
        for i in inds2D:
            m.atoms[i].label = "*"
        
        templateinds = [ase_to_template_index(aind, template_mol_map_invert, molecule_to_atom_maps_invert, ads_sizes, nslab) for aind in aseinds]
        if len(templateinds) == 2:
            forward = template.has_bond(template.atoms[templateinds[0]],template.atoms[templateinds[1]])
        else:
            forward = template.atoms[templateinds[0]].is_bonded_to_surface()

        if len(aseinds) == 2:
            L = atms.get_distance(aseinds[0],aseinds[1],mic=True)
            if forward:
                molind = get_mol_index(templateinds[0],template_mol_map)[0]
                aind1 = get_ase_index(templateinds[0],template_mol_map,molecule_to_atom_maps,nslab,ads_sizes)
                aind2 = get_ase_index(templateinds[1],template_mol_map,molecule_to_atom_maps,nslab,ads_sizes)
                if mols[molind].contains_surface_site():
                    Lwell = reactants[molind].get_distance(aind1,aind2,mic=True)
                else:
                    Lwell = reactants[molind].get_distance(aind1-nslab,aind2-nslab,mic=True)
            else:
                molind,mind = get_mol_index(templateinds[0],template_rev_mol_map)
                aind1 = get_ase_index(templateinds[0],template_rev_mol_map,molecule_to_atom_rev_maps,nslab,rev_ads_sizes)
                aind2 = get_ase_index(templateinds[1],template_rev_mol_map,molecule_to_atom_rev_maps,nslab,rev_ads_sizes)                
                if rev_mols[molind].contains_surface_site():
                    Lwell = products[molind].get_distance(aind1,aind2,mic=True)
                else:
                    Lwell = products[molind].get_distance(aind1-nslab,aind2-nslab,mic=True)

        elif len(aseinds) == 1:
            L = occ_bd_lengths[aseinds[0]]
            if forward:
                molind,mind = get_mol_index(templateinds[0],template_mol_map)
                aind1 = molecule_to_atom_maps[molind][mind]+nslab
                mocc = get_occupied_sites(reactants[molind],sites,nslab)
                mocc_bd_lengths = {site["bonding_index"]:site['bond_length'] for site in mocc}
                Lwell = mocc_bd_lengths[aind1]
            else:
                molind,mind = get_mol_index(templateinds[0],template_rev_mol_map)
                aind1 = molecule_to_atom_maps[molind][mind]+nslab
                mocc = get_occupied_sites(products[molind],sites,nslab)
                mocc_bd_lengths = {site["bonding_index"]:site['bond_length'] for site in mocc}
                Lwell = mocc_bd_lengths[aind1]
                
        if Lwell > 2.0:
            assert False
        adjlist_to_length[m.to_adjacency_list()] = L
        adjlist_to_well_length[m.to_adjacency_list()] = Lwell
    
    adjlist_to_bond_factor = dict()
    for k in adjlist_to_length.keys():
        adjlist_to_bond_factor[k] = adjlist_to_length[k]/adjlist_to_well_length[k]
    
    return adjlist_to_bond_factor,adjlist_to_length,adjlist_to_well_length

def get_unique_adsorbate_geometries(adsorbate_path,mol,sites,site_adjacency,atom_to_molecule_surface_atom_map,
                                    nslab,imag_freq_max=150.0,return_xyzs=False):
    """
    load the adsorbates associated with the reaction and find the unique optimized
    adsorbate structures for each species
    returns a dictionary mapping each adsorbate name to a list of ase.Atoms objects
    """
    prefixes = os.listdir(adsorbate_path)
    geoms = []
    for prefix in prefixes:
        if prefix == "info.json":
            continue
        path = os.path.join(adsorbate_path,prefix,prefix+".xyz")
        freq_path = os.path.join(adsorbate_path,prefix,"vib.json_vib.json")
        if os.path.exists(path) and os.path.exists(freq_path):
            with open(freq_path,"r") as f:
                freq_dict = json.load(f)
            freq = np.complex128(freq_dict["frequencies"][0])
            if (np.isreal(freq) or freq.imag < imag_freq_max):
                geoms.append(path)
    
    ase_atoms = [read(geom) for geom in geoms]
    mols = [generate_adsorbate_2D(geom, sites, site_adjacency, nslab, max_dist=np.inf)[0] for geom in ase_atoms]
    filtered_mols = []
    filtered_geoms = []
    filtered_xyzs = []
    filtered_energies = []
    for j,m in enumerate(mols):
        for i,fm in enumerate(filtered_mols):
            if fm.is_isomorphic(m,save_order=True):
                if filtered_energies[i] > ase_atoms[j].get_potential_energy():
                    filtered_mols[i] = m 
                    filtered_geoms[i] = ase_atoms[j]
                    filtered_energies[i] = ase_atoms[j].get_potential_energy()
                    filtered_xyzs[i] = geoms[j]
        else:
            filtered_mols.append(m)
            filtered_geoms.append(ase_atoms[j])
            filtered_energies.append(ase_atoms[j].get_potential_energy())
            filtered_xyzs.append(geoms[j])
            
    adsorbates = []
    xyzs_out = []
    for j,geo in enumerate(filtered_geoms):
        occ = get_occupied_sites(geo,sites,nslab)
        required_surface_inds = set([ind+nslab for ind in atom_to_molecule_surface_atom_map.keys()])
        found_surface_inds = set([site["bonding_index"] for site in occ])
        if len(occ) >= len(mol.get_adatoms()) and required_surface_inds.issubset(found_surface_inds):
            adsorbates.append(geo)
            xyzs_out.append(filtered_xyzs[j])
    
    if not return_xyzs:
        return adsorbates
    else:
        return adsorbates,xyzs_out

def get_adsorbate_geometries(adsorbate_path,mol,sites,atom_to_molecule_surface_atom_map,
                                    nslab,imag_freq_max=150.0):
    """
    load the adsorbates associated with the reaction and find the unique optimized
    adsorbate structures for each species
    returns a dictionary mapping each adsorbate name to a list of ase.Atoms objects
    """
    prefixes = os.listdir(adsorbate_path)
    geoms = []
    for prefix in prefixes:
        if prefix == "info.json":
            continue
        path = os.path.join(adsorbate_path,prefix,prefix+".xyz")
        freq_path = os.path.join(adsorbate_path,prefix,"vib.json_vib.json")
        if os.path.exists(path) and os.path.exists(freq_path):
            with open(freq_path,"r") as f:
                freq_dict = json.load(f)
            freq = np.complex128(freq_dict["frequencies"][0])
            if (np.isreal(freq) or freq.imag < imag_freq_max):
                geoms.append(path)
                
    xyzs = get_unique_sym(geoms)
    adsorbates = []
    for xyz in xyzs:
        geo = read(xyz)
        occ = get_occupied_sites(geo,sites,nslab)
        required_surface_inds = set([ind+nslab for ind in atom_to_molecule_surface_atom_map.keys()])
        found_surface_inds = set([site["bonding_index"] for site in occ])
        if len(occ) >= len(mol.get_adatoms()) and required_surface_inds.issubset(found_surface_inds):
            adsorbates.append(geo)

    return adsorbates

def get_lowest_adsorbate_energies(adsorbates_path,sidt_finetuned_to_dft=None):
    """
    load the adsorbates geometries find the lowest energy correct structure and the 2D representation
    """
    ad_energy_dict = dict()
    for ad in os.listdir(adsorbates_path):
        path = os.path.join(adsorbates_path,ad)
        if not os.path.isdir(path):
            continue
        with open(os.path.join(path,"info.json"),"r") as f:
            info = json.load(f)
            mol = Molecule().from_adjacency_list(info["adjlist"])
        Es = get_adsorbate_energies(path,sidt_finetuned_to_dft=sidt_finetuned_to_dft)[0]
        ad_energy_dict[mol] = np.inf
        for E in Es.values():
            if E < ad_energy_dict[mol]:
                ad_energy_dict[mol] = E
        
    return ad_energy_dict

def extract_pair_graph(atoms,sites,site_adjacency,nslab,max_dist,cut_off_num=None,allowed_structure_site_structures=None,
                       is_ts=False,info_path=None,metal=None,facet=None,imag_freq_path=None):
    if is_ts:
        admol,neighbor_sites,ninds = generate_TS_2D(atoms, info_path, metal, facet, sites, site_adjacency, nslab, imag_freq_path=imag_freq_path,
                        max_dist=max_dist, cut_off_num=cut_off_num, allowed_structure_site_structures=allowed_structure_site_structures,
                        )
    else:
        admol,neighbor_sites,ninds = generate_adsorbate_2D(atoms, sites, site_adjacency, nslab, 
                                                       max_dist=max_dist,cut_off_num=cut_off_num,allowed_structure_site_structures=allowed_structure_site_structures)
    return reduce_graph_to_pairs(admol)

def get_adsorbate_energies(ad_path,atom_corrections=None,include_zpe=True,sidt_finetuned_to_dft=None):
    """
    get ZPE corrected adsorbate energies
    """
    if sidt_finetuned_to_dft:
        metal = "Pt" #specify the metal
        facet = "fcc111" #specify the facet
        repeats = (3,3,4) #specify 
        slab = read(os.path.join(os.path.split(os.path.split(ad_path)[0])[0],"slab.xyz"))
        nslab = len(slab)

        #Site Information
        cas = SlabAdsorptionSites(slab, facet,allow_6fold=False,composition_effect=False,
                                    label_sites=True,
                                    surrogate_metal=metal)
        sites = cas.get_sites()
        site_adjacency = cas.get_neighbor_site_list()
    dirs = os.listdir(ad_path)
    slab = read(os.path.join(os.path.split(os.path.split(ad_path)[0])[0],"slab.xyz"))
    Eslab = slab.get_potential_energy()
    with open(os.path.join(ad_path,"info.json")) as f:
        info = json.load(f)

    mol = Molecule().from_adjacency_list(info["adjlist"])
    if atom_corrections:
        AEC = 0.0
        for atom in mol.atoms:
            s = str(atom.element)
            if not "X" in s:
                AEC += atom_corrections[s]
    else: #if no corrections don't add a correction
        AEC = 0.0
    
    gasphase = len(info["gratom_to_molecule_surface_atom_map"]) == 0
    spin = (Molecule().from_adjacency_list(info["adjlist"]).multiplicity - 1.0)/2.0
    Es = dict()
    thermos = dict()
    fs = dict()
    for d in dirs:
        if d == "info.json":
            continue
        optdir = os.path.join(ad_path,d,d+".xyz")
        freqdir = os.path.join(ad_path,d,"vib.json_vib.json")
        if not (os.path.exists(optdir) and os.path.exists(freqdir)):
            continue
        sp = read(optdir)
        if sidt_finetuned_to_dft:
            if mol.contains_surface_site():
                keep_binding_vdW_bonds = False
                keep_vdW_surface_bonds = False
                for bd in mol.get_all_edges():
                    if bd.order == 0:
                        if bd.atom1.is_surface_site() or bd.atom2.is_surface_site():
                            keep_binding_vdW_bonds = True
                            m = mol.copy(deep=True)
                            b = m.get_bond(m.atoms[mol.atoms.index(bd.atom1)],m.atoms[mol.atoms.index(bd.atom2)])
                            m.remove_bond(b)
                            out = m.split()
                            if len(out) == 1: #vdW bond is not only thing connecting adsorbate to surface
                                keep_vdW_surface_bonds = True
                try:
                    admol,_,_ = generate_adsorbate_2D(sp, sites, site_adjacency, nslab, max_dist=np.inf, cut_off_num=None,
                            keep_binding_vdW_bonds=keep_binding_vdW_bonds, keep_vdW_surface_bonds=keep_vdW_surface_bonds)
                except (SiteOccupationException,TooManyElectronsException,FailedFixBondsException,ValueError) as e:
                    admol = None
                    
                if admol:
                    dE = sidt_finetuned_to_dft.evaluate(admol)/96485.0 
                else:
                    dE = 0.0
            else:
                dE = sidt_finetuned_to_dft.evaluate(mol)/96485.0 
        else:
            dE = 0.0
        
        E = sp.get_potential_energy() + dE
        if gasphase:
            vibdata = get_vibdata(optdir,freqdir,0)
        else:
            vibdata = get_vibdata(optdir,freqdir,len(slab))

        freqs = vibdata.get_frequencies().tolist()
        fs[d] = freqs

        ZPE = vibdata.get_zero_point_energy()

        if not gasphase:

            if include_zpe:
                Es[d] = E + ZPE - Eslab - AEC
            else:
                Es[d] = E - Eslab - AEC
            thermos[d] = HarmonicThermo(np.array([x for x in np.real(vibdata.get_energies()) if x > 0.0]),potentialenergy=E-Eslab-AEC)
        else:
            if len(sp) == 1:
                geometry = 'monatomic'
            elif any([ I < 1.0e-3 for I in sp.get_moments_of_inertia()]):
                geometry = "linear"
            else:
                geometry = "nonlinear"

            if include_zpe:
                Es[d] = E + ZPE - AEC
            else:
                Es[d] = E - AEC

            thermos[d] = IdealGasThermo(np.real(vibdata.get_energies()),geometry,
                                        potentialenergy=E - AEC,atoms=sp,symmetrynumber=1,
                                        natoms=len(sp),spin=spin)

    return Es,thermos,fs

def get_metal_nearest_neighbor_distance(atoms):
    """
    the nearest neighbor distance between metal atoms in atoms (the median over the metal atoms of the minimum image
    distance to their nearest metal neighbor, so adatoms, vacancies and steps do not shift it), None without at least two
    metal atoms
    """
    metals = [i for i in range(len(atoms)) if atoms[i].symbol not in nonmetal_symbols]
    if len(metals) < 2:
        return None
    pos = atoms.positions[metals]
    vecs,_ = find_mic((pos[None,:,:]-pos[:,None,:]).reshape(-1,3),atoms.cell,atoms.pbc)
    dist = np.linalg.norm(vecs,axis=1).reshape(len(metals),len(metals))
    np.fill_diagonal(dist,np.inf)
    return float(np.median(dist.min(axis=1)))

def get_metal_distances(atoms):
    """minimum image distances between every pair of metal atoms in atoms (the upper triangle, unsorted)"""
    metals = [i for i in range(len(atoms)) if atoms[i].symbol not in nonmetal_symbols]
    pos = atoms.positions[metals]
    vecs,_ = find_mic((pos[None,:,:]-pos[:,None,:]).reshape(-1,3),atoms.cell,atoms.pbc)
    dist = np.linalg.norm(vecs,axis=1).reshape(len(metals),len(metals))
    return dist[np.triu_indices(len(metals),k=1)]

def get_colored_vibration_cutoff(structures,window=(1.05,1.5),min_gap=0.03,warn_gap=0.1):
    """
    the default colored finite difference cutoff (Angstrom) for a structure or list of structures (ex: a run's input
    slabs): the middle of the largest gap in their metal-metal distances, in units of each structure's metal nearest
    neighbor distance (get_metal_nearest_neighbor_distance), between window[0] and window[1] times it, times the median
    nearest neighbor distance; for pure fcc and hcp metals this is about 1.21 (keeping the first neighbor shell), for bcc
    about 1.39 (keeping the first two shells, which are close), and in alloys it follows the actual gap between the
    shells, which size mismatch and local relaxation can narrow
    raises a ValueError if the structures have no metal atoms or the largest gap is narrower than min_gap (in units of
    the nearest neighbor distance), then the shells are not clearly separated and a cutoff should be given, and logs a
    warning if it is narrower than warn_gap (ex: strongly size mismatched alloys), when structures relaxing differently
    could have pairs on the other side of the cutoff
    """
    structures = [structures] if isinstance(structures,Atoms) else list(structures)
    nns = []
    ratios = []
    for atoms in structures:
        nn = get_metal_nearest_neighbor_distance(atoms)
        if nn is None:
            continue
        nns.append(nn)
        ratios.extend(get_metal_distances(atoms)/nn)
    if len(nns) == 0:
        raise ValueError("the colored vibration cutoff needs metal atoms to set it from their neighbor shells, give a cutoff")
    ratios = np.sort(np.array(ratios))
    best = None
    for lo,hi in zip(ratios[:-1],ratios[1:]):
        mid = 0.5*(lo+hi)
        if window[0] <= mid <= window[1] and (best is None or hi-lo > best[1]-best[0]):
            best = (lo,hi)
    if best is None or best[1]-best[0] < min_gap:
        raise ValueError("the metal neighbor shells are not clearly separated between {} and {} times the nearest neighbor distance "
                         "(largest gap {:.3f}), give a colored vibration cutoff".format(window[0],window[1],0.0 if best is None else best[1]-best[0]))
    if best[1]-best[0] < warn_gap:
        logging.warning("the metal neighbor shells are only {:.3f} times the nearest neighbor distance apart around the colored vibration "
                        "cutoff, structures relaxing differently could have pairs on the other side of it, consider checking the cutoff "
                        "or giving one".format(best[1]-best[0]))
    return float(0.5*(best[0]+best[1])*np.median(nns))

def get_colored_vibration_groups(atoms,indices,cutoff):
    """
    groups of the vibrating atoms that colored finite differences displace together (a Curtis-Powell-Reid style
    distance-2 coloring of the graph connecting vibrating atoms within cutoff, minimum image): every vibrating atom is
    within cutoff of at most one atom of each group, so the force changes from displacing a whole group give the Hessian
    columns of every atom in it, couplings beyond cutoff are neglected
    atoms: ase Atoms object, indices: indices of the vibrating atoms (ex: the free atoms)
    returns the list of groups (lists of positions in indices) and the boolean matrix of vibrating atoms within cutoff of
    each other (including themselves)
    """
    pos = atoms.positions[indices]
    vecs,_ = find_mic((pos[None,:,:]-pos[:,None,:]).reshape(-1,3),atoms.cell,atoms.pbc)
    neighbors = np.linalg.norm(vecs,axis=1).reshape(len(indices),len(indices)) <= cutoff
    conflicts = (neighbors.astype(int) @ neighbors.astype(int)) > 0 #share a neighbor (or are neighbors)
    colors = -np.ones(len(indices),dtype=int)
    for i in np.argsort(-neighbors.sum(axis=1),kind="stable"): #greedy, most connected atoms first
        used = set(colors[conflicts[i]])
        c = 0
        while c in used:
            c += 1
        colors[i] = c
    return [[int(i) for i in np.where(colors == c)[0]] for c in range(colors.max()+1)],neighbors

def get_colored_displacements(atoms,indices,groups,delta=0.01):
    """
    the displaced structures of colored finite differences: for each group (get_colored_vibration_groups), Cartesian
    direction and sign every atom of the group is moved by +/-delta
    returns a list of ((group number, direction, sign), displaced ase Atoms object)
    """
    out = []
    for g,group in enumerate(groups):
        for d in range(3):
            for sign in (1,-1):
                a = atoms.copy()
                a.positions[[indices[i] for i in group],d] += sign*delta
                out.append(((g,d,sign),a))
    return out

def assemble_colored_hessian(forces,indices,groups,neighbors,delta=0.01):
    """
    the Hessian (eV/A^2, 3n x 3n over the vibrating atoms, symmetrized) from the forces of the colored finite
    difference displacements: forces maps (group number, direction, sign) to the forces (N x 3, every atom) of that
    displaced structure (see get_colored_displacements), the central difference of each group's displacement gives, for
    each vibrating atom, its coupling to the one group atom within cutoff of it (couplings beyond cutoff are zero)
    """
    n = len(indices)
    H = np.zeros((3*n,3*n))
    for g,group in enumerate(groups):
        for d in range(3):
            col = -(np.asarray(forces[(g,d,1)])[indices]-np.asarray(forces[(g,d,-1)])[indices]).reshape(-1)/(2*delta)
            for j in range(n):
                displaced = [i for i in group if neighbors[j,i]]
                if displaced:
                    H[3*j:3*j+3,3*displaced[0]+d] = col[3*j:3*j+3]
    return 0.5*(H+H.T)

def get_vibdata(dopt,dvib,nslab,gas_phase=False):
    xyz = read(dopt)
    if not gas_phase:
        inds = range(nslab,len(xyz))
    else:
        inds = range(0,len(xyz))
    with open(dvib,'r') as f:
        out = json.load(f)
    sh = (len(inds),3,len(inds),3)
    H = np.asarray(out["hessian"])
    if H.shape != sh:
        H = H.reshape(sh)
    vib = VibrationsData(xyz,H,inds)
    return vib

def add_coadsorbate_3D(geo,site,ad,coads,site_stable_parameters,
                        atom_to_molecule_surface_atom_map,infocoad,coad_occ_dict,coad_height_map,coad2D,
                       metal,facet,sites,site_adjacency,nslab):
    if (site["site"],site["morphology"]) not in site_stable_parameters:
        return None
    for i,coad in enumerate(coads):
        #occ = get_occupied_sites(coad,sites,nslab)
        occ = coad_occ_dict[i]
        occsite = None
        for s in occ:
            if (s['bonding_index'] - nslab) in atom_to_molecule_surface_atom_map.keys():
                occsite = s
                break
        else:
            raise ValueError
        if occsite["site"] == site["site"] and occsite["morphology"] == site["morphology"]:
            #assert len(mol2D.get_all_labeled_atoms()) == 0, mol2D.to_adjacency_list()
            surf_ind = list(atom_to_molecule_surface_atom_map.keys())[0]
            h = coad_height_map[i]
            add_adsorbate_to_site(geo, coad[nslab:], surf_ind, site, height=h)
            return geo,coad2D
    else:
        return None,None

def add_coadsorbate_2D(mol2D,site,coad2D,slab,neighbor_sites_2D,site_2D_inds):
    if site_2D_inds:
        ind2D = site_2D_inds[0]
    else:
        return None
    siteatom = mol2D.atoms[ind2D]
    assert siteatom.site == site["site"]
    for a in siteatom.edges.keys():
        if not a.is_surface_site():
            return None
    if list(coad2D.get_surface_sites()[0].bonds.values())[0].is_van_der_waals():
        c = coad2D.copy(deep=True)
        c.clear_labeled_atoms()
        bd = list(c.get_surface_sites()[0].bonds.values())[0]
        if bd.atom1.is_surface_site():
            bd.atom2.label = "*0"
            c.remove_atom(bd.atom1)
        else:
            bd.atom1.label = "*0"
            c.remove_atom(bd.atom2)
    else:
        c = coad2D.get_desorbed_molecules()[0]
    mol2D = mol2D.merge(c)
    ldict = mol2D.get_all_labeled_atoms()
    label = list(ldict.keys())[0]
    catom = list(ldict.values())[0]
    catom.label = ''
    if label == "*0":
        bd = Bond(siteatom,catom,order='vdW')
    elif label == "*1":
        bd = Bond(siteatom,catom,order=1)
        catom.radical_electrons -= 1
    elif label == "*2":
        bd = Bond(siteatom,catom,order=2)
        if catom.radical_electrons >= 2:
            catom.radical_electrons -= 2
        else:
            catom.lone_pairs -= 1
    elif label == "*3":
        bd = Bond(siteatom,catom,order=3)
        if catom.radical_electrons >= 3:
            catom.radical_electrons -= 3
        elif catom.radical_electrons == 1:
            catom.radical_electrons = 0
            catom.lone_pairs -= 1
        elif catom.radical_electrons == 2:
            catom.radical_electrons = 1
            catom.lone_pairs -= 1
    elif label == "*4":
        bd = Bond(siteatom,catom,order=4)
        if catom.radical_electrons >= 4:
            catom.radical_electrons -= 4
        elif catom.radical_electrons == 1:
            catom.lone_pairs -= 2
        elif catom.radical_electrons == 2:
            catom.radical_electrons = 0
            catom.lone_pairs -= 1
        elif catom.radical_electrons == 3:
            catom.radical_electrons = 1
            catom.lone_pairs -= 1
    else:
        raise ValueError
    mol2D.add_bond(bd)
    mol2D.multiplicity = mol2D.get_radical_count() + 1
    mol2D.update_atomtypes()
    mol2D.update_connectivity_values()
    mol2D.identify_ring_membership()
    return mol2D

def mol_to_atoms(admol,slab,sites,metal,partial_atoms=None,partial_admol=None):
    """Generate a 3D initial guess for a given 2D admol configuration

    Args:
        admol (_type_): 2D representation of the configuration
        slab (_type_): 3D Atoms object for the slab
        sites (_type_): list of sites
        metal (_type_): metal of the slab
        partial_atoms (_type_, optional): a 3D Atoms object representing part of the target configuraitons. Defaults to None.
        partial_admol (_type_, optional): 2D representation of the partial_atoms Atoms object. Defaults to None.

    Raises:
        ValueError: _description_
        ValueError: _description_

    Returns:
        _type_: Atoms object corresponding to the admol 2D configuration
    """
    if partial_atoms and partial_admol:
        atoms = deepcopy(partial_atoms)
        gpartial_admol = partial_admol.to_group()
        admol_atom_order = admol.atoms[:]
        gpartial_admol_order = gpartial_admol.atoms[:]
        initial_map = dict()
        for i,a in enumerate(admol.atoms):
            if a.is_surface_site():
                assert a.site == gpartial_admol.atoms[i].site[0]
                initial_map[a] = gpartial_admol.atoms[i]
        try:
            subisos = admol.find_subgraph_isomorphisms(gpartial_admol,initial_map=initial_map,save_order=True)
        except ValueError:
            subisos = admol.find_subgraph_isomorphisms(gpartial_admol,initial_map=initial_map)
            admol.atoms = admol_atom_order
            gpartial_admol.atoms = gpartial_admol_order
        if len(subisos) == 0:
            raise ValueError("partial_admol is not subgraph isomorphic to admol: {0}, {1}".format(gpartial_admol.to_adjacency_list(),admol.to_adjacency_list()))
        subiso = subisos[0]
        atoms_in_partial = [a for a in subiso.keys() if not a.is_surface_site()]
        split_structs,adsorbed_atom_dict = split_adsorbed_structures(admol,clear_site_info=False,adsorption_info=True,atoms_to_skip=atoms_in_partial)
    elif partial_atoms is None and partial_admol is None:
        atoms = deepcopy(slab)
        split_structs,adsorbed_atom_dict = split_adsorbed_structures(admol,clear_site_info=False,adsorption_info=True)
    else:
        raise ValueError("Must include both partial_atoms, partial_admol to start from partial")
    
    for st in split_structs:
        if len(st.atoms) == 0:
            continue
        ad,mol_to_atoms_map = get_adsorbate(st)
        
        if len(st.atoms) > 2: #not atomic adsorbate
            rot_vec = np.array([0.0,0.0,0.0])
            for atst in st.atoms:
                if atst.is_bonded_to_surface():
                    adatom_molind = st.atoms.index(atst)
                    for bdat in atst.bonds.keys():
                        if not bdat.is_surface_site():
                            rot_vec += ad.positions[mol_to_atoms_map[st.atoms.index(bdat)]] - ad.positions[mol_to_atoms_map[adatom_molind]]
            rot_vec /= np.linalg.norm(rot_vec)
            ad.rotate(rot_vec,[0.0,0.0,1.0]) #rotate bonds toward the +z-axis
        else:
            adatom_molind = st.atoms.index([a for a in st.atoms if not a.is_surface_site()][0])

        atom_surf_inds = []
        ad_sites = []
        for a,sind in adsorbed_atom_dict.items():
            if a in st.atoms:
                assert sites[sind]["site"] == a.site, (admol.to_adjacency_list(),partial_admol.to_adjacency_list())
                atom_surf_inds.append(mol_to_atoms_map[adatom_molind])
                ad_sites.append(sites[sind])

        atoms,_,_ = place_adsorbate_covdep(ad,atoms,atom_surf_inds,ad_sites,metal)

    return atoms

def get_best_adsorbate_xyz(adsorbate_path,sites,site_adjacency,nslab,allowed_structure_site_structures,keep_binding_vdW_bonds,keep_vdW_surface_bonds):
    """
    load the adsorbates associated with the reaction and find the unique optimized
    adsorbate structures for each species
    returns a dictionary mapping each adsorbate name to a list of ase.Atoms objects
    """
    with open(os.path.join(adsorbate_path,"info.json"),"r") as f:
        info = json.load(f)
        
    mol = Molecule().from_adjacency_list(info["adjlist"])
    
    adsorbate = None
    min_energy = np.inf
    Es,_,freq = get_adsorbate_energies(adsorbate_path)
    for prefix in Es.keys():
        xyz = os.path.join(adsorbate_path,prefix,prefix+".xyz")
        strind = os.path.split(xyz)[1].split(".")[0]
        if strind not in Es.keys():
            continue
        geo = read(xyz)
        try:
            admol,_,_ = generate_adsorbate_2D(geo, sites, site_adjacency, nslab, max_dist=np.inf, allowed_structure_site_structures=allowed_structure_site_structures,
                                                keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
        except (SiteOccupationException,TooManyElectronsException,ValueError,FailedFixBondsException) as e:
            continue
        molp = split_adsorbed_structures(admol,clear_site_info=True)[0]
        if molp.is_isomorphic(mol,save_order=True) and Es[strind] < min_energy: #if matches target and is lower in energy
            adsorbate = xyz
            min_energy = Es[strind]

    return adsorbate

def validate_TS_configs(path,sites,site_adjacency,nslab,irc_concern_len=8):
    """analyze all TSs run for a given TS target in a Pynta run to determine validity

    Args:
        path (_type_): path to the overall TS target directory
        sites (_type_): list of all sites
        site_adjacency (_type_): site adjacency information
        nslab (_type_): number of atoms in the slab
        irc_concern_len (int, optional): length below which IRCs are considered short. Defaults to 8.

    Returns:
        dictionary mapping each TS guess index to overall validity assessment, dictionary mapping each TS guess index to the analysis information used to decide that
    """
    valid_dict = dict()
    valid_info = dict()
    for p in os.listdir(path):
        if not os.path.isdir(os.path.join(path,p)):
            continue
        if os.path.exists(os.path.join(path,p,"vib.json_vib.json")):
            valid,vinfo = validate_TS(os.path.join(path,p,"opt.xyz"),sites,site_adjacency,nslab,irc_concern_len=irc_concern_len)
            valid_dict[p] = valid
            valid_info[p] = vinfo
    return valid_dict,valid_info
            
def validate_TS(ts_path,sites,site_adjacency,nslab,irc_path1=None,irc_path2=None,info_path=None,adsorbate_dir=None,imag_freq_path=None,irc_concern_len=8):
    """Assess the validity of a transition state. Combines information from the TS geometry, imaginary frequency and if available the IRCs. 
    

    Args:
        ts_path (_type_): path to the TS optimized geometry file
        sites (_type_): list of all sites
        site_adjacency (_type_): site adjacency information
        nslab (_type_): number of atoms in the slab
        irc_path1 (_type_): path to the first IRC trajectory file
        irc_path2 (_type_): path to the second IRC trajectory file
        info_path (_type_, optional): path to the TS info.json file. Defaults to None.
        adsorbate_dir (_type_, optional): adsorbates directory corresponding to this TS. Defaults to None.
        imag_freq_path (_type_, optional): path to the imaginary frequency trajectory file. Defaults to None.
        irc_concern_len (int, optional): length below which IRCs are considered short. Defaults to 8.

    Returns:
        Overall assessment of TS validity (bool), detailed assessment criteria information (dict)
    """
    if adsorbate_dir is None:
        adsorbate_dir = os.path.join(os.path.split(os.path.split(os.path.split(ts_path)[0])[0])[0],"Adsorbates")
    
    if irc_path1 is None and os.path.exists(os.path.join(os.path.split(ts_path)[0],"irc_forward.traj")) and os.path.exists(os.path.join(os.path.split(ts_path)[0],"irc_reverse.traj")):
        irc_path1 = os.path.join(os.path.split(ts_path)[0],"irc_forward.traj")
        irc_path2 = os.path.join(os.path.split(ts_path)[0],"irc_reverse.traj")
    
    if info_path is None:
        info_path = os.path.join(os.path.split(os.path.split(ts_path)[0])[0],"info.json")
        
    if imag_freq_path is None:
        imag_freq_path = os.path.join(os.path.split(ts_path)[0],"vib.0.traj")
    
    with open(info_path,'r') as f:
        info = json.load(f)
    
    reactants = Molecule().from_adjacency_list(info["reactants"])
    products = Molecule().from_adjacency_list(info["products"])
    
    rclear = reactants.copy(deep=True)
    pclear = products.copy(deep=True)
    rclear.clear_labeled_atoms()
    pclear.clear_labeled_atoms()
    is_diffusion = rclear.is_isomorphic(pclear,save_order=True)
    
    vdW_surface_bonds = False
    binding_vdW_bonds = False
    for mol in [reactants,products]:
        for bd in mol.get_all_edges():
            if bd.order == 0:
                if bd.atom1.is_surface_site() or bd.atom2.is_surface_site():
                    binding_vdW_bonds = True
                    m = mol.copy(deep=True)
                    b = m.get_bond(m.atoms[mol.atoms.index(bd.atom1)],m.atoms[mol.atoms.index(bd.atom2)])
                    m.remove_bond(b)
                    out = m.split()
                    if len(out) == 1: #vdW bond is not only thing connecting adsorbate to surface
                        vdW_surface_bonds = True
                        
    ts_val,struct_match,struct_novdW_match,bond_alignment_validation,reaction_bond_alignments,fixed_bond_alignments = validate_TS_geometry(ts_path,reactants,products,sites,site_adjacency,nslab,info_path=info_path,
                         imag_freq_path=imag_freq_path,allowed_structure_site_structures=None,keep_binding_vdW_bonds=binding_vdW_bonds,keep_vdW_surface_bonds=vdW_surface_bonds)
    
    if irc_path1 is not None:
        both_valid,both_valid_novdW,one_endpoint_valid,one_endpoint_valid_novdW,endpoints_match,endpoints_match_novdW,target_endpoints_match,short_irc = validate_TS_ircs(irc_path1,irc_path2,reactants,products,sites,site_adjacency,nslab,
                                                                allowed_structure_site_structures=None,
                        binding_vdW_bonds=binding_vdW_bonds, vdW_surface_bonds=vdW_surface_bonds, irc_concern_len=irc_concern_len)
        
        d = {"TS_direct_Validation": ts_val, "IRC_Validation": both_valid, "IRC_No-vdW_Validation": both_valid_novdW, "One_Endpoint_Valid": one_endpoint_valid, 
                                                    "One_Endpoint_Valid_No-vdW": one_endpoint_valid_novdW,"IRC_Endpoints_Match": endpoints_match,
                                                    "IRC_Endpoints_Match_No-vdW": endpoints_match_novdW,
                                                    "Short_IRC": short_irc, "Struct Validation": struct_match, "Struct No-vdW Validation": struct_novdW_match,
                                                    "Freq Alignment Validation": bond_alignment_validation, "Reaction_Bond_Freq_Alignments": reaction_bond_alignments,
                                                    "Fixed_Bond_Freq_Alignments": fixed_bond_alignments, "is_diffusion": is_diffusion}
        
        if one_endpoint_valid is not None and not is_diffusion:
            return both_valid_novdW or (((one_endpoint_valid_novdW and endpoints_match_novdW) or target_endpoints_match) and ts_val), d
        elif is_diffusion:
            return (ts_val and both_valid_novdW),d
        else:
            return ts_val,d
    else:
        d = {"TS_direct_Validation": ts_val, "IRC_Validation": None, "One_Endpoint_Valid": None,"IRC_Endpoints_Match": None,
                                                    "Short_IRC": None, "Struct Validation": struct_match, "Freq Alignment Validation": bond_alignment_validation, 
                                                    "Reaction_Bond_Freq_Alignments": reaction_bond_alignments,
                                                    "Fixed_Bond_Freq_Alignments": fixed_bond_alignments, "is_diffusion": is_diffusion}
        return ts_val,d

def validate_TS_ircs(irc_path1,irc_path2,reactants,products,sites,site_adjacency,nslab,allowed_structure_site_structures=None,
                     binding_vdW_bonds=False, vdW_surface_bonds=False, irc_concern_len=8, vdW_site_bond_cutoff=2.0):
    """Assess the validity of a transition state based on the intrinsic reaction coordinate calculation (IRC)

    Args:
        irc_path1 (_type_): path to the first IRC trajectory file
        irc_path2 (_type_): path to the second IRC trajectory file
        reactants (_type_): Molecule representation of reactants
        products (_type_): Molecule representation of products
        sites (_type_): list of all sites
        site_adjacency (_type_): site adjacency information
        nslab (_type_): number of atoms in the slab
        allowed_structure_site_structures (_type_, optional): allowed site binding information. Defaults to None.
        binding_vdW_bonds (bool, optional): if the target reactants/products have binding surface vdW bonds. Defaults to False.
        vdW_surface_bonds (bool, optional): if the target reactants/products have vdW surface vdW bonds that are not binding. Defaults to False.
        irc_concern_len (int, optional): length below which IRCs are considered short. Defaults to 8.
        vdW_site_bond_cutoff (float, optional): bond length above which surface vdW bonds to non-ontop sites are removed. Defaults to 2.0.

    Returns:
        overall assessment of TS validity (bool), if at least one IRC endpoint matches reactants/products (bool), if both IRC endpoints are the same (bool), if reactants and products are the same (bool), if the IRC was short (bool)
    """
    tr1 = Trajectory(irc_path1)
    try:
        admol1,neighbor_sites1,ninds1 = generate_adsorbate_2D(tr1[-1], sites, site_adjacency, nslab, max_dist=np.inf, cut_off_num=None, allowed_structure_site_structures=allowed_structure_site_structures,
                            keep_binding_vdW_bonds=True, keep_vdW_surface_bonds=vdW_surface_bonds)
    except (SiteOccupationException,FailedFixBondsException,TooManyElectronsException, ValueError):
        return None,None,None,None,None,None,None,None
    
    vdw_ase_inds = []
    vdw_bds = []
    for bd in admol1.get_all_edges():
        if bd.is_van_der_waals():
            if bd.atom1.is_surface_site() and not bd.atom2.is_surface_site():
                vdw_ase_inds.append(admol1.atoms.index(bd.atom2) - len(neighbor_sites1) + nslab)
                vdw_bds.append(bd)
            elif not bd.atom1.is_surface_site() and bd.atom2.is_surface_site():
                vdw_ase_inds.append(admol1.atoms.index(bd.atom1) - len(neighbor_sites1) + nslab)
                vdw_bds.append(bd)
                
    occs = get_occupied_sites(tr1[-1],sites,nslab)
    
    vdw_bd_to_remove = []
    for i,ind in enumerate(vdw_ase_inds):
        for occ in occs:
            if occ["bonding_index"] == ind:
                if not binding_vdW_bonds and (occ["site"] == "ontop" or occ["bond_length"] > vdW_site_bond_cutoff):
                    vdw_bd_to_remove.append(vdw_bds[i])
    
    for bd in vdw_bd_to_remove:
        admol1.remove_bond(bd)
    
    
    split_structs1 = split_adsorbed_structures(admol1,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                              atom_mapping=False,split_sites_with_multiple_adsorbates=True)
    
    if any(bd.is_van_der_waals() for bd in admol1.get_all_edges()):
        admol1_is_vdW = True
        admol1_novdW = admol1.copy(deep=True)
        bds_to_remove = []
        for bd in admol1_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bds_to_remove.append(bd)
        
        for bd in bds_to_remove:
            admol1_novdW.remove_bond(bd)
        
        split_structs1_novdW = split_adsorbed_structures(admol1_novdW,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                              atom_mapping=False,split_sites_with_multiple_adsorbates=True)
    else:
        admol1_is_vdW = False
        admol1_novdW = admol1 
        split_structs1_novdW = split_structs1
    
    tr2 = Trajectory(irc_path2)
    try:
        admol2,neighbor_sites2,ninds2 = generate_adsorbate_2D(tr2[-1], sites, site_adjacency, nslab, max_dist=np.inf, cut_off_num=None, allowed_structure_site_structures=allowed_structure_site_structures,
                            keep_binding_vdW_bonds=True, keep_vdW_surface_bonds=vdW_surface_bonds)
    except (SiteOccupationException,FailedFixBondsException,TooManyElectronsException, ValueError):
        return False,None,None,None,None,None,None,None
    
    vdw_ase_inds = []
    vdw_bds = []
    for bd in admol2.get_all_edges():
        if bd.is_van_der_waals():
            if bd.atom1.is_surface_site() and not bd.atom2.is_surface_site():
                vdw_ase_inds.append(admol2.atoms.index(bd.atom2) - len(neighbor_sites2) + nslab)
                vdw_bds.append(bd)
            elif not bd.atom1.is_surface_site() and bd.atom2.is_surface_site():
                vdw_ase_inds.append(admol2.atoms.index(bd.atom1) - len(neighbor_sites2) + nslab)
                vdw_bds.append(bd)
                
    occs = get_occupied_sites(tr2[-1],sites,nslab)
    
    vdw_bd_to_remove = []
    for i,ind in enumerate(vdw_ase_inds):
        for occ in occs:
            if occ["bonding_index"] == ind:
                if not binding_vdW_bonds and (occ["site"] == "ontop" or occ["bond_length"] > vdW_site_bond_cutoff):
                    vdw_bd_to_remove.append(vdw_bds[i])
    
    for bd in vdw_bd_to_remove:
        admol2.remove_bond(bd)
        
    split_structs2 = split_adsorbed_structures(admol2,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                              atom_mapping=False,split_sites_with_multiple_adsorbates=True)
    
    if any(bd.is_van_der_waals() for bd in admol2.get_all_edges()):
        admol2_is_vdW = True
        admol2_novdW = admol2.copy(deep=True)
        bds_to_remove = []
        for bd in admol2_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bds_to_remove.append(bd)
        
        for bd in bds_to_remove:
            admol2_novdW.remove_bond(bd)
        
        split_structs2_novdW = split_adsorbed_structures(admol2_novdW,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                              atom_mapping=False,split_sites_with_multiple_adsorbates=True)
    else:
        admol2_is_vdW = False
        admol2_novdW = admol2
        split_structs2_novdW = split_structs2
    
    rs = reactants.split()
    ps = products.split()
    for r in rs+ps:
        r.update_multiplicity()
        r.update_atomtypes()
        r.update_connectivity_values()
        r.identify_ring_membership()
    
    if any(bd.is_van_der_waals() for bd in reactants.get_all_edges()):
        reactants_target_vdw = True
        reactants_novdW = reactants.copy(deep=True)
        bds_to_remove = []
        for bd in reactants_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bds_to_remove.append(bd)
        
        for bd in bds_to_remove:
            reactants_novdW.remove_bond(bd)
        
        rs_novdW = reactants_novdW.split()
        for r in rs_novdW:
            r.update_multiplicity()
            r.update_atomtypes()
            r.update_connectivity_values()
            r.identify_ring_membership()
    else:
        reactants_target_vdw = False 
        reactants_novdW = reactants
        rs_novdW = rs
    
    if any(bd.is_van_der_waals() for bd in products.get_all_edges()):
        products_target_vdw = True
        products_novdW = products.copy(deep=True)
        bds_to_remove = []
        for bd in products_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bds_to_remove.append(bd)
        
        for bd in bds_to_remove:
            products_novdW.remove_bond(bd)
        
        ps_novdW = products_novdW.split()
        for r in ps_novdW:
            r.update_multiplicity()
            r.update_atomtypes()
            r.update_connectivity_values()
            r.identify_ring_membership()
    else:
        products_target_vdw = False 
        products_novdW = products
        ps_novdW = ps
    
        
    reactant_1_mapping = dict()
    reactant_1_match = True
    for i,st in enumerate(split_structs1):
        for j,r in enumerate(rs):
            if j in reactant_1_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                reactant_1_mapping[j] = i
                break 
        else:
            reactant_1_match = False
    
    if reactants_target_vdw or admol1_is_vdW:
        reactant_1_mapping_novdW = dict()
        reactant_1_match_novdW = True
        for i,st in enumerate(split_structs1_novdW):
            for j,r in enumerate(rs_novdW):
                if j in reactant_1_mapping_novdW.keys():
                    continue
                if st.is_isomorphic(r,save_order=True,strict=False):
                    reactant_1_mapping_novdW[j] = i
                    break 
            else:
                reactant_1_match_novdW = False
    else:
        reactant_1_mapping_novdW = reactant_1_mapping
        reactant_1_match_novdW = reactant_1_match
    
    reactant_2_mapping = dict()
    reactant_2_match = True
    for i,st in enumerate(split_structs2):
        for j,r in enumerate(rs):
            if j in reactant_2_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                reactant_2_mapping[j] = i
                break 
        else:
            reactant_2_match = False
    
    if reactants_target_vdw or admol2_is_vdW:
        reactant_2_mapping_novdW = dict()
        reactant_2_match_novdW = True
        for i,st in enumerate(split_structs2_novdW):
            for j,r in enumerate(rs_novdW):
                if j in reactant_2_mapping_novdW.keys():
                    continue
                if st.is_isomorphic(r,save_order=True,strict=False):
                    reactant_2_mapping_novdW[j] = i
                    break 
            else:
                reactant_2_match_novdW = False
    else:
        reactant_2_mapping_novdW = reactant_2_mapping
        reactant_2_match_novdW = reactant_2_match
        
    product_1_mapping = dict()
    product_1_match = True
    for i,st in enumerate(split_structs1):
        for j,r in enumerate(ps):
            if j in product_1_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                product_1_mapping[j] = i
                break 
        else:
            product_1_match = False
    
    if products_target_vdw or admol1_is_vdW:
        product_1_mapping_novdW = dict()
        product_1_match_novdW = True
        for i,st in enumerate(split_structs1_novdW):
            for j,r in enumerate(ps_novdW):
                if j in product_1_mapping_novdW.keys():
                    continue
                if st.is_isomorphic(r,save_order=True,strict=False):
                    product_1_mapping_novdW[j] = i
                    break 
            else:
                product_1_match_novdW = False
    else:
        product_1_mapping_novdW = product_1_mapping
        product_1_match_novdW = product_1_match
        
    product_2_mapping = dict()
    product_2_match = True
    for i,st in enumerate(split_structs2):
        for j,r in enumerate(ps):
            if j in product_2_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                product_2_mapping[j] = i
                break 
        else:
            product_2_match = False
    
    if products_target_vdw or admol2_is_vdW:
        product_2_mapping_novdW = dict()
        product_2_match_novdW = True
        for i,st in enumerate(split_structs2_novdW):
            for j,r in enumerate(ps_novdW):
                if j in product_2_mapping_novdW.keys():
                    continue
                if st.is_isomorphic(r,save_order=True,strict=False):
                    product_2_mapping_novdW[j] = i
                    break 
            else:
                product_2_match_novdW = False
    else:
        product_2_mapping_novdW = product_2_mapping
        product_2_match_novdW = product_2_match
        
    #Check if IRC reactants and products are the same
    endpoints_mapping = dict() 
    endpoints_match = True
    for i,st in enumerate(split_structs1):
        for j,r in enumerate(split_structs2):
            if j in endpoints_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                endpoints_mapping[j] = i
                break 
        else:
            endpoints_match = False
            
    endpoints_mapping_novdW = dict() 
    endpoints_match_novdW = True
    for i,st in enumerate(split_structs1_novdW):
        for j,r in enumerate(split_structs2_novdW):
            if j in endpoints_mapping_novdW.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                endpoints_mapping_novdW[j] = i
                break 
        else:
            endpoints_match_novdW = False
    
    #Check if target reactants and products are the same
    target_endpoints_mapping = dict() 
    target_endpoints_match = True
    for i,st in enumerate(rs):
        for j,r in enumerate(ps):
            if j in target_endpoints_mapping.keys():
                continue
            if st.is_isomorphic(r,save_order=True,strict=False):
                target_endpoints_mapping[j] = i
                break 
        else:
            target_endpoints_match = False
    
    if (reactant_1_match and product_2_match) or (reactant_2_match and product_1_match):
        both_valid = True 
    else:
        both_valid = False
    
    if (reactant_1_match_novdW and product_2_match_novdW) or (reactant_2_match_novdW and product_1_match_novdW):
        both_valid_novdW = True 
    else:
        both_valid_novdW = False
        
    if reactant_1_match or product_2_match or reactant_2_match or product_1_match:
        one_endpoint_valid = True 
    else:
        one_endpoint_valid = False
        
    if reactant_1_match_novdW or product_2_match_novdW or reactant_2_match_novdW or product_1_match_novdW:
        one_endpoint_valid_novdW = True 
    else:
        one_endpoint_valid_novdW = False
    
    if len(tr1) < irc_concern_len or len(tr2) < irc_concern_len:
        short_irc = True
    else:
        short_irc = False
    
    return both_valid,both_valid_novdW,one_endpoint_valid,one_endpoint_valid_novdW,endpoints_match,endpoints_match_novdW,target_endpoints_match,short_irc

def validate_TS_geometry(opt_path,reactants,products,sites,site_adjacency,nslab,info_path=None,
                         imag_freq_path=None,allowed_structure_site_structures=None,keep_binding_vdW_bonds=False,keep_vdW_surface_bonds=False,
                         min_reaction_bond_alignment=0.7,max_fixed_bond_alignment=0.4):
    """Evaluates the validity of a transition state based on its geometry and frequencies
    1) the geometry is converted into graph form and compared with the target transition state graph
    2) the imaginary frequency projection onto covalent bonds is examined to see if covalent bonds are being correctly stretched/not stretched

    Args:
        opt_path (_type_): path to the optimized TS geometry
        reactants (_type_): Molecule representation of reactants
        products (_type_): Molecule representation of products
        sites (_type_): list of all sites
        site_adjacency (_type_): site adjacency information
        nslab (_type_): number of atoms in the slab
        info_path (_type_, optional): path to the TS info.json file. Defaults to None.
        imag_freq_path (_type_, optional): path to the imaginary frequency trajectory file. Defaults to None.
        allowed_structure_site_structures (_type_, optional): allowed site binding information. Defaults to None.
        keep_binding_vdW_bonds (bool, optional): during 3D to 2D keep vdW bonds that are needed to bind to the surface. Defaults to False.
        keep_vdW_surface_bonds (bool, optional): during 3D to 2D keep vdW bonds in general. Defaults to False.
        min_reaction_bond_alignment (float, optional): the minimum allowed bond alignment with imaginary frequency for a covalent bond breaking/forming in the reaction. Defaults to 0.7.
        max_fixed_bond_alignment (float, optional): the maximum allowed bond alignment with imaginary frequency for a covalent bond unchanged in the reaction. Defaults to 0.3.

    Returns:
        overall assessment of validity (bool), if the TS geometry structurally matches the target (bool), list of breaking/forming bond alignments (list), list of fixed bond alignments (list)
    """
    atoms = read(opt_path)
    
    broken_bonds,formed_bonds = get_broken_formed_bonds(reactants,products)
    target_TS_r = reactants.copy(deep=True)
    
    for labels in list(broken_bonds)+list(formed_bonds):
        label1,label2 = list(labels)
        a1 = target_TS_r.get_labeled_atoms(label1)[0]
        a2 = target_TS_r.get_labeled_atoms(label2)[0]
        if target_TS_r.has_bond(a1,a2):
            bd = target_TS_r.get_bond(a1,a2)
            bd.set_order_str('R')
        else:
            bd = Bond(a1,a2,order='R')
            target_TS_r.add_bond(bd)
    
    target_TS_r.clear_labeled_atoms()
    
    target_split_r = target_TS_r.split()
    
    for st in target_split_r:
        st.update_multiplicity()
        st.update_atomtypes()
        st.update_connectivity_values()
        st.identify_ring_membership()
    
    if any(bd.is_van_der_waals() for bd in target_TS_r.get_all_edges()):
        vdW_in_target_r = True
        target_TS_r_novdW = target_TS_r.copy(deep=True)
        
        bd_to_remove = []
        for bd in target_TS_r_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bd_to_remove.append(bd)
        
        for bd in bd_to_remove:
            target_TS_r_novdW.remove_bond(bd)
        
        target_split_r_novdW = target_TS_r_novdW.split()
        
        for st in target_split_r_novdW:
            st.update_multiplicity()
            st.update_atomtypes()
            st.update_connectivity_values()
            st.identify_ring_membership()
    else:
        vdW_in_target_r = False 
        target_TS_r_novdW = target_TS_r
        target_split_r_novdW = target_split_r
    
    target_TS_p = products.copy(deep=True)
    
    for labels in list(broken_bonds)+list(formed_bonds):
        label1,label2 = list(labels)
        a1 = target_TS_p.get_labeled_atoms(label1)[0]
        a2 = target_TS_p.get_labeled_atoms(label2)[0]
        if target_TS_p.has_bond(a1,a2):
            bd = target_TS_p.get_bond(a1,a2)
            bd.set_order_str('R')
        else:
            bd = Bond(a1,a2,order='R')
            target_TS_p.add_bond(bd)
    
    target_TS_p.clear_labeled_atoms()
    
    target_split_p = target_TS_p.split()
    
    for st in target_split_p:
        st.update_multiplicity()
        st.update_atomtypes()
        st.update_connectivity_values()
        st.identify_ring_membership()
    
    if any(bd.is_van_der_waals() for bd in target_TS_p.get_all_edges()):
        vdW_in_target_p = True
        target_TS_p_novdW = target_TS_p.copy(deep=True)
        
        bd_to_remove = []
        for bd in target_TS_p_novdW.get_all_edges():
            if bd.is_van_der_waals():
                bd_to_remove.append(bd)
        
        for bd in bd_to_remove:
            target_TS_p_novdW.remove_bond(bd)
        
        target_split_p_novdW = target_TS_p_novdW.split()
        
        for st in target_split_p_novdW:
            st.update_multiplicity()
            st.update_atomtypes()
            st.update_connectivity_values()
            st.identify_ring_membership()
    else:
        vdW_in_target_p = False
        target_TS_p_novdW = target_TS_p
        target_split_p_novdW = target_split_p
        
    try:
        admol,neighbor_sites,ninds = generate_TS_2D(atoms, info_path,  None, None, sites, site_adjacency, nslab, imag_freq_path=imag_freq_path,
                        max_dist=np.inf, cut_off_num=None, allowed_structure_site_structures=allowed_structure_site_structures,
                        keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
        
        #with vdW bonds
        
        split_mols = split_adsorbed_structures(admol,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                                atom_mapping=False,split_sites_with_multiple_adsorbates=True)

        for st in split_mols:
            st.update_multiplicity()
            st.update_atomtypes()
            st.update_connectivity_values()
            st.identify_ring_membership()
            
        mapping = dict()
        match = True
        for i,st in enumerate(split_mols):
            for j,r in enumerate(target_split_r):
                if j in mapping.keys():
                    continue
                if st.is_isomorphic(r,save_order=True,strict=False):
                    mapping[j] = i
                    break 
            else:
                match = False
                
        if not match:
            match = True
            for i,st in enumerate(split_mols):
                for j,r in enumerate(target_split_p):
                    if j in mapping.keys():
                        continue
                    if st.is_isomorphic(r,save_order=True,strict=False):
                        mapping[j] = i
                        break 
                else:
                    match = False
        
        if any(bd.is_van_der_waals() for bd in admol.get_all_edges()) or vdW_in_target_p or vdW_in_target_r:
            #without vdW bonds 
            admol_novdW = admol.copy(deep=True)
            bd_to_remove = []
            for bd in admol_novdW.get_all_edges():
                if bd.is_van_der_waals():
                    bd_to_remove.append(bd)
            
            for bd in bd_to_remove:
                admol_novdW.remove_bond(bd)
            
            logging.error("admol_novdW")
            logging.error(admol_novdW.to_adjacency_list())
            
            split_mols_novdW = split_adsorbed_structures(admol_novdW,clear_site_info=True,adsorption_info=False,atoms_to_skip=None,
                                    atom_mapping=False,split_sites_with_multiple_adsorbates=True)

            for st in split_mols_novdW:
                st.update_multiplicity()
                st.update_atomtypes()
                st.update_connectivity_values()
                st.identify_ring_membership()
            
            logging.error(opt_path)
            logging.error("reactants")
            logging.error("split mol")
            for x in split_mols_novdW:
                logging.error(x.to_adjacency_list())
            logging.error("target r")
            for x in target_split_r_novdW:
                logging.error(x.to_adjacency_list())
            logging.error("target p")
            for x in target_split_p_novdW:
                logging.error(x.to_adjacency_list())
            
            
            mapping_novdW = dict()
            match_novdW = True
            for i,st in enumerate(split_mols_novdW):
                for j,r in enumerate(target_split_r_novdW):
                    if j in mapping_novdW.keys():
                        continue
                    if st.is_isomorphic(r,save_order=True,strict=False):
                        mapping_novdW[j] = i
                        break 
                else:
                    match_novdW = False
            
            if not match_novdW:
                mapping_novdW = dict()
                match_novdW = True
                for i,st in enumerate(split_mols_novdW):
                    for j,r in enumerate(target_split_p_novdW):
                        if j in mapping_novdW.keys():
                            continue
                        if st.is_isomorphic(r,save_order=True,strict=False):
                            mapping_novdW[j] = i
                            break 
                    else:
                        match_novdW = False
        else:
            match_novdW = match
        
    except (SiteOccupationException,TooManyElectronsException,ValueError,IndexError,AtomTypeError):
        return False,False,False,False,[],[]
    
    #get imaginary frequency motion
    tr_ts = Trajectory(imag_freq_path)
    v_ts = np.array([get_distances(tr_ts[15].positions[i], tr_ts[16].positions[i], cell=tr_ts[15].cell, pbc=tr_ts[15].pbc)[0][0][0] for i in range(nslab,len(tr_ts[15].positions))])
    v_ts = v_ts.flatten()
    v_ts /= np.linalg.norm(v_ts)
    
    Nrbonds = len([bd for bd in admol.get_all_edges() if bd.is_reaction_bond()])
    
    reaction_bond_alignments = []
    fixed_bond_alignments = []
    for bd in admol.get_all_edges():
        if bd.atom1.is_surface_site() or bd.atom2.is_surface_site():
            continue
        else:
            admol_ind1 = admol.atoms.index(bd.atom1)
            admol_ind2 = admol.atoms.index(bd.atom2)
            ase_ind1 = admol_ind1 - len(neighbor_sites) + nslab
            ase_ind2 = admol_ind2 - len(neighbor_sites) + nslab
            bvec = get_distances(atoms.positions[ase_ind1],atoms.positions[ase_ind2],cell=atoms.cell,pbc=atoms.pbc)[0][0][0]
            v_b = []
            for i in range(nslab,len(atoms.positions)):
                if i == ase_ind1:
                    v_b.append(bvec)
                elif i == ase_ind2:
                    v_b.append(-bvec)
                else:
                    v_b.append(np.zeros(3))
            v_b = np.array(v_b).flatten()
            v_b /= np.linalg.norm(v_b)
            bond_alignment = Nrbonds * np.abs(np.dot(v_ts,v_b))
            if bd.is_reaction_bond():
                reaction_bond_alignments.append(bond_alignment)
            else:
                fixed_bond_alignments.append(bond_alignment)
    
    if fixed_bond_alignments:
        min_r_bond_alignment = np.max(fixed_bond_alignments) < max_fixed_bond_alignment
    else:
        min_r_bond_alignment = True
    
    if reaction_bond_alignments:
        bond_alignment_validation = np.min(reaction_bond_alignments) > min_reaction_bond_alignment and min_r_bond_alignment
    else:
        bond_alignment_validation = min_r_bond_alignment
    
    return match_novdW and bond_alignment_validation,match,match_novdW,bond_alignment_validation,reaction_bond_alignments,fixed_bond_alignments

def make_atom_bond_mol(symbols,bonds):
    """
    2D atom-bond Molecule with an atom for each element symbol and a single bond for each (i,j) index pair in bonds
    """
    mol = Molecule(atoms=[Atom(element=sym,radical_electrons=0,lone_pairs=0,charge=0) for sym in symbols],multiplicity=1)
    for i,j in bonds:
        if i != j and not mol.has_bond(mol.atoms[i],mol.atoms[j]):
            mol.add_bond(Bond(mol.atoms[i],mol.atoms[j],1.0))
    return mol

#bonding cutoffs of atom-bond graphs: two atoms are bonded when closer than the sum of their covalent radii (ase.data)
#plus an offset (A), atom_bond_cutoff_offset by default (the 0.6 A ase's Analysis allowed through its neighbor list's
#default 0.3 A skin per atom) and atom_bond_metal_cutoff_offsets for a metal and the given adsorbate element: the
#offsets sit in the gaps between bonded and nonbonded distances of MACE-MH-1 optimized configurations (bonded
#metal-C and metal-N distances end about 0.2 A above the radii sum and nonbonded ones start about 0.5 A above it).
#An adsorbate atom with lone pairs whose valence is filled by other adsorbate atoms (ex: the O of H2O, the N of NH3) is
#bonded to metal atoms closer than the radii sum plus atom_bond_vdw_cutoff_offset, a van der Waals bond (its order resolved to
#vdW by resolve_atom_bond_mol_bond_orders): such atoms bound on top sites sit 0.1-0.5 A above the radii sum while
#physisorbed ones (ex: CH3OH's O on Cu) and the saturated atoms of chemisorbed adsorbates (ex: the C of CH3O) are
#0.8 A or more above it
atom_bond_cutoff_offset = 0.6
atom_bond_metal_cutoff_offsets = {"C": 0.42, "N": 0.45}
atom_bond_vdw_cutoff_offset = 0.68
#distances within atom_bond_cutoff_margin (A) of their cutoff are borderline contacts, bonded or not: a structure matches a
#target atom-bond graph if flipping some of its borderline contacts gives that graph (atoms_match_atom_bond_mol), since
#a relaxation of a few hundredths of an A or meV (ex: a metal-metal distance next to an adatom or vacancy) can move
#them across the cutoff
atom_bond_cutoff_margin = 0.05

def get_atom_bond_cutoff(sym1,sym2,vdw=False):
    """
    the distance (A) below which atoms of elements sym1 and sym2 are bonded in atom-bond graphs, if vdw the van der
    Waals bond cutoff of a valence saturated adsorbate atom and a metal atom
    """
    offset = atom_bond_cutoff_offset
    if (sym1 in nonmetal_symbols) != (sym2 in nonmetal_symbols):
        offset = atom_bond_vdw_cutoff_offset if vdw else atom_bond_metal_cutoff_offsets.get(sym1 if sym1 in nonmetal_symbols else sym2,
                                                                                            atom_bond_cutoff_offset)
    return covalent_radii[atomic_numbers[sym1]] + covalent_radii[atomic_numbers[sym2]] + offset

def get_atom_bond_graph_bonds(atoms,cutoff_shift=0.0):
    """
    the bonds (sorted index pairs i < j) of the atom-bond graph of atoms: pairs closer than get_atom_bond_cutoff, with
    periodic images (the minimum over images), with valence rules for the bonds between adsorbate (nonmetal) and metal
    atoms, adsorbate-adsorbate bonds taking priority: an adsorbate atom whose bonds to other adsorbate atoms fill its
    valence (atom_bond_valences) is bonded to metal atoms only by van der Waals (dative) bonds, within the vdw cutoff
    (get_atom_bond_cutoff with vdw), if it has lone pairs (atom_bond_lone_pairs: ex: the O of H2O, the N of NH3 or of an
    amine group of an adsorbate bonded elsewhere), and not at all if it has none (ex: the C of a CH3O bonded through its
    O, an agostic C-H...metal contact of a CH3, which is bonded through its C as in Pynta's site based Molecules)
    cutoff_shift (A) is added to every cutoff (see get_atom_bond_borderline_bonds)
    """
    from ase.neighborlist import neighbor_list
    syms = atoms.get_chemical_symbols()
    elements = sorted(set(syms))
    cutoffs = {(a,b): get_atom_bond_cutoff(a,b)+cutoff_shift for a in elements for b in elements}
    vdw_cutoffs = {(a,b): get_atom_bond_cutoff(a,b,vdw=True)+cutoff_shift for a in elements for b in elements}
    pairs = []
    if len(atoms) > 1:
        I,J,D = neighbor_list("ijd",atoms,max(max(cutoffs.values()),max(vdw_cutoffs.values())))
        pairs = [(int(i),int(j),d) for i,j,d in zip(I,J,D) if i < j]
    ads = [sym in nonmetal_symbols for sym in syms]
    count = [0]*len(atoms)
    bonds = set()
    for i,j,d in pairs:
        if ads[i] and ads[j] and d < cutoffs[(syms[i],syms[j])] and (i,j) not in bonds:
            bonds.add((i,j))
            count[i] += 1
            count[j] += 1
    saturated = [ads[i] and syms[i] in atom_bond_valences and count[i] >= atom_bond_valences[syms[i]] for i in range(len(atoms))]
    for i,j,d in pairs:
        if ads[i] and ads[j]:
            continue
        if not ads[i] and not ads[j]:
            if d < cutoffs[(syms[i],syms[j])]:
                bonds.add((i,j))
            continue
        a = i if ads[i] else j
        if not saturated[a]:
            if d < cutoffs[(syms[i],syms[j])]:
                bonds.add((i,j))
        elif atom_bond_lone_pairs.get(syms[a],0) > 0 and d < vdw_cutoffs[(syms[i],syms[j])]:
            bonds.add((i,j))
    return sorted(bonds)

def get_atom_bond_borderline_bonds(atoms,margin=atom_bond_cutoff_margin):
    """
    the pairs (sorted index pairs i < j) of atoms whose bonding in the atom-bond graph changes when every cutoff moves by
    up to margin (A) either way: the bonds with every cutoff margin larger that are not bonds with every cutoff margin
    smaller and vice versa (the valence rule can drop a metal bond when a cutoff grows)
    """
    if not margin:
        return []
    return sorted(set(get_atom_bond_graph_bonds(atoms,margin)) ^ set(get_atom_bond_graph_bonds(atoms,-margin)))

def get_atom_bond_matching_bonds(atoms,mol,margin=atom_bond_cutoff_margin,max_borderline=8):
    """
    the bonds (sorted index pairs) of the structure atoms that give the connectivity of the atom-bond Molecule mol
    (atom_bond_mols_isomorphic): its atom-bond graph bonds with some of its borderline contacts
    (get_atom_bond_borderline_bonds with margin) flipped, fewest flips first, or None if no flips do; a structure with
    more than max_borderline borderline contacts has to match without flips
    """
    syms = atoms.get_chemical_symbols()
    bonds = set(get_atom_bond_graph_bonds(atoms))
    if atom_bond_mols_isomorphic(make_atom_bond_mol(syms,sorted(bonds)),mol):
        return sorted(bonds)
    borderline = get_atom_bond_borderline_bonds(atoms,margin)
    if not borderline or len(borderline) > max_borderline:
        return None
    n = len(get_atom_bond_mol_bonds(mol))
    for k in range(1,len(borderline)+1):
        for flip in itertools.combinations(borderline,k):
            b = bonds ^ set(flip)
            if len(b) == n and atom_bond_mols_isomorphic(make_atom_bond_mol(syms,sorted(b)),mol):
                return sorted(b)
    return None

def atoms_match_atom_bond_mol(atoms,mol,margin=atom_bond_cutoff_margin,max_borderline=8):
    """
    whether the structure atoms has the connectivity of the atom-bond Molecule mol up to borderline contacts
    (get_atom_bond_matching_bonds)
    """
    return get_atom_bond_matching_bonds(atoms,mol,margin=margin,max_borderline=max_borderline) is not None

def atoms_to_atom_bond_mol(atoms,bond_orders=True):
    """
    convert a 3D ase Atoms object into a 2D atom-bond Molecule object in which every atom
    (including every metal atom) is represented explicitly
    bonding is determined by get_atom_bond_graph_bonds (explicit per element pair cutoffs, bonds across periodic
    boundaries included, and the valence rule)
    if bond_orders the adsorbate bond orders, lone pairs and atom types are resolved with
    resolve_atom_bond_mol_bond_orders and, of its resonance forms, the one that best follows the bond lengths is used
    (choose_atom_bond_resonance_form), otherwise all bonds are single
    mol.atoms[i] corresponds to atoms[i]
    """
    mol = make_atom_bond_mol(atoms.get_chemical_symbols(),get_atom_bond_graph_bonds(atoms))
    if not bond_orders:
        return mol
    mol = resolve_atom_bond_mol_bond_orders(mol)
    return choose_atom_bond_resonance_form(get_atom_bond_resonance_forms(mol),atoms)

atom_bond_lone_pairs = {"N":1,"P":1,"O":2,"S":2,"F":3,"Cl":3,"Br":3,"I":3,"C":0,"Si":0,"H":0,"Li":0}
atom_bond_valences = {"N":3,"P":3,"O":2,"S":2,"F":1,"Cl":1,"Br":1,"I":1,"C":4,"Si":4,"H":1,"Li":1}

def resolve_atom_bond_mol_bond_orders(mol):
    """
    copy of an atom-bond Molecule with bond orders resolved like Pynta's site based Molecules: the adsorbate (nonmetal)
    atoms are given their usual lone pairs (as in generate_adsorbate_molecule) and one surface site for each adsorbate atom
    bonded to metal atoms, fix_bond_orders sets the adsorbate bond orders and site bond orders and every metal-adsorbate
    bond of an adsorbate atom gets the order of its site bond. Metal-metal bonds stay single.
    Reaction bonds (order "R", ex: in transition state Molecules) are kept, a site bond is a reaction bond when all of
    its atom's metal bonds are, as in Pynta's transition state Molecules.
    Atom types are set (metal atoms get their element atom type) and labels are kept.
    """
    mol = mol.copy(deep=True)
    inds = {a:k for k,a in enumerate(mol.atoms)}
    ads = [k for k,a in enumerate(mol.atoms) if a.element.symbol in nonmetal_symbols]
    site_mol = Molecule()
    ad_atoms = dict()
    for k in ads:
        sym = mol.atoms[k].element.symbol
        ad_atoms[k] = Atom(element=sym,radical_electrons=0,charge=0,lone_pairs=atom_bond_lone_pairs[sym])
        site_mol.add_atom(ad_atoms[k])
    site_bonds = dict()
    for k in ads:
        metal_bonds = [bd for nbr,bd in mol.atoms[k].edges.items() if nbr.element.symbol not in nonmetal_symbols]
        if metal_bonds:
            site = Atom(element="X",radical_electrons=0,charge=0,lone_pairs=0)
            site_mol.add_atom(site)
            site_bonds[k] = Bond(ad_atoms[k],site,order="R" if all(bd.is_reaction_bond() for bd in metal_bonds) else "vdW")
            site_mol.add_bond(site_bonds[k])
        for nbr,bd in mol.atoms[k].edges.items():
            j = inds[nbr]
            if j in ad_atoms and j > k:
                site_mol.add_bond(Bond(ad_atoms[k],ad_atoms[j],order="R" if bd.is_reaction_bond() else "S"))
    #atoms with no bonds at all (ex: a lone gas phase atom) cannot be fixed, they keep their valence as radicals
    for k in ads:
        sa = ad_atoms[k]
        if not sa.edges:
            site_mol.remove_atom(sa)
            sa.radical_electrons = atom_bond_valences[sa.element.symbol]
    if any(sa.edges for sa in ad_atoms.values()):
        try:
            fix_bond_orders(site_mol,allow_failure=True,keep_binding_vdW_bonds=True,keep_vdW_surface_bonds=True)
            site_mol.update_multiplicity()
            site_mol.update_atomtypes(raise_exception=False)
        except Exception as e:
            logging.warning("could not resolve atom-bond Molecule bond orders ({}), keeping single bonds".format(e))
            return mol
    for k in ads:
        a,sa = mol.atoms[k],ad_atoms[k]
        a.lone_pairs,a.radical_electrons,a.charge,a.atomtype = sa.lone_pairs,sa.radical_electrons,sa.charge,sa.atomtype
        for nbr,bd in a.edges.items():
            if bd.is_reaction_bond():
                continue
            j = inds[nbr]
            if j in ad_atoms:
                bd.order = site_mol.get_bond(sa,ad_atoms[j]).order
            elif k in site_bonds and site_mol.has_bond(sa,site_bonds[k].atom2):
                bd.order = site_bonds[k].order
    for a in mol.atoms:
        if a.element.symbol not in nonmetal_symbols:
            a.atomtype = ATOMTYPES.get(a.element.symbol)
    mol.update_multiplicity()
    return mol

def get_atom_bond_resonance_forms(mol,max_forms=64):
    """
    the resonance forms of a resolved atom-bond Molecule (resolve_atom_bond_mol_bond_orders): every assignment of the
    orders of its adsorbate-adsorbate bonds (1 to 3) and of the surface bond order of each surface bonded adsorbate atom
    (vdW, 0, to 3, shared by all of its metal bonds) that keeps every adsorbate atom's total bond order, so its lone
    pairs, radicals and charge stay valid, ex: the two O of a bidentate formate exchanging the C=O double bond and the
    covalent surface bond, or a side-on CO as C=O with a vdW O-surface bond or C-O with both atoms bonded; reaction
    bonds (order "R") and metal-metal bonds are kept
    returns a list of Molecule copies with mol's own assignment first, at most max_forms
    """
    inds = {a:k for k,a in enumerate(mol.atoms)}
    ads = [k for k,a in enumerate(mol.atoms) if a.element.symbol in nonmetal_symbols]
    variables,total = [],{k: 0.0 for k in ads}
    for bd in mol.get_all_edges():
        i,j = sorted((inds[bd.atom1],inds[bd.atom2]))
        if i in total and j in total and not bd.is_reaction_bond():
            variables.append(("bond",(i,j),bd.order))
            total[i] += bd.order
            total[j] += bd.order
    for k in ads:
        orders = [bd.order for nbr,bd in mol.atoms[k].edges.items() if nbr.element.symbol not in nonmetal_symbols and not bd.is_reaction_bond()]
        if orders:
            variables.append(("site",(k,),orders[0]))
            total[k] += orders[0]
    remaining = {k: sum(1 for v in variables if k in v[1]) for k in ads}
    assignments = []
    def search(n,partial,assignment):
        if len(assignments) >= max_forms:
            return
        if n == len(variables):
            assignments.append(list(assignment))
            return
        kind,atoms,_ = variables[n]
        for k in atoms:
            remaining[k] -= 1
        for order in ((1.0,2.0,3.0) if kind == "bond" else (0.0,1.0,2.0,3.0)):
            ok = True
            for k in atoms:
                left = total[k]-partial[k]-order
                if left < -1e-6 or left > 3.0*remaining[k]+1e-6:
                    ok = False
            if not ok:
                continue
            for k in atoms:
                partial[k] += order
            assignment.append(order)
            search(n+1,partial,assignment)
            assignment.pop()
            for k in atoms:
                partial[k] -= order
        for k in atoms:
            remaining[k] += 1
    search(0,{k: 0.0 for k in ads},[])
    own = [v[2] for v in variables]
    forms = [mol.copy(deep=True)]
    for assignment in assignments:
        if all(abs(a-b) < 1e-6 for a,b in zip(assignment,own)):
            continue
        m = mol.copy(deep=True)
        for (kind,atoms,_),order in zip(variables,assignment):
            if kind == "bond":
                m.get_bond(m.atoms[atoms[0]],m.atoms[atoms[1]]).order = order
            else:
                for nbr,bd in m.atoms[atoms[0]].edges.items():
                    if nbr.element.symbol not in nonmetal_symbols and not bd.is_reaction_bond():
                        bd.order = order
        m.update_multiplicity()
        forms.append(m)
    return forms[:max_forms]

def choose_atom_bond_resonance_form(forms,atoms):
    """
    of the resonance forms (get_atom_bond_resonance_forms) of the atom-bond Molecule of the structure atoms (same atom
    order), the one whose bond orders best follow its bond lengths: the largest sum over adsorbate bonds of order times
    (sum of the covalent radii)/length, with each surface bonded adsorbate atom's surface bond order weighted by the
    mean over its metal bonds, so higher orders go to the shorter bonds (ex: the covalent surface bond of a bidentate
    formate to the O closer to the surface)
    """
    if len(forms) == 1:
        return forms[0]
    def score(mol):
        inds = {a:k for k,a in enumerate(mol.atoms)}
        total = 0.0
        site = {}
        for bd in mol.get_all_edges():
            i,j = inds[bd.atom1],inds[bd.atom2]
            si,sj = atoms[i].symbol in nonmetal_symbols,atoms[j].symbol in nonmetal_symbols
            if not (si or sj) or bd.is_reaction_bond():
                continue
            short = (covalent_radii[atoms.numbers[i]]+covalent_radii[atoms.numbers[j]])/atoms.get_distance(i,j,mic=True)
            if si and sj:
                total += bd.order*short
            else:
                site.setdefault(i if si else j,[]).append((bd.order,short))
        for k,v in site.items():
            total += v[0][0]*np.mean([x[1] for x in v])
        return total
    return max(forms,key=score)

def get_atom_bond_connectivity_mol(mol):
    """
    copy of an atom-bond Molecule with only its connectivity: every bond single, no lone pairs and labels kept
    (used for the mapping searches, which only need which atoms are bonded)
    """
    out = make_atom_bond_mol([a.element.symbol for a in mol.atoms],get_atom_bond_mol_bonds(mol))
    for a,b in zip(out.atoms,mol.atoms):
        a.label = b.label
    return out

def get_atom_bond_reaction_skeleton(mol):
    """
    copy of a transition state atom-bond Molecule (get_atom_bond_ts_mol) with only its connectivity and its reaction
    bonds: reaction bonds (order "R") kept, every other bond single, no lone pairs and labels kept, so comparisons do not
    depend on which resonance form (get_atom_bond_resonance_forms) its bond orders were resolved to
    """
    out = get_atom_bond_connectivity_mol(mol)
    inds = {a:k for k,a in enumerate(mol.atoms)}
    for bd in mol.get_all_edges():
        if bd.is_reaction_bond():
            out.get_bond(out.atoms[inds[bd.atom1]],out.atoms[inds[bd.atom2]]).set_order_str("R")
    return out

def get_atom_bond_mol_bonds(mol):
    """
    returns the set of sorted (i,j) atom index pairs for every bond in mol
    """
    inds = {a:i for i,a in enumerate(mol.atoms)}
    return {tuple(sorted((inds[bd.atom1],inds[bd.atom2]))) for bd in mol.get_all_edges()}

def get_atom_bond_mol_neighbors(mol):
    """
    returns a list of the sets of atom indices bonded to each atom in mol
    """
    neighbors = [set() for a in mol.atoms]
    for i,j in get_atom_bond_mol_bonds(mol):
        neighbors[i].add(j)
        neighbors[j].add(i)
    return neighbors

def get_atom_bond_changes(mol,slab_mol,mol_slab_map):
    """
    compare the bonds of mol with those of slab_mol for the atoms mapped by mol_slab_map (mol index -> slab index)
    returns the sets (as sorted mol atom index pairs) of bonds formed (in mol, not in the slab), kept (in both)
    and broken (in the slab, not in mol), bonds of mol to atoms not mapped to the slab are in none of them
    """
    slab_mol_map = {s:m for m,s in mol_slab_map.items()}
    mapped_mol_bonds = {b for b in get_atom_bond_mol_bonds(mol) if b[0] in mol_slab_map and b[1] in mol_slab_map}
    mapped_slab_bonds = {tuple(sorted((slab_mol_map[a],slab_mol_map[b]))) for a,b in get_atom_bond_mol_bonds(slab_mol)
                         if a in slab_mol_map and b in slab_mol_map}
    return mapped_mol_bonds - mapped_slab_bonds, mapped_mol_bonds & mapped_slab_bonds, mapped_slab_bonds - mapped_mol_bonds

def get_mic_vectors(atoms,pos,positions):
    """
    minimum image vectors from pos to each position in positions
    """
    vecs,_ = find_mic(np.asarray(positions)-np.asarray(pos),atoms.cell,atoms.pbc)
    return vecs

def get_atom_bond_lengths(atoms,mol=None):
    """
    average bond length in atoms for each pair of bonded elements
    returns a dictionary mapping sorted element symbol tuples to the average bond length
    """
    if mol is None:
        mol = atoms_to_atom_bond_mol(atoms)
    syms = atoms.get_chemical_symbols()
    lengths = dict()
    for i,j in get_atom_bond_mol_bonds(mol):
        key = tuple(sorted((syms[i],syms[j])))
        if key not in lengths:
            lengths[key] = []
        lengths[key].append(atoms.get_distance(i,j,mic=True))
    return {key:float(np.mean(v)) for key,v in lengths.items()}

def estimate_bond_length(sym1,sym2,bond_lengths=None):
    """
    estimate the equilibrium bond length between two elements
    uses bond_lengths (a dictionary mapping sorted element symbol tuples to lengths) if it has the pair
    and otherwise the sum of the covalent radii
    """
    key = tuple(sorted((sym1,sym2)))
    if bond_lengths and key in bond_lengths:
        return bond_lengths[key]
    return covalent_radii[atomic_numbers[sym1]] + covalent_radii[atomic_numbers[sym2]]

def extend_atom_bond_slab_map(mol,slab,slab_mol,mol_slab_map):
    """
    The incomplete isomorphism requires every bond of mol between mapped atoms to already exist in the slab
    so atoms that need to form a bond with another mapped atom (ex: an adsorbate moving between sites)
    are left unmapped and would otherwise be removed and re-added. This greedily maps the remaining unmapped
    mol atoms bonded to mapped atoms onto unmapped slab atoms of the same element, preferring slab atoms already
    bonded to the most images of the mol atom's mapped neighbors and then the slab atom closest to those images.
    Atoms mapped this way that change most of their bonds are repositioned by get_atom_bond_3D_initial_guess
    so they keep their identity, but end up where a removed and re-added atom would be.
    returns the extended dictionary mapping mol atom indices to slab atom indices
    """
    mol_slab_map = dict(mol_slab_map)
    mol_neighbors = get_atom_bond_mol_neighbors(mol)
    slab_neighbors = get_atom_bond_mol_neighbors(slab_mol)
    mol_syms = [a.element.symbol for a in mol.atoms]
    slab_syms = slab.get_chemical_symbols()
    free = set(range(len(slab))) - set(mol_slab_map.values())

    while True:
        best = None
        for i in range(len(mol.atoms)):
            if i in mol_slab_map:
                continue
            nbrs = [mol_slab_map[j] for j in mol_neighbors[i] if j in mol_slab_map]
            if len(nbrs) == 0:
                continue
            for s in free:
                if slab_syms[s] != mol_syms[i]:
                    continue
                shared = len(slab_neighbors[s] & set(nbrs))
                dist = np.mean(np.linalg.norm(get_mic_vectors(slab,slab.positions[s],slab.positions[nbrs]),axis=1))
                key = (-shared,-len(nbrs),dist)
                if best is None or key < best[0]:
                    best = (key,i,s)
        if best is None:
            break
        _,i,s = best
        mol_slab_map[i] = s
        free.remove(s)

    return mol_slab_map

def get_atom_bond_automorphisms(mol):
    """
    returns a list of every automorphism of the atom-bond Molecule mol as dictionaries mapping atom indices to atom indices
    for slabs these are the lattice symmetries (translations, rotations, reflections and flipping the slab over)
    """
    mol_copy = mol.copy(deep=True)
    inds = {a:i for i,a in enumerate(mol.atoms)}
    copy_inds = {a:i for i,a in enumerate(mol_copy.atoms)}
    isos = mol.find_isomorphism(mol_copy,save_order=True)
    return [{inds[a]:copy_inds[b] for a,b in iso.items()} for iso in isos]

def get_fixed_atom_indices(atoms):
    """
    indices of atoms fixed by FixAtoms constraints
    """
    fixed = set()
    for c in atoms.constraints:
        if isinstance(c,FixAtoms):
            fixed |= set(int(i) for i in c.get_indices())
    return fixed

def get_slab_mid_plane(atoms):
    """
    height of the middle of the slab (the average z of the metal atoms), None if there are no metal atoms
    slabs are assumed to have their surface on the +z side
    """
    zs = [a.position[2] for a in atoms if a.symbol not in nonmetal_symbols]
    return float(np.mean(zs)) if zs else None

def get_atom_bond_slab_map_cost(mol,slab,slab_mol,mol_slab_map):
    """
    cost used to choose between mappings of mol onto slab, returns a tuple to be minimized lexicographically:
    (number of mol atoms that must be added, number of fixed slab atoms involved in bond changes,
    number of slab atoms below the slab mid-plane involved in bond changes, number of bonds formed or broken
    between mapped atoms, total slab distance between atoms that must form bonds,
    minus the average height of the slab atoms involved in bond changes)
    slab atoms left out of the mapping (removed, ex: for a vacancy) and their neighbors count as involved in bond changes,
    so a removal is placed away from fixed atoms and the bottom of the slab like any other change
    the height terms keep changes on the top (+z) side of slabs whose top and bottom have the same bonding, the
    average height only breaks ties so it cannot pick a mapping that moves a different atom farther
    """
    formed,kept,broken = get_atom_bond_changes(mol,slab_mol,mol_slab_map)
    fixed = get_fixed_atom_indices(slab)
    #slab atoms in bonds that change or bonded to atoms that must be added
    changed = {mol_slab_map[i] for b in formed | broken for i in b}
    for i,j in get_atom_bond_mol_bonds(mol):
        if (i in mol_slab_map) != (j in mol_slab_map):
            changed.add(mol_slab_map[i] if i in mol_slab_map else mol_slab_map[j])
    #slab atoms that are removed and the atoms they were bonded to
    removed = set(range(len(slab_mol.atoms))) - set(mol_slab_map.values())
    if removed:
        slab_neighbors = get_atom_bond_mol_neighbors(slab_mol)
        changed |= removed | {j for i in removed for j in slab_neighbors[i]}
    nchanges = len(formed) + len(broken)
    formed_dist = sum(slab.get_distance(mol_slab_map[i],mol_slab_map[j],mic=True) for i,j in formed)

    zavg = np.mean(slab.positions[list(changed),2]) if changed else 0.0
    mid = get_slab_mid_plane(slab)
    nbelow = len([s for s in changed if slab.positions[s,2] < mid]) if mid is not None else 0
    return (len(mol.atoms)-len(mol_slab_map),len(changed & fixed),nbelow,nchanges,round(formed_dist,6),round(-zavg,6))

nonmetal_symbols = {"H","He","B","C","N","O","F","Ne","Si","P","S","Cl","Ar","As","Se","Br","Kr","Te","I","Xe","At","Rn"}

def get_atom_bond_submol(mol,inds):
    """
    new atom-bond Molecule with just the atoms of mol at inds (in that order) and the bonds between them
    """
    sub_inds = {i:k for k,i in enumerate(inds)}
    return make_atom_bond_mol([mol.atoms[i].element.symbol for i in inds],
                              [(sub_inds[i],sub_inds[j]) for i,j in get_atom_bond_mol_bonds(mol) if i in sub_inds and j in sub_inds])

def get_framework_hash(symbols,neighbors,removed=(),iterations=3):
    """
    Weisfeiler-Lehman style hash of the graph given by element symbols and neighbor sets with the atoms in removed
    deleted, graphs with different hashes cannot be isomorphic (equal hashes do not guarantee they are)
    """
    keep = [i for i in range(len(symbols)) if i not in removed]
    labels = {i:symbols[i] for i in keep}
    for _ in range(iterations):
        labels = {i:hash((labels[i],tuple(sorted(labels[j] for j in neighbors[i] if j in labels)))) for i in keep}
    return hash(tuple(sorted(labels.values())))

def atom_bond_mols_isomorphic(mol1,mol2):
    """
    whether two atom-bond Molecules have the same connectivity (bond orders and labels ignored), the Molecules are
    compared through connectivity copies so neither is reordered and get_framework_hash screens out most
    non-isomorphic pairs first, since full isomorphism checks on metal lattices can be slow
    """
    syms1,syms2 = [a.element.symbol for a in mol1.atoms],[a.element.symbol for a in mol2.atoms]
    if sorted(syms1) != sorted(syms2) or len(get_atom_bond_mol_bonds(mol1)) != len(get_atom_bond_mol_bonds(mol2)):
        return False
    if get_framework_hash(syms1,get_atom_bond_mol_neighbors(mol1)) != get_framework_hash(syms2,get_atom_bond_mol_neighbors(mol2)):
        return False
    m1,m2 = get_atom_bond_connectivity_mol(mol1),get_atom_bond_connectivity_mol(mol2)
    for a in m1.atoms + m2.atoms:
        a.label = ""
    return m1.is_isomorphic(m2)

def get_atom_bond_framework_maps(mol,slab_mol,max_removed=3):
    """
    find every isomorphism between the metal frameworks (metal atoms and the bonds between them) of mol and slab_mol
    if the frameworks are not isomorphic, frameworks with metal atoms removed (up to max_removed from each, as needed
    to make the numbers of metal atoms match) are compared instead, so when up to max_removed metal atoms move, are
    added, are removed or exchange elements every other metal atom is still mapped exactly, the fewest removals that
    give a match are used
    returns a list of dictionaries mapping mol atom indices to slab atom indices (without the removed atoms),
    empty if no match is found
    """
    mol_inds = [i for i,a in enumerate(mol.atoms) if a.element.symbol not in nonmetal_symbols]
    slab_inds = [i for i,a in enumerate(slab_mol.atoms) if a.element.symbol not in nonmetal_symbols]
    if len(mol_inds) == 0 or len(slab_inds) == 0:
        return []
    mol_framework = get_atom_bond_submol(mol,mol_inds)
    slab_framework = get_atom_bond_submol(slab_mol,slab_inds)
    mol_syms = [a.element.symbol for a in mol_framework.atoms]
    slab_syms = [a.element.symbol for a in slab_framework.atoms]
    mol_nbrs = get_atom_bond_mol_neighbors(mol_framework)
    slab_nbrs = get_atom_bond_mol_neighbors(slab_framework)

    diff = len(mol_inds) - len(slab_inds)
    #metal atoms added on top (adatoms, islands) have fewer metal neighbors than any atom of the slab framework, when they
    #account for all the extra atoms try leaving out exactly them first, which also works for more than max_removed of them
    if diff > 0:
        min_slab_nbrs = min(len(n) for n in slab_nbrs)
        under = [k for k in range(len(mol_inds)) if len(mol_nbrs[k]) < min_slab_nbrs]
        if len(under) == diff:
            mol_keep = [k for k in range(len(mol_inds)) if k not in under]
            if get_framework_hash(mol_syms,mol_nbrs,under) == get_framework_hash(slab_syms,slab_nbrs,()):
                mol_sub = get_atom_bond_submol(mol_framework,mol_keep)
                mol_sub_inds = {a:mol_inds[mol_keep[k]] for k,a in enumerate(mol_sub.atoms)}
                slab_sub_inds = {a:slab_inds[k] for k,a in enumerate(slab_framework.atoms)}
                maps = [{mol_sub_inds[ma]:slab_sub_inds[sa] for sa,ma in iso.items()}
                        for iso in slab_framework.find_isomorphism(mol_sub,save_order=True)]
                if maps:
                    return maps
    removal_counts = sorted([(k,k-diff) for k in range(max_removed+1) if 0 <= k-diff <= max_removed],key=sum)
    for kmol,kslab in removal_counts:
        slab_removals = dict()
        for removed in itertools.combinations(range(len(slab_inds)),kslab):
            slab_removals.setdefault(get_framework_hash(slab_syms,slab_nbrs,removed),[]).append(removed)
        maps = []
        for mol_removed in itertools.combinations(range(len(mol_inds)),kmol):
            for slab_removed in slab_removals.get(get_framework_hash(mol_syms,mol_nbrs,mol_removed),[]):
                mol_keep = [k for k in range(len(mol_inds)) if k not in mol_removed]
                slab_keep = [k for k in range(len(slab_inds)) if k not in slab_removed]
                mol_sub = get_atom_bond_submol(mol_framework,mol_keep)
                slab_sub = get_atom_bond_submol(slab_framework,slab_keep)
                mol_sub_inds = {a:mol_inds[mol_keep[k]] for k,a in enumerate(mol_sub.atoms)}
                slab_sub_inds = {a:slab_inds[slab_keep[k]] for k,a in enumerate(slab_sub.atoms)}
                for iso in slab_sub.find_isomorphism(mol_sub,save_order=True):
                    maps.append({mol_sub_inds[ma]:slab_sub_inds[sa] for sa,ma in iso.items()})
        if maps:
            return maps
    return []

def get_atom_bond_slab_map(mol,slab,slab_mol=None,initial_map=None,use_symmetry=True,return_all=False):
    """
    map the atoms of a 2D atom-bond Molecule onto the atoms of a 3D slab
    the base mapping is the largest incomplete isomorphism between the slab's atom-bond Molecule and mol
    (every bond of mol between mapped atoms exists in the slab, but the slab may have extra bonds that need broken)
    the mapping is then extended with extend_atom_bond_slab_map to cover atoms that need to form new bonds
    The incomplete isomorphism search can be very slow on metal lattices and on a single metal slab it can find
    scrambled mappings, so the metal frameworks are matched first with get_atom_bond_framework_maps (exactly, or
    with one metal atom that moves, is added or is removed left out) and the incomplete isomorphism is only used to
    map the remaining atoms with those metal atoms pinned. If the frameworks still do not match the incomplete
    isomorphism is run on the full graphs and composed with every automorphism of the slab.
    The 2D graph cannot distinguish between symmetry equivalent slab atoms (ex: the top and bottom layers),
    if use_symmetry the mapping with the lowest get_atom_bond_slab_map_cost among these options is chosen
    initial_map is an optional dictionary mapping mol atom indices to slab atom indices that must be included,
    when the metal framework changes by more than three atoms pinning a few unchanged atoms (ex: several bottom
    layer metal atoms) can speed up the isomorphism search dramatically
    returns a dictionary mapping mol atom indices to slab atom indices, or if return_all a list of every candidate
    mapping sorted by get_atom_bond_slab_map_cost
    """
    #the searches only need connectivity (bond orders of mol may be resolved or not)
    mol = get_atom_bond_connectivity_mol(mol)
    slab_mol = get_atom_bond_connectivity_mol(slab_mol if slab_mol is not None else atoms_to_atom_bond_mol(slab))
    slab_inds = {a:i for i,a in enumerate(slab_mol.atoms)}
    mol_inds = {a:i for i,a in enumerate(mol.atoms)}

    def find_map(pins):
        iso_initial_map = {slab_mol.atoms[s]:mol.atoms[m] for m,s in pins.items()} if pins else None
        isos = slab_mol.find_largest_incomplete_isomorphisms(mol,initial_map=iso_initial_map,save_order=True)
        return {mol_inds[ma]:slab_inds[sa] for sa,ma in isos[0].items()}

    framework_maps = get_atom_bond_framework_maps(mol,slab_mol)
    if initial_map:
        framework_maps = [fm for fm in framework_maps if all(fm[m] == s for m,s in initial_map.items() if m in fm)]

    if framework_maps:
        if not use_symmetry:
            framework_maps = framework_maps[:1]
        candidates = []
        for fm in framework_maps:
            pins = dict(fm)
            if initial_map:
                pins.update(initial_map)
            candidates.append(find_map(pins))
    else:
        mol_slab_map = find_map(initial_map)
        candidates = [mol_slab_map]
        if use_symmetry:
            for aut in get_atom_bond_automorphisms(slab_mol):
                cand = {m:aut[s] for m,s in mol_slab_map.items()}
                if initial_map is None or all(cand.get(m) == s for m,s in initial_map.items()):
                    candidates.append(cand)

    candidates = [extend_atom_bond_slab_map(mol,slab,slab_mol,cand) for cand in candidates]

    if return_all:
        return sorted(candidates,key=lambda cand: get_atom_bond_slab_map_cost(mol,slab,slab_mol,cand))
    return min(candidates,key=lambda cand: get_atom_bond_slab_map_cost(mol,slab,slab_mol,cand))

def get_position_clash_score(atoms,sym,pos,ignore_inds=[],clash_factor=0.9):
    """
    minimum over the atoms not in ignore_inds of the distance from pos divided by
    clash_factor times the sum of the covalent radii, values >= 1 indicate no clash
    """
    inds = [i for i in range(len(atoms)) if i not in ignore_inds]
    if len(inds) == 0:
        return np.inf
    _,d = get_distances([pos],atoms.positions[inds],cell=atoms.cell,pbc=atoms.pbc)
    threshs = clash_factor*(covalent_radii[atomic_numbers[sym]] + covalent_radii[atoms.numbers[inds]])
    return np.min(d[0]/threshs)

def get_position_unwanted_bonds(atoms,sym,pos,ignore_inds=[],bond_skin=0.5):
    """
    number of atoms not in ignore_inds that an atom of element sym at pos would be within bonding distance of
    (sum of covalent radii + bond_skin, just inside the default atom-bond cutoff, sum + 0.6, get_atom_bond_cutoff)
    """
    inds = [i for i in range(len(atoms)) if i not in ignore_inds]
    if len(inds) == 0:
        return 0
    _,d = get_distances([pos],atoms.positions[inds],cell=atoms.cell,pbc=atoms.pbc)
    return int(np.sum(d[0] < covalent_radii[atomic_numbers[sym]] + covalent_radii[atoms.numbers[inds]] + bond_skin))

def pick_position(atoms,sym,positions,ignore_inds=[],clash_factor=0.9,avoid_bonds=False):
    """
    the first of the candidate positions (any iterable) that does not clash with the atoms not in ignore_inds
    (see get_position_clash_score), and if avoid_bonds is not within bonding distance of any of them either (see
    get_position_unwanted_bonds), otherwise the best one (no clash first, then the fewest unwanted bonds, then the
    least clashing), None if there are no candidates
    """
    best_pos = None
    best_key = None
    for pos in positions:
        key = get_position_key(atoms,sym,pos,ignore_inds,clash_factor,avoid_bonds)
        if key[0] and key[1] == 0:
            return pos
        if best_key is None or key > best_key:
            best_key = key
            best_pos = pos
    return best_pos

def get_position_key(atoms,sym,pos,ignore_inds=[],clash_factor=0.9,avoid_bonds=False):
    """
    (no clash, minus the number of unwanted bonds, clash score) for ranking candidate positions, higher is better
    """
    score = get_position_clash_score(atoms,sym,pos,ignore_inds=ignore_inds,clash_factor=clash_factor)
    unwanted = get_position_unwanted_bonds(atoms,sym,pos,ignore_inds=ignore_inds) if avoid_bonds else 0
    return (score >= 1.0,-unwanted,score)

def get_sphere_directions(n=100):
    """
    n roughly evenly spaced unit vectors (Fibonacci sphere)
    """
    inds = np.arange(n) + 0.5
    phi = np.arccos(1.0 - 2.0*inds/n)
    theta = np.pi*(1.0 + 5.0**0.5)*inds
    return np.array([np.cos(theta)*np.sin(phi),np.sin(theta)*np.sin(phi),np.cos(phi)]).T

def get_neighbor_image_sets(atoms,neighbor_inds,bond_lengths,tol=0.3,max_sets=64):
    """
    candidate sets of periodic image positions for the atoms at neighbor_inds that a single atom could bond to
    every image of each neighbor within bond_lengths[0]+bond_lengths[k]+tol of the first neighbor is considered and
    sets are kept if every pair of images is within the sum of their bond lengths + tol of each other
    returns a list of arrays of positions (at most max_sets), the minimum image set first
    """
    p0 = atoms.positions[neighbor_inds[0]]
    mic_pos = p0 + get_mic_vectors(atoms,p0,atoms.positions[neighbor_inds])
    shifts = [n1*atoms.cell[0]+n2*atoms.cell[1]+n3*atoms.cell[2] for n1 in (-1,0,1) for n2 in (-1,0,1) for n3 in (-1,0,1)
              if all(atoms.pbc[k] or n == 0 for k,n in enumerate((n1,n2,n3)))]
    options = [[p0]]
    for k in range(1,len(neighbor_inds)):
        opts = [mic_pos[k]+sh for sh in shifts if np.linalg.norm(mic_pos[k]+sh-p0) <= bond_lengths[0]+bond_lengths[k]+tol]
        options.append(opts if opts else [mic_pos[k]])
    sets = [mic_pos]
    for combo in itertools.product(*options):
        npos = np.array(combo)
        if np.allclose(npos,mic_pos):
            continue
        if all(np.linalg.norm(npos[m]-npos[n]) <= bond_lengths[m]+bond_lengths[n]+tol
               for m in range(len(npos)) for n in range(m+1,len(npos))):
            sets.append(npos)
        if len(sets) >= max_sets:
            break
    return sets

def get_added_atom_position(atoms,sym,neighbor_inds,bond_lengths,away_vector=None,clash_factor=0.9,ndirs=100,ignore_inds=None,
                            upper_side=False,below_tol=0.5,image_tol=0.1):
    """
    estimate a position for a new atom of element sym bonded to the atoms at neighbor_inds
    bond_lengths are the target bond lengths to each neighbor
    the atom is placed along away_vector (default +z) from the neighbor (one neighbor) or
    from the center of the neighbors at a height that roughly gives the bond lengths (multiple neighbors),
    with multiple neighbors the position is then refined by least squares to match each bond length using the sets
    of periodic images of the neighbors (see get_neighbor_image_sets) that match the bond lengths within image_tol
    (rms, A) of the best one, the most compact sets first
    if that position clashes with other atoms, or would be within bonding distance of atoms that are not its
    neighbors (ex: an atom returning to its own vacancy), other directions are tried, preferring those closest to
    away_vector, clashes and bonds with the neighbors and ignore_inds (default just the neighbors) are ignored
    if upper_side (for slabs with their surface on the +z side) only directions pointing up are tried and positions no
    more than below_tol below the center of the neighbors are preferred, if none of those is free of clashes and
    unwanted bonds the best position overall is used (ex: a site on the lower terrace of a step)
    """
    if ignore_inds is None:
        ignore_inds = neighbor_inds
    if away_vector is None or np.linalg.norm(away_vector) < 1e-6:
        away_vector = np.array([0.0,0.0,1.0])
    away_vector = np.asarray(away_vector)/np.linalg.norm(away_vector)
    if upper_side and away_vector[2] < 0.0: #flatten a downward away vector onto the surface plane, or point it up
        away_vector = away_vector - np.array([0.0,0.0,away_vector[2]])
        away_vector = away_vector/np.linalg.norm(away_vector) if np.linalg.norm(away_vector) > 1e-6 else np.array([0.0,0.0,1.0])
    bond_lengths = np.asarray(bond_lengths,dtype=float)

    def start(npos,v):
        center = npos.mean(axis=0)
        if len(npos) == 1:
            return center + bond_lengths[0]*v
        r = np.mean(np.linalg.norm(npos-center,axis=1))
        return center + np.sqrt(max(np.mean(bond_lengths)**2 - r**2,0.0))*v

    def refine(npos,pos):
        if len(npos) == 1:
            return pos,0.0
        res = least_squares(lambda x: np.linalg.norm(npos-x,axis=1)-bond_lengths,pos)
        return res.x,float(np.sqrt(np.mean(res.fun**2)))

    #candidates come from every set of neighbor images that can be bonded to about as well as the best one, the most
    #compact sets first (atoms bonded to the same atom are normally close to each other)
    def compactness(ps):
        return sum(np.linalg.norm(ps[m]-ps[n]) for m in range(len(ps)) for n in range(m+1,len(ps)))
    image_sets = get_neighbor_image_sets(atoms,neighbor_inds,bond_lengths)
    residuals = [refine(ps,start(ps,away_vector))[1] for ps in image_sets]
    image_sets = sorted([ps for ps,r in zip(image_sets,residuals) if r <= min(residuals) + image_tol],key=compactness)

    dirs = get_sphere_directions(ndirs)
    dirs = dirs[np.argsort(-dirs @ away_vector)]
    dirs = np.vstack([away_vector,dirs])
    if upper_side:
        dirs = dirs[dirs[:,2] >= 0.0]
    def candidates(upper_only=False):
        for ps in image_sets:
            center_z = ps[:,2].mean()
            for v in dirs:
                p = refine(ps,start(ps,v))[0]
                if not upper_only or p[2] >= center_z - below_tol:
                    yield p

    key = lambda p: get_position_key(atoms,sym,p,ignore_inds,clash_factor,avoid_bonds=True)
    upper = None
    if upper_side: #prefer positions that are not below the neighbors (mirror solutions on a flat surface)
        upper = pick_position(atoms,sym,candidates(upper_only=True),ignore_inds,clash_factor,avoid_bonds=True)
        if upper is not None and key(upper)[0] and key(upper)[1] == 0:
            return upper
    #otherwise (ex: a lower step terrace is below the neighbors) the best position overall unless no better than upper
    pos = pick_position(atoms,sym,candidates(),ignore_inds,clash_factor,avoid_bonds=True)
    if upper is not None and key(upper) >= key(pos):
        return upper
    return pos

def get_fragment_seed_position(atoms,sym,height=3.0,clash_factor=0.9,ngrid=5):
    """
    position for the first atom of a fragment with no bonds to atoms already placed
    placed height Angstroms above the highest atom, near the center of the cell in x-y
    trying other x-y grid points if that position clashes
    """
    z = np.max(atoms.positions[:,2]) + height if len(atoms) > 0 else 0.0
    fracs = np.array([[x,y] for x in np.linspace(0.0,1.0,ngrid,endpoint=False) for y in np.linspace(0.0,1.0,ngrid,endpoint=False)])
    fracs = fracs[np.argsort(np.linalg.norm(fracs-0.5,axis=1))]
    positions = [np.append((f[0]*atoms.cell[0] + f[1]*atoms.cell[1])[:2],z) for f in fracs]
    return pick_position(atoms,sym,positions,clash_factor=clash_factor)

def get_atom_bond_fragment_conformer(mol,frag):
    """
    3D conformer of the nonmetal atoms frag (indices into the atom-bond Molecule mol) as a molecule on its own, embedded
    with RDKit like Pynta's adsorbates (get_conformer): the adsorbate bond orders are resolved
    (resolve_atom_bond_mol_bond_orders) and bonds to atoms outside frag (metal atoms or other adsorbate atoms) become
    radical electrons, as get_desorbed_with_map does with surface sites
    returns an array of positions in frag order, None if the conformer cannot be embedded
    """
    resolved = resolve_atom_bond_mol_bond_orders(mol)
    inds = {a:k for k,a in enumerate(resolved.atoms)}
    fset = set(frag)
    fmol = Molecule()
    new = dict()
    for k in frag:
        sym = resolved.atoms[k].element.symbol
        new[k] = Atom(element=sym,radical_electrons=0,charge=0,lone_pairs=atom_bond_lone_pairs.get(sym,0))
        fmol.add_atom(new[k])
    for k in frag:
        for nbr,bd in resolved.atoms[k].edges.items():
            j = inds[nbr]
            if j in fset and j > k:
                fmol.add_bond(Bond(new[k],new[j],order=1 if bd.is_reaction_bond() else bd.order))
    for k in frag:
        a = new[k]
        a.radical_electrons = max(0,int(round(atom_bond_valences.get(a.element.symbol,0) - sum(bd.get_order_num() for bd in a.edges.values()))))
    try:
        fmol.update_multiplicity()
        conf,indmap = get_conformer(fmol)
    except Exception as e:
        logging.debug("could not embed a conformer of fragment {}: {}".format(frag,e))
        return None
    #get_conformer can reorder fmol's atoms, indmap follows the new order
    return np.array([conf.positions[indmap[fmol.atoms.index(new[k])]] for k in frag])

def place_atom_bond_fragment(atoms,syms,conf,anchor,anchor_pos,links,clash_factor=0.9,ignore_inds=None,upper_side=False,
                             below_tol=0.5,nrot=200,nrefine=3,seed=0):
    """
    positions for a rigid fragment conformer (element symbols syms, positions conf) moved so its atom anchor is at
    anchor_pos and rotated about it to best give its bonds links, a list of (fragment index, atoms index, bond length) to
    atoms already placed, while keeping its atoms further than clash_factor*(sum of covalent radii) from the other atoms
    (except ignore_inds and the atoms each fragment atom bonds to) and, if upper_side, no more than below_tol below
    anchor_pos; random rotations are scored and the best nrefine are refined by least squares
    returns an array of positions in fragment order
    """
    from scipy.spatial.transform import Rotation
    rel = np.asarray(conf) - np.asarray(conf)[anchor]
    skip = set(ignore_inds or [])
    others = np.array([i for i in range(len(atoms)) if i not in skip],dtype=int)
    rf = np.array([covalent_radii[atomic_numbers[s]] for s in syms])
    ro = covalent_radii[atoms.numbers[others]] if len(others) else np.zeros(0)
    bonded = [set(i for f,i,_ in links if f == n) for n in range(len(syms))]
    masks = [np.array([i not in bonded[n] for i in others],dtype=bool) for n in range(len(syms))]
    def residuals(rv):
        p = anchor_pos + Rotation.from_rotvec(rv).apply(rel)
        res = [np.linalg.norm(get_mic_vectors(atoms,atoms.positions[i],[p[f]])[0]) - d for f,i,d in links]
        for n in range(len(syms)):
            if n == anchor:
                continue
            if len(others):
                d = np.linalg.norm(get_mic_vectors(atoms,p[n],atoms.positions[others]),axis=1)
                res.extend(np.where(masks[n],np.maximum(clash_factor*(rf[n]+ro)-d,0.0),0.0))
            if upper_side:
                res.append(max(anchor_pos[2]-below_tol-p[n][2],0.0))
        return np.array(res)
    rots = np.vstack([np.zeros(3),Rotation.random(nrot,random_state=seed).as_rotvec()])
    costs = [np.sum(residuals(rv)**2) for rv in rots]
    best = None
    for rv in rots[np.argsort(costs)[:nrefine]]:
        r = least_squares(residuals,rv)
        if best is None or r.cost < best.cost:
            best = r
    return anchor_pos + Rotation.from_rotvec(best.x).apply(rel)

def get_atom_bond_3D_initial_guess(mol,slab,slab_mol=None,initial_map=None,mol_slab_map=None,use_symmetry=True,bond_lengths=None,
                                   k_bond=100.0,k_repulsion=100.0,k_retention=10.0,k_nonbonded=1.0,repulsion_factor=1.0,
                                   repulsion_skin=0.7,retention_factor=1.0,retention_skin=0.4,
                                   clash_factor=0.9,relocate=True,move_change_fraction=0.5,surface=None,max_guess_candidates=6,
                                   fragment_conformers=True,min_fragment_size=3):
    """
    Generate an unoptimized 3D initial guess and spring potentials for converting slab into the 2D atom-bond
    Molecule mol. The slab is copied, slab atoms not mapped to mol atoms (see get_atom_bond_slab_map) are removed
    and mol atoms not mapped to slab atoms are added at positions estimated from the atoms they are bonded to.
    Mapped atoms that change most of their slab bonds are similarly repositioned (see relocate).
    The output atoms keep the slab atom order with added atoms appended at the end.
    The mapping needing the fewest bond changes cannot always be realized in 3D and mappings with the same bond
    changes can still move different atoms, so the initial guess is built for up to max_guess_candidates of the best
    mappings that tie on the atom count, fixed atom and below slab terms of get_atom_bond_slab_map_cost (skipping
    symmetry equivalent ones with identical costs) and the one whose bonding matches mol best is returned.

    Args:
        mol: 2D atom-bond Molecule of the target configuration
        slab: 3D ase Atoms object to start from
        slab_mol: atom-bond Molecule for slab, generated with atoms_to_atom_bond_mol if not provided
        initial_map: dictionary mapping mol atom indices to slab atom indices that must be mapped
        mol_slab_map: full mapping from mol atom indices to slab atom indices, skips the isomorphism search
        use_symmetry: see get_atom_bond_slab_map
        bond_lengths: dictionary mapping sorted element symbol tuples to equilibrium bond lengths,
            pairs not included use the average from the slab and then the sum of the covalent radii
        k_bond: force constant of the harmonic bond potentials (eV/Angstrom^2)
        k_repulsion: force constant of the repulsion potentials (eV/Angstrom^2)
        k_retention: force constant of the retention potentials on bonds in both the slab and mol (eV/Angstrom^2)
        k_nonbonded: force constant of the weak repulsion between all atoms not bonded in mol (eV/Angstrom^2)
        repulsion_factor, repulsion_skin: atoms whose bond must be broken are pushed apart while closer
            than repulsion_factor*(sum of covalent radii) + repulsion_skin, ase's Analysis considers atoms
            bonded within the sum of the covalent radii + 0.6 so the defaults push them just past that,
            the same distance is used for the weak nonbonded repulsion
        retention_factor, retention_skin: bonds in both the slab and mol are pulled back together once they stretch
            beyond retention_factor*(sum of covalent radii) + retention_skin, the default acts before ase's Analysis
            would consider the bond broken (sum of the covalent radii + 0.6), but does not distort normal bond lengths
        clash_factor: added atoms are kept further than clash_factor*(sum of covalent radii) from other atoms when possible
        relocate: if True mapped atoms (other than fixed atoms) expected to move, those changing at least
            move_change_fraction of their slab bonds (including all atoms keeping none of them), are repositioned
            next to the atoms they bond to in mol in the same way as added atoms, rather than being pulled there
            by the potentials
        move_change_fraction: see relocate, atoms expected to move are also not used to place other atoms until
            they have been repositioned
        max_guess_candidates: number of distinct mappings to build initial guesses for, see above
        surface: if True slab is treated as a surface with its top on the +z side, added and repositioned atoms are kept
            on the upper side of the atoms they bond to and any that still end up below the slab mid-plane are flagged
            with a warning and listed in atoms.info["placed_below_slab"] (absent when there are none), None (default)
            treats slab as a surface if it contains metal atoms
        fragment_conformers: if True a connected group of at least min_fragment_size nonmetal atoms that all need placing
            (ex: a new CH3O) is placed as a rigid RDKit conformer (get_atom_bond_fragment_conformer, like Pynta's
            adsorbates) once its first atom is placed, rotated about that atom to best give its other bonds to atoms
            already placed without clashes (place_atom_bond_fragment), rather than atom by atom; fragments whose
            conformer cannot be embedded are placed atom by atom
        min_fragment_size: see fragment_conformers

    Returns:
        atoms: ase Atoms object with the initial 3D guess
        potentials: JSON serializable dictionary of keyword arguments for SpringCalculator/optimize_atom_bond_3D_initial_guess
            atom_bond_potentials: list of dictionaries (ind1,ind2,k,deq) of harmonic potentials pulling together
                bonds in mol missing in the slab
            atom_repulsion_potentials: list of dictionaries (ind1,ind2,k,dmin) of one sided harmonic potentials
                pushing apart bonds in the slab missing in mol
            atom_retention_potentials: list of dictionaries (ind1,ind2,k,dmax) of one sided harmonic potentials
                keeping bonds in both the slab and mol from breaking (ex: when a neighbor is pulled by a bond potential)
            nonbonded_repulsion: dictionary of keyword arguments for get_energy_forces_nonbonded_repulsion, a weak
                one sided harmonic potential keeping every pair of atoms not bonded in mol from coming within bonding
                distance, it does not apply beyond that distance
        mol_to_atoms_map: dictionary mapping mol atom indices to atoms indices
    """
    if slab_mol is None:
        slab_mol = atoms_to_atom_bond_mol(slab)
    if mol_slab_map is None:
        candidates = get_atom_bond_slab_map(mol,slab,slab_mol=slab_mol,initial_map=initial_map,use_symmetry=use_symmetry,return_all=True)
        costs = [get_atom_bond_slab_map_cost(mol,slab,slab_mol,cand) for cand in candidates]
        tied = []
        for cand,cost in zip(candidates,costs):
            if cost[:3] == costs[0][:3] and all(cost != c for _,c in tied) and len(tied) < max_guess_candidates:
                tied.append((cand,cost))
        kwargs = dict(slab_mol=slab_mol,use_symmetry=use_symmetry,bond_lengths=bond_lengths,k_bond=k_bond,k_repulsion=k_repulsion,
                      k_retention=k_retention,k_nonbonded=k_nonbonded,repulsion_factor=repulsion_factor,repulsion_skin=repulsion_skin,
                      retention_factor=retention_factor,retention_skin=retention_skin,clash_factor=clash_factor,relocate=relocate,
                      move_change_fraction=move_change_fraction,surface=surface,fragment_conformers=fragment_conformers,
                      min_fragment_size=min_fragment_size)
        if len(tied) == 1:
            mol_slab_map = tied[0][0]
        else:
            best = None
            for cand,cost in tied:
                guess = get_atom_bond_3D_initial_guess(mol,slab,mol_slab_map=cand,**kwargs)
                nmismatch = sum(len(m) for m in get_atom_bond_mismatches(guess[0],mol,guess[2]))
                if best is None or (nmismatch,cost) < best[0]:
                    best = ((nmismatch,cost),guess)
            return best[1]

    lengths = get_atom_bond_lengths(slab,slab_mol)
    if bond_lengths:
        lengths.update(bond_lengths)

    keep = sorted(mol_slab_map.values())
    slab_to_atoms_map = {s:i for i,s in enumerate(keep)}
    atoms = slab[keep]
    mol_to_atoms_map = {m:slab_to_atoms_map[s] for m,s in mol_slab_map.items()}

    mol_syms = [a.element.symbol for a in mol.atoms]
    mol_neighbors = get_atom_bond_mol_neighbors(mol)
    mol_bonds = get_atom_bond_mol_bonds(mol)
    _,kept,broken = get_atom_bond_changes(mol,slab_mol,mol_slab_map)

    #mapped atoms (other than fixed atoms) that change most of their slab bonds (counting bonds to removed atoms)
    #are expected to move, so they are repositioned like added atoms rather than being dragged across the surface
    #by the potentials and they are not used as anchors for placing other atoms until they have been
    slab_neighbors = get_atom_bond_mol_neighbors(slab_mol)
    fixed = get_fixed_atom_indices(slab)
    moving = set()
    for i,s in mol_slab_map.items():
        mapped_slab_nbrs = {mol_slab_map[j] for j in mol_neighbors[i] if j in mol_slab_map}
        change_fraction = len(mapped_slab_nbrs ^ slab_neighbors[s])/max(len(slab_neighbors[s]),1)
        if mol_neighbors[i] and s not in fixed and change_fraction >= move_change_fraction:
            moving.add(i)
    placed = set(mol_to_atoms_map.keys()) - (moving if relocate else set())
    relocated = set()

    if surface is None:
        surface = get_slab_mid_plane(slab) is not None
    to_place = [i for i in range(len(mol.atoms)) if i not in placed]

    #add missing atoms, those with the most already placed neighbors first
    while len(placed) < len(mol.atoms):
        unplaced = [i for i in range(len(mol.atoms)) if i not in placed]
        nplaced = [len([j for j in mol_neighbors[i] if j in placed]) for i in unplaced]
        if max(nplaced) == 0:
            i = max(unplaced,key=lambda x: len(mol_neighbors[x]))
            if i in mol_to_atoms_map: #fragment that keeps its bonds, but has none to any other atoms leave it in place
                placed.add(i)
                continue
            pos = get_fragment_seed_position(atoms,mol_syms[i],clash_factor=clash_factor)
        else:
            i = unplaced[int(np.argmax(nplaced))]
            nbrs = [j for j in mol_neighbors[i] if j in placed]
            anchors = [j for j in nbrs if j not in moving or j in relocated]
            if anchors:
                nbrs = anchors
            ninds = [mol_to_atoms_map[j] for j in nbrs]
            deqs = [estimate_bond_length(mol_syms[i],mol_syms[j],lengths) for j in nbrs]
            #point away from the atoms already bonded to the neighbors
            away_vector = np.zeros(3)
            for j in nbrs:
                others = [mol_to_atoms_map[x] for x in mol_neighbors[j] if x != i and x in placed]
                if others:
                    vecs = -get_mic_vectors(atoms,atoms.positions[mol_to_atoms_map[j]],atoms.positions[others])
                    away_vector += (vecs/np.linalg.norm(vecs,axis=1)[:,None]).sum(axis=0)
            #mapped atoms still waiting to be repositioned (including this one) do not count as clashes
            ignore_inds = ninds + [mol_to_atoms_map[j] for j in unplaced if j in mol_to_atoms_map]
            pos = get_added_atom_position(atoms,mol_syms[i],ninds,deqs,away_vector=away_vector,clash_factor=clash_factor,
                                          ignore_inds=ignore_inds,upper_side=surface)
        #the connected nonmetal atoms still to be placed along with i, placed together as a conformer after i
        frag = [i]
        if fragment_conformers and mol_syms[i] in nonmetal_symbols:
            for k in frag:
                frag.extend(j for j in mol_neighbors[k] if j not in placed and j not in frag and mol_syms[j] in nonmetal_symbols)
        if i in mol_to_atoms_map:
            atoms.positions[mol_to_atoms_map[i]] = pos
            relocated.add(i)
        else:
            atoms.extend(Atoms(mol_syms[i],positions=[pos]))
            mol_to_atoms_map[i] = len(atoms)-1
        placed.add(i)
        if len(frag) >= min_fragment_size:
            conf = get_atom_bond_fragment_conformer(mol,frag)
            if conf is not None:
                links = [(n,mol_to_atoms_map[j],estimate_bond_length(mol_syms[k],mol_syms[j],lengths)) for n,k in enumerate(frag)
                         for j in mol_neighbors[k] if j in placed and j not in frag and (j not in moving or j in relocated)]
                ignore_inds = [mol_to_atoms_map[j] for j in range(len(mol.atoms)) if j in mol_to_atoms_map and (j not in placed or j in frag)]
                fpos = place_atom_bond_fragment(atoms,[mol_syms[k] for k in frag],conf,0,atoms.positions[mol_to_atoms_map[i]],links,
                                                clash_factor=clash_factor,ignore_inds=ignore_inds,upper_side=surface)
                for k,p in zip(frag[1:],fpos[1:]):
                    if k in mol_to_atoms_map:
                        atoms.positions[mol_to_atoms_map[k]] = p
                        relocated.add(k)
                    else:
                        atoms.extend(Atoms(mol_syms[k],positions=[p]))
                        mol_to_atoms_map[k] = len(atoms)-1
                    placed.add(k)

    if surface:
        mid = get_slab_mid_plane(slab)
        below = sorted(int(mol_to_atoms_map[i]) for i in to_place if atoms.positions[mol_to_atoms_map[i],2] < mid)
        if below:
            #only set when not empty: extxyz writes an empty list as a bare "placed_below_slab=", which makes the next
            #header entry (pbc) its value on reading, so the structure would read back as periodic in every direction
            atoms.info["placed_below_slab"] = below
            logging.warning("added or repositioned atoms {} were placed below the slab mid-plane (z = {:.2f})".format(below,mid))

    def radii_sum(i,j):
        return covalent_radii[atomic_numbers[mol_syms[i]]] + covalent_radii[atomic_numbers[mol_syms[j]]]
    def pair(i,j):
        return {"ind1":int(mol_to_atoms_map[i]),"ind2":int(mol_to_atoms_map[j])}
    #every bond of mol not already in the slab (including bonds to added atoms) is pulled to its estimated length
    atom_bond_potentials = [dict(pair(i,j),k=k_bond,deq=float(estimate_bond_length(mol_syms[i],mol_syms[j],lengths)))
                            for i,j in sorted(mol_bonds - kept)]
    atom_retention_potentials = [dict(pair(i,j),k=k_retention,dmax=float(retention_factor*radii_sum(i,j) + retention_skin))
                                 for i,j in sorted(kept)]
    atom_repulsion_potentials = [dict(pair(i,j),k=k_repulsion,dmin=float(repulsion_factor*radii_sum(i,j) + repulsion_skin))
                                 for i,j in sorted(broken)]

    nonbonded_repulsion = {"k":k_nonbonded,"repulsion_factor":repulsion_factor,"repulsion_skin":repulsion_skin,
                           "bonded_pairs":[sorted([int(mol_to_atoms_map[i]),int(mol_to_atoms_map[j])]) for i,j in sorted(mol_bonds)]}

    potentials = {"atom_bond_potentials":atom_bond_potentials,"atom_repulsion_potentials":atom_repulsion_potentials,
                  "atom_retention_potentials":atom_retention_potentials,"nonbonded_repulsion":nonbonded_repulsion}

    return atoms,potentials,mol_to_atoms_map

def get_element_counts(symbols):
    """dictionary of the number of each element in symbols"""
    out = dict()
    for s in symbols:
        out[s] = out.get(s,0) + 1
    return out

def get_reference_slab_file(slab_dir):
    """the structure file of a reference slab folder: slab.xyz, or slab_init.xyz if there is no slab.xyz, None if neither exists"""
    for name in ["slab.xyz","slab_init.xyz"]:
        if os.path.exists(os.path.join(slab_dir,name)):
            return os.path.join(slab_dir,name)
    return None

def atom_bond_frozen_atoms_match(atoms,slab,cell_tol=1.0e-3,tol=0.1):
    """
    whether atoms and slab have the same frozen part: the same surface cell and fixed atoms (FixAtoms) of the same
    elements at the same positions up to a rigid translation (minimum image, within tol), ex: the same frozen bottom
    layers of a slab
    """
    fixed = sorted(get_fixed_atom_indices(atoms))
    slab_fixed = sorted(get_fixed_atom_indices(slab))
    if not np.allclose(slab.cell[:2],atoms.cell[:2],atol=cell_tol):
        return False
    if get_element_counts([atoms[i].symbol for i in fixed]) != get_element_counts([slab[i].symbol for i in slab_fixed]):
        return False
    if len(fixed) == 0:
        return True
    by_symbol = dict()
    for j in slab_fixed:
        by_symbol.setdefault(slab[j].symbol,[]).append(j)
    p0 = atoms.positions[fixed[0]]
    for j in by_symbol[atoms[fixed[0]].symbol]:
        shift = slab.positions[j] - p0
        if all(np.min(np.linalg.norm(get_mic_vectors(slab,atoms.positions[i]+shift,slab.positions[by_symbol[atoms[i].symbol]]),axis=1)) < tol
               for i in fixed):
            return True
    return False

def get_atom_bond_reference_problems(atoms,reference_slabs,tol=0.1):
    """
    degrees of freedom check for referencing a configuration (atoms) to reference slabs (ase Atoms objects): the
    configuration's frozen part must be that of one of the reference slabs (atom_bond_frozen_atoms_match: the same
    surface cell and fixed atoms of the same elements at the same positions up to a translation), so the same part of
    the system is frozen and the vibrations of the free atoms of the configuration and reference slabs describe the
    same region (get_free_atom_vibdata checks the vibrations cover every free atom)
    returns a list of descriptions of the problems found (empty if there are none)
    """
    if any(atom_bond_frozen_atoms_match(atoms,slab,tol=tol) for slab in reference_slabs):
        return []
    fixed = get_element_counts([atoms[i].symbol for i in get_fixed_atom_indices(atoms)])
    return ["the fixed atoms {} (their positions) or surface cell do not match the frozen atoms of any reference slab".format(fixed)]

def rank_atom_bond_starting_points(mol,structures,slab_mols=None,progress=None):
    """
    rank structures (ase Atoms objects, ex: input slabs and already optimized configurations) as starting points for
    building a 3D initial guess of the 2D atom-bond Molecule mol with get_atom_bond_3D_initial_guess
    only the structures whose element counts differ least from mol are considered (the mapping search can be very slow
    between unrelated frameworks), these are ranked by that difference and then by get_atom_bond_slab_map_cost of their
    best mapping (atoms to add, fixed atoms changing bonds, atoms below the slab mid-plane changing bonds, bond changes, ...)
    slab_mols: optional list of the structures' atom-bond Molecules (atoms_to_atom_bond_mol), entries that are None are
        filled in, so callers can reuse them (ex: when building guesses from the same structures)
    progress: optional function called with the index of each structure before it is mapped
    returns a list of (rank key, index into structures) sorted from best to worst, structures that cannot be mapped are left out
    """
    if slab_mols is None:
        slab_mols = [None]*len(structures)
    mol_counts = get_element_counts([a.element.symbol for a in mol.atoms])
    diffs = []
    for atoms in structures:
        c = get_element_counts(atoms.get_chemical_symbols())
        diffs.append(sum(abs(mol_counts.get(s,0)-c.get(s,0)) for s in set(mol_counts) | set(c)))
    min_diff = min(diffs,default=0)
    ranked = []
    for k,atoms in enumerate(structures):
        if diffs[k] != min_diff:
            continue
        try:
            if progress is not None:
                progress(k)
            if slab_mols[k] is None:
                slab_mols[k] = atoms_to_atom_bond_mol(atoms)
            mol_slab_map = get_atom_bond_slab_map(mol,atoms,slab_mol=slab_mols[k])
            ranked.append(((diffs[k],)+tuple(get_atom_bond_slab_map_cost(mol,atoms,slab_mols[k],mol_slab_map)),k))
        except Exception as e:
            logging.warning("could not map the configuration onto starting point {}: {}".format(k,e))
    return sorted(ranked)

def get_guard_rail_potentials(atoms,potentials,retention_factor=1.0,retention_skin=0.4,only_formed=False):
    """
    potentials that only keep the bonding of mol: bond potentials (new bonds pulled to an estimated length) are
    replaced by one sided retention potentials, so those bonds are only held within bonding distance
    (retention_factor*(sum of covalent radii) + retention_skin) while the repulsion and nonbonded repulsion potentials
    keep bonds that should not exist from forming, bond lengths are then left to the interatomic potential
    if only_formed just the bonds already within that distance in atoms are replaced
    """
    guard = deepcopy(potentials)
    bond_potentials = guard.pop("atom_bond_potentials",[])
    guard["atom_bond_potentials"] = []
    for p in bond_potentials:
        dmax = retention_factor*(covalent_radii[atoms.numbers[p["ind1"]]] + covalent_radii[atoms.numbers[p["ind2"]]]) + retention_skin
        if only_formed and atoms.get_distance(p["ind1"],p["ind2"],mic=True) > dmax:
            guard["atom_bond_potentials"].append(p)
        else:
            guard.setdefault("atom_retention_potentials",[]).append({"ind1":p["ind1"],"ind2":p["ind2"],"k":p["k"],"dmax":float(dmax)})
    return guard

def optimize_atom_bond_3D_initial_guess(atoms,potentials,software="MACECalculator",
                                        software_kwargs=None,constraints=None,opt_method="BFGS",fmax=0.05,steps=500,
                                        trajectory=None,guard_rails=True):
    """
    Optimize an initial guess from get_atom_bond_3D_initial_guess with a (machine learning) interatomic potential
    plus the spring potentials. Kept separate from get_atom_bond_3D_initial_guess so the optimizations can be run
    separately (ex: in their own jobs).
    The bond potentials pull new bonds to estimated lengths, which can be off by a few tenths of an Angstrom and
    distort the structure enough that a following unconstrained relaxation leaves a shallow target minimum, so if
    guard_rails new bonds already within bonding distance in atoms are only held there (see get_guard_rail_potentials)
    and a second optimization with only guard rail potentials follows, keeping the bonding while the interatomic
    potential sets the bond lengths.

    Args:
        atoms: ase Atoms object to optimize (not modified)
        potentials: dictionary of the potentials from get_atom_bond_3D_initial_guess (keyword arguments for SpringCalculator),
            entries can be removed to skip those potentials
        software: name of the ASE calculator as used by pynta (ex: "MACECalculator") or an ASE calculator object
        software_kwargs: keyword arguments for the calculator (ex: {"model_paths": ..., "device": "cpu"})
        constraints: list of ASE constraints or pynta constraint dictionaries, if None the constraints on atoms are kept
        opt_method: name of the ASE optimizer
        fmax, steps: optimizer convergence criteria and maximum number of steps
        trajectory: optional trajectory file path (both optimizations are written to it)
        guard_rails: if True hold new bonds already formed in atoms within bonding distance instead of pulling them to
            their estimated length and follow the spring optimization with one using get_guard_rail_potentials

    Returns:
        the optimized ase Atoms object and the remaining spring energy (of the guard rail potentials if used)
    """
    atoms = deepcopy(atoms)
    if constraints is not None:
        atoms.set_constraint([construct_constraint(c) if isinstance(c,dict) else c for c in constraints])

    if isinstance(software,str):
        calc = to_ase_software(software,software_kwargs if software_kwargs else dict())
    else:
        calc = software

    if guard_rails:
        stages = [get_guard_rail_potentials(atoms,potentials,only_formed=True),get_guard_rail_potentials(atoms,potentials)]
    else:
        stages = [potentials]
    for k,pots in enumerate(stages):
        atoms.calc = SumCalculator([calc,SpringCalculator(**pots)])
        opt = name_to_ase_opt(opt_method)(atoms,trajectory=trajectory,append_trajectory=k > 0)
        opt.run(fmax=fmax,steps=steps)

    Espring,_ = get_energy_forces_springs(atoms,**stages[-1])

    return atoms,Espring

def get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map,margin=0.0):
    """
    compare the bonding in a 3D structure against a 2D atom-bond Molecule
    returns the bonds (as sorted mol atom index pairs) in mol missing in atoms and the bonds in atoms missing in mol,
    leaving out the borderline contacts of atoms (get_atom_bond_borderline_bonds) if margin > 0
    """
    atoms_mol_map = {a:m for m,a in mol_to_atoms_map.items()}
    to_mol = lambda pairs: {tuple(sorted((atoms_mol_map[i],atoms_mol_map[j]))) for i,j in pairs}
    atoms_bonds = to_mol(get_atom_bond_graph_bonds(atoms))
    mol_bonds = get_atom_bond_mol_bonds(mol)
    borderline = to_mol(get_atom_bond_borderline_bonds(atoms,margin)) if margin else set()
    return sorted(mol_bonds - atoms_bonds - borderline),sorted(atoms_bonds - mol_bonds - borderline)
