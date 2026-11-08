import shutil
import os
import ase
from ase import Atoms 
from molecule.quantity import ScalarQuantity
from ase.utils.structure_comparator import SymmetryEquivalenceCheck
from ase.io import write, read
import ase.constraints
from ase.geometry import get_distances
from ase.calculators.mixing import SumCalculator
from copy import deepcopy
from importlib import import_module
import numpy as np
import copy
import json
import sys
import pickle
import tempfile
import subprocess

def sites_match(site1,site2,slab,tol=0.5):
    """determine if two sites match

    Args:
        site1 (dict): site dictionary for first site
        site2 (dict): site dictionary for second site
        slab (ase.Atoms): the ase.Atoms object for the slab the sites are on
        tol (float, optional): Distance tolerance defaults to 0.5 Angstroms.

    Returns:
        _type_: _description_
    """
    v,dist = get_distances([site1["position"]], [site2["position"]], cell=slab.cell, pbc=slab.pbc)
    if dist > tol:
        return False
    elif site1["site"] != site2["site"]:
        return False
    elif site1["morphology"] != site2["morphology"]:
        return False
    else:
        return True
    
def get_occupied_sites(struct,sites,nslab,allowed_site_dict=dict(),site_bond_cutoff=2.45,
                       site_bond_disruption_cutoff=0.5,cutoff_corrections={"ontop": 0.3}):
    """determine what sites are occupied by what atoms

    Args:
        struct (ase.Atoms): Atoms object for the structure
        sites (list): list of site dictionaries
        nslab (int): number of atoms in the surface
        allowed_site_dict (dict, optional): dictionary mapping atom index to a list of allowed (site,morphology) for that atom
        site_bond_cutoff (float, optional): _description_. Defaults to 2.5.

    Raises:
        ValueError: _description_

    Returns:
        _type_: _description_
    """
    occ_sites = []
    for i in range(nslab,len(struct)):
        pos = struct.positions[i]
        if i in allowed_site_dict.keys():
            allowed_sites = allowed_site_dict[i]
        else:
            allowed_sites = None
        siteout = None
        mindist = None
        for site in sites:
            if allowed_sites and (site["site"],site["morphology"]) not in allowed_sites: #skip disallowed sites
                continue
            v,dist = get_distances([site["position"]], [pos], cell=struct.cell, pbc=struct.pbc)
            if siteout is None:
                siteout = site
                mindist = dist
                n = v
            else:
                if dist < mindist:
                    mindist = dist
                    siteout = site
                    n = v
        
        if mindist is None:
            #print(i)
            #view(struct)
            raise ValueError
        
        if (siteout["site"] not in cutoff_corrections.keys() and mindist < site_bond_cutoff) or (siteout["site"] in cutoff_corrections.keys() and mindist < site_bond_cutoff + cutoff_corrections[siteout["site"]]):
            mindn = None
            for j in range(nslab,len(struct)): #check for site bond disruption by other adsorbed atoms
                if i == j:
                    continue
                else:
                    AB,ABdist = get_distances([struct.positions[j]], [pos], cell=struct.cell, pbc=struct.pbc)
                    x = np.dot(AB[0,0,:],n[0,0,:])
                    if x < 0: #this means our target atom is closer than the other atom, which is okay (for this atom)
                        continue
                    dn = np.linalg.norm(AB[0,0,:] - x/mindist**2*n[0,0,:])
                    if mindn is None:
                        mindn = dn
                    elif dn < mindn:
                        mindn = dn
                    
                
            if mindn is None or mindn > site_bond_disruption_cutoff:
                s = deepcopy(siteout)
                s["bonding_index"] = i
                s["bond_length"] = mindist
                occ_sites.append(s)
    
    return occ_sites

class SiteOccupationException(Exception):
    pass

def get_unique_sym(geoms):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of paths to .xyz or .traj files to compare

    Returns
    ________
    idx_list : list(str)
        a list with prefixes of all symmetrically distinct sites

    '''
    comparator = SymmetryEquivalenceCheck()

    good_adsorbates_atom_obj_list = []
    geos_out = []

    for geom in geoms:
        adsorbate_atom_obj = read(geom)
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints for comparison
        comparision = comparator.compare(
            adsorbate_atom_obj, good_adsorbates_atom_obj_list)

        if comparision is False:
            good_adsorbates_atom_obj_list.append(adsorbate_atom_obj)
            geos_out.append(geom)

    return geos_out

def get_unique_sym_indices(geoms):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of paths to .xyz or .traj files to compare

    '''
    comparator = SymmetryEquivalenceCheck()

    good_adsorbates_atom_obj_list = []
    geos_out = []

    for geom in geoms:
        adsorbate_atom_obj = read(geom)
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints before comparison
        comparision = comparator.compare(
            adsorbate_atom_obj, good_adsorbates_atom_obj_list)

        if comparision is False:
            good_adsorbates_atom_obj_list.append(adsorbate_atom_obj)
            geos_out.append(geom)

    indices = [geoms.index(g) for g in geos_out]

    return indices

def get_unique_sym_structs(geoms):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of Atoms objects to compare


    '''
    comparator = SymmetryEquivalenceCheck()

    geoms_copy = deepcopy(geoms)

    good_adsorbates_atom_obj_list = []
    geos_out = []

    for i,geom in enumerate(geoms_copy):
        adsorbate_atom_obj = geom
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints before comparison
        comparision = comparator.compare(
            adsorbate_atom_obj, good_adsorbates_atom_obj_list)

        if comparision is False:
            good_adsorbates_atom_obj_list.append(adsorbate_atom_obj)
            geos_out.append(geoms[i])

    return geos_out

def get_unique_sym_struct_indices(geoms):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of Atoms objects to compare


    '''
    comparator = SymmetryEquivalenceCheck()

    geoms_copy = deepcopy(geoms)

    good_adsorbates_atom_obj_list = []
    indices = []

    for i,geom in enumerate(geoms_copy):
        adsorbate_atom_obj = geom
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints before comparison
        comparision = comparator.compare(
            adsorbate_atom_obj, good_adsorbates_atom_obj_list)

        if comparision is False:
            good_adsorbates_atom_obj_list.append(adsorbate_atom_obj)
            indices.append(i)

    return indices

def get_unique_sym_struct_index_clusters(geoms):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of Atoms objects to compare


    '''
    comparator = SymmetryEquivalenceCheck()

    geoms_copy = deepcopy(geoms)

    good_adsorbates_atom_obj_list = []
    indices = []

    for i,geom in enumerate(geoms_copy):
        adsorbate_atom_obj = geom
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints before comparison
        comparison = None
        for j,adlist in enumerate(good_adsorbates_atom_obj_list):
            comparison = comparator.compare(adsorbate_atom_obj, [adlist[0]])
            ind = j
            if comparison:
                break
        else:
            comparison = False

        if comparison is False:
            good_adsorbates_atom_obj_list.append([adsorbate_atom_obj])
            indices.append([i])
        else:
            indices[ind].append(i)

    return indices

def filter_nonunique_TS_guess_indices(geoms,Es):
    ''' Check for the symmetry equivalent structures in the given files

    Parameters
    ___________
    geoms: list of paths to .xyz or .traj files to compare

    '''
    comparator = SymmetryEquivalenceCheck()

    good_adsorbates_atom_obj_list = []
    geos_out = []
    Esout = []

    for j,geom in enumerate(geoms):
        adsorbate_atom_obj = read(geom)
        adsorbate_atom_obj.set_constraint()
        adsorbate_atom_obj.pbc = True
        adsorbate_atom_obj.set_constraint() # Reset constraints before comparison
        for i,good_adsorbate in enumerate(good_adsorbates_atom_obj_list):
            comparison = comparator.compare(adsorbate_atom_obj,good_adsorbate)
            if comparison and Es[j] < Esout[i]:
                geos_out[i] = geom
                good_adsorbates_atom_obj_list[i] = adsorbate_atom_obj
                Esout[i] = Es[j]
                break
            elif comparison:
                break
        else:
            good_adsorbates_atom_obj_list.append(adsorbate_atom_obj)
            geos_out.append(geom)
            Esout.append(Es[j])

    return geos_out,Esout

def get_fmax(at):
    return np.max(np.abs([np.linalg.norm(at.get_forces()[i,:]) for i in range(at.get_forces().shape[0])]))

def name_to_ase_software(software_name,module_name=None):
    """
    go from software_name to the associated
    ASE calculator constructor
    """
    if isinstance(software_name,list):
        return [name_to_ase_software(x) for x in software_name]
    
    if module_name is None:
        module_name = software_name
        
    if software_name == "TBLite" or software_name == "XTB":
        module = import_module("tblite.ase")
        return getattr(module, "TBLite")
    elif software_name == "MACECalculator":
        module = import_module("mace.calculators.mace")
        return getattr(module, software_name)
    elif software_name == "TorchDFTD3Calculator":
        module = import_module("torch_dftd.torch_dftd3_calculator")
        return getattr(module, software_name)
    else:
        module = import_module("ase.calculators."+module_name.lower())
        return getattr(module, software_name)

def to_ase_software(object_name,software_kwargs,module_name=None):
    if module_name is None:
        module_name = object_name
    
    software_kwargs = copy.deepcopy(software_kwargs)
    software = name_to_ase_software(object_name,module_name=module_name)
    
    if not isinstance(software,list):
        for k,v in software_kwargs.items():
            if isinstance(v,dict) and "type" in v.keys():
                typ = v["type"]
                dv = {k:v for k,v in v.items() if k != "type"}
                software_kwargs[k] = to_ase_software(typ,dv,module_name=module_name)
        
        return software(**software_kwargs) 
    else:
       return SumCalculator([to_ase_software(object_name[i],software_kwargs[i],module_name=module_name[i]) if module_name is not None else to_ase_software(object_name[i],software_kwargs[i]) for i in range(len(object_name))])

def name_to_ase_opt(opt_name):
    """
    go from the optimizer name to the
    ASE optimizer
    """
    module = import_module("ase.optimize")
    return getattr(module, opt_name)

def clean_pynta_path(path,save_initial_guess=True):
    if save_initial_guess:
        for p in os.listdir(path):
            if p[:2] == "TS": #delete TSs
                shutil.rmtree(os.path.join(path,p))
            elif p == "Adsorbates":
                for ad in os.listdir(os.path.join(path,p)):
                    if ad == ".DS_Store":
                        os.remove(os.path.join(path,p,ad))
                        continue
                    for ind in os.listdir(os.path.join(path,p,ad)):
                        if ind == "info.json":
                            continue
                        elif ind.isdigit():
                            for file in os.listdir(os.path.join(path,p,ad,ind)):
                                if not "_init.xyz" in file:
                                    pa = os.path.join(path,p,ad,ind,file)
                                    if os.path.isdir(pa):
                                        shutil.rmtree(pa)
                                    else:
                                        os.remove(pa)
                        else:
                            os.remove(os.path.join(path,p,ad,ind))
    else:
         for p in os.listdir(path):
            if p[:2] == "TS" or p == "Adsorbates": #delete TSs
                shutil.rmtree(os.path.join(path,p))
    
    if os.path.exists(os.path.join(path,"reaction_library")):
        shutil.rmtree(os.path.join(path,"reaction_library"))
    if os.path.exists(os.path.join(path,"thermo_library.py")):
        os.remove(os.path.join(path,"thermo_library.py"))

def construct_constraint(d):
    """
    construct a constrain from a dictionary that is the input to the constraint
    constructor plus an additional "type" key that indices the name of the constraint
    returns the constraint
    """
    constraint_dict = copy.deepcopy(d)
    constructor = getattr(ase.constraints,constraint_dict["type"])
    del constraint_dict["type"]
    return constructor(**constraint_dict)

def to_dict(self):
    out_dict = dict()
    attrs = [attr for attr in dir(self) if not attr.startswith("_")]
    for attr in attrs:
        val = getattr(self,attr)
    
        if not isinstance(val,list) and not isinstance(val,np.ndarray) and not isinstance(val,dict) and callable(val):
            continue
        
        try:
            json.dumps(val)
            out_dict[attr] = val 
            assert not isinstance(val,np.ndarray)
        except:
            if isinstance(val, ScalarQuantity):
                out_dict[attr] = {
                "class": val.__class__.__name__,
                "value": val.value,
                "units": val.units,
                "uncertainty": val.uncertainty,
                "uncertainty_type": val.uncertainty_type,
            }
            elif isinstance(val, Atoms):
                new_dict = val.todict()
                new_dict["class"] = val.__class__.__name__
                out_dict[attr] = new_dict
            else:
                out_dict[attr] = to_dict
                
    return out_dict

class CallTimeLimitError(Exception):
    """raised by call_with_time_limit when the call does not finish in time"""
    pass

def call_with_time_limit(func,args=(),kwargs=None,time_limit=None):
    """
    call func(*args,**kwargs) in a separate Python process and return its result, killing the process and raising
    CallTimeLimitError if it takes longer than time_limit seconds (None: no limit); unlike signal based limits this also
    stops compiled code that never returns to the interpreter (ex: the VF2 graph matching of the molecule package)
    func must be importable from its module by its name and its arguments and result picklable, an exception raised by
    func is raised again here
    """
    kwargs = kwargs if kwargs else dict()
    with tempfile.TemporaryDirectory() as d:
        fin,fout = os.path.join(d,"in.pkl"),os.path.join(d,"out.pkl")
        with open(fin,"wb") as f:
            pickle.dump((func.__module__,func.__qualname__,args,kwargs),f)
        try:
            p = subprocess.run([sys.executable,"-c","from pynta.utils import call_from_files; call_from_files({!r},{!r})".format(fin,fout)],
                               capture_output=True,text=True,timeout=time_limit)
        except subprocess.TimeoutExpired:
            raise CallTimeLimitError("{} did not finish within {} s".format(func.__qualname__,time_limit))
        if not os.path.exists(fout):
            raise RuntimeError("{} failed in its process: {}".format(func.__qualname__,p.stderr.strip()[-2000:]))
        with open(fout,"rb") as f:
            ok,value = pickle.load(f)
    if not ok:
        raise value
    return value

def call_from_files(fin,fout):
    """the child side of call_with_time_limit: call the function described in the pickle fin and pickle (ok, result or exception) to fout"""
    with open(fin,"rb") as f:
        module,name,args,kwargs = pickle.load(f)
    func = import_module(module)
    for part in name.split("."):
        func = getattr(func,part)
    try:
        out = (True,func(*args,**kwargs))
    except Exception as e:
        out = (False,e)
    try:
        data = pickle.dumps(out)
    except Exception:
        data = pickle.dumps((False,RuntimeError(repr(out[1]))))
    with open(fout,"wb") as f:
        f.write(data)
