from pynta.tasks import *
from pynta.transitionstate import get_atom_bond_starting_points, iter_referenceable_atom_bond_guesses, get_atom_bond_mol_map
from pynta.mol import get_adsorbate, generate_unique_site_additions, get_name,generate_unique_placements
from pynta.adsorbate import generate_adsorbate_guesses
from pynta.coveragedependence import *
from pynta.postprocessing import get_element_counts, get_atom_bond_reference_coefficients, read_atom_bond_reference_slab
from molecule.molecule import Molecule
import ase.build
from ase.io import read, write
from ase import Atoms, Atom
from ase.calculators.singlepoint import SinglePointCalculator
from acat.adsorption_sites import SlabAdsorptionSites
from acat.adsorbate_coverage import SlabAdsorbateCoverage
from acat.settings import site_heights, adsorbate_molecule
import os
import time
import yaml
from copy import deepcopy
import numpy as np
from pynta.calculator import get_lattice_parameters
from fireworks import LaunchPad, Workflow
from fireworks.queue.queue_launcher import rapidfire as rapidfirequeue
from fireworks.features.multi_launcher import launch_multiprocess
from fireworks.utilities.fw_serializers import load_object_from_file
from fireworks.core.rocket_launcher import rapidfire
from fireworks.core.fworker import FWorker
import fireworks.fw_config
import logging

#logger
logger = logging.getLogger(__name__)
logging.basicConfig(filename='pynta.log', level=logging.INFO)

def sort_slab_bottom_to_top(slab,layers):
    """
    reorder slab layers so the bottom layer comes first
    the "freeze up to N" constraints assume this ordering, but some ase builders (ex: fcc211) list the top layer first
    atoms are treated as layers-many equal sized blocks ordered by mean z, the order within each block is kept
    so small z shifts within a layer from optimization never trigger a reorder
    energy, forces and other calculator results are carried over to the reordered slab
    returns the reordered slab and whether the order changed
    """
    nslab = len(slab)
    if nslab % layers != 0:
        logger.warning('slab has {} atoms which is not divisible into {} layers, not reordering'.format(nslab,layers))
        return slab,False
    blocks = np.arange(nslab).reshape(layers,nslab//layers)
    block_z = slab.positions[blocks,2].mean(axis=1)
    block_order = np.argsort(block_z,kind="stable")
    if np.array_equal(block_order,np.arange(layers)):
        return slab,False
    order = blocks[block_order].flatten()
    new_slab = slab[order]
    if slab.calc is not None and slab.calc.results:
        results = {k: (v[order] if isinstance(v,np.ndarray) and v.ndim > 0 and len(v) == nslab else v)
                   for k,v in slab.calc.results.items()}
        new_slab.calc = SinglePointCalculator(new_slab,**results)
    return new_slab,True


class Pynta:
    def __init__(self,path,rxns_file,surface_type,metal,label,launchpad_path=None,fworker_path=None,
        vacuum=8.0,repeats=(3,3,4),slab_path=None,software="Espresso", pbc=(True,True,False),socket=False,queue=False,njobs_queue=0,a=None,
        software_kwargs={'kpts': (3, 3, 1), 'tprnfor': True, 'occupations': 'smearing',
                            'smearing':  'marzari-vanderbilt',
                            'degauss': 0.01, 'ecutwfc': 40, 'nosym': True,
                            'conv_thr': 1e-6, 'mixing_mode': 'local-TF',
                            "pseudopotentials": {"Cu": 'Cu.pbe-spn-kjpaw_psl.1.0.0.UPF',"H": 'H.pbe-kjpaw_psl.1.0.0.UPF',"O": 'O.pbe-n-kjpaw_psl.1.0.0.UPF',"C": 'C.pbe-n-kjpaw_psl.1.0.0.UPF',"N": 'N.pbe-n-kjpaw_psl.1.0.0.UPF',
                            }, },
        software_kwargs_gas=None,
        TS_opt_software_kwargs=None,
        harm_f_software="TBLite",
        harm_f_software_kwargs={"method": "GFN1-xTB","verbosity":0},
        irc_mode="fixed", #choose irc mode: 'skip', 'relaxed', 'fixed'
        lattice_opt_software_kwargs={'kpts': (25,25,25), 'ecutwfc': 70, 'degauss':0.02, 'mixing_mode': 'plain'},
        reset_launchpad=False,queue_adapter_path=None,num_jobs=25,max_num_hfsp_opts=None,#max_num_hfsp_opts is mostly for fast testing
        Eharmtol=3.0,Eharmfiltertol=30.0,Nharmmin=5,frozen_layers=2,fmaxopt=0.05,fmaxirc=0.1,c=None,
        surrogate_metal=None,sites=None,site_adjacency=None,nprocs_harm=1,postprocess=True,
        calculate_thermodynamic_references=True):

        if isinstance(software,list): #SumCalculator
            assert len(software) == len(software_kwargs)
            assert len(software) == len(software_kwargs_gas)
        if isinstance(harm_f_software,list): #SumCalculator
            assert len(harm_f_software) == len(harm_f_software_kwargs)
            
        self.surface_type = surface_type
        if launchpad_path:
            launchpad = LaunchPad.from_file(launchpad_path)
        else:
            launchpad = LaunchPad()

        if reset_launchpad:
            launchpad.reset('', require_password=False)
        self.launchpad = launchpad
        self.slab_path = slab_path
        self.vacuum = vacuum
        self.a = a
        self.pbc = pbc
        self.c = c
        self.software = software
        self.socket = socket
        self.repeats = repeats
        self.path = os.getcwd() if path is None else path
        self.facet = metal + surface_type
        self.fws = []
        self.metal = metal
        if surrogate_metal is None:
            self.surrogate_metal = metal
        else:
            self.surrogate_metal = surrogate_metal
        self.adsorbate_fw_dict = dict()
        self.software_kwargs = software_kwargs
        self.irc_mode = irc_mode

        self.harm_f_software = harm_f_software
        self.harm_f_software_kwargs = harm_f_software_kwargs
        self.nprocs_harm = nprocs_harm 
        
        if not isinstance(software,list):
            if software.lower() == 'vasp':
                self.pbc = (True,True,True)
        else:
            if any(s.lower() == 'vasp' for s in software):
                self.pbc = (True,True,True)

        if software_kwargs_gas:
            self.software_kwargs_gas = software_kwargs_gas
        else:
            self.software_kwargs_gas = deepcopy(software_kwargs)
            self.software_kwargs_gas["kpts"] = 'gamma'
            self.software_kwargs_gas["smearing"] = 'gauss'
            self.software_kwargs_gas["degauss"] = 0.005
            self.software_kwargs_gas["mixing_beta"] = 0.2
            self.software_kwargs_gas["mixing_ndim"] = 10

        self.software_kwargs_TS = deepcopy(software_kwargs)
        if TS_opt_software_kwargs:
            for key,val in TS_opt_software_kwargs.items():
                self.software_kwargs_TS[key] = val

        self.lattice_opt_software_kwargs = deepcopy(software_kwargs)
        if self.slab_path is None and lattice_opt_software_kwargs:
            if not isinstance(lattice_opt_software_kwargs,list):
                for key,val in lattice_opt_software_kwargs.items():
                    self.lattice_opt_software_kwargs[key] = val
            else:
                self.lattice_opt_software_kwargs = [dict() for i in range(len(lattice_opt_software_kwargs))]
                for i in range(len(lattice_opt_software_kwargs)):
                    for key,val in lattice_opt_software_kwargs[i].items():
                        self.lattice_opt_software_kwargs[i][key] = val

        self.queue = queue
        self.fworker = None
        self.qadapter = None
        if fworker_path:
            self.fworker = FWorker.from_file(fworker_path)
        else:
            self.fworker = FWorker()

        self.rxns_file = rxns_file
        with open(self.rxns_file,'r') as f:
            targets = yaml.safe_load(f)
        rxns_list = []
        spcs_list = []
        for v in targets:
            if "reactant" in v.keys():
                rxns_list.append(v)
            else:
                spcs_list.append(v)
                
        for i,r in enumerate(rxns_list):
            r["index"] = i
        
        self.rxns_list = rxns_list
        self.spcs_list = spcs_list
        
        self.slab = read(self.slab_path) if self.slab_path else None
        if self.slab is not None:
            self.slab,reordered = sort_slab_bottom_to_top(self.slab,self.repeats[2])
            if reordered: #tasks read the slab from slab_path so it must be written in the sorted order
                self.slab_path = os.path.join(self.path,"slab.xyz")
                os.makedirs(self.path,exist_ok=True)
                write(self.slab_path,self.slab)
                logger.info('Reordered slab atoms bottom to top and wrote to {}'.format(self.slab_path))
        self.njobs_queue = njobs_queue
        self.num_jobs = num_jobs
        self.label = label
        if queue:
            self.qadapter = load_object_from_file(queue_adapter_path)
        if self.slab_path is None:
            self.nslab = int(np.prod(np.array(self.repeats)))
        else:
            self.nslab = len(read(self.slab_path))
        self.layers = self.repeats[2]
        self.frozen_layers = frozen_layers
        self.freeze_ind = int((self.nslab/self.layers)*self.frozen_layers)
        self.mol_dict = None
        self.Eharmtol = Eharmtol
        self.Eharmfiltertol = Eharmfiltertol
        self.Nharmmin = Nharmmin
        self.max_num_hfsp_opts = max_num_hfsp_opts
        self.fmaxopt = fmaxopt
        self.fmaxirc = fmaxirc

        self.sites = sites
        self.site_adjacency = site_adjacency
        
        self.postprocess = postprocess
        self.calculate_thermodynamic_references = calculate_thermodynamic_references

        logger.info('Pynta class is initiated')

    def generate_slab(self,skip_launch=False):
        """
        generates and optimizes a small scale slab that can be scaled to a large slab as needed
        optimization occurs through fireworks and this process waits until the optimization is completed
        """
        slab_type = getattr(ase.build,self.surface_type)
        #optimize the lattice constant
        if self.a is None:
            a = get_lattice_parameters(self.metal,self.surface_type,self.software,self.lattice_opt_software_kwargs)
            print("computed lattice constants of: {} Angstroms".format(a))
            if isinstance(a,float):
                self.a = a
            else:
                self.a = a[0]
                self.c = a[1]
        
        logger.info('Construct slab with optimal lattice constant')
        #construct slab with optimial lattice constant
        if self.c:
            slab = slab_type(symbol=self.metal,size=self.repeats,a=self.a,vacuum=self.vacuum,c=self.c)
        else:
            slab = slab_type(symbol=self.metal,size=self.repeats,a=self.a,vacuum=self.vacuum)
        slab,_ = sort_slab_bottom_to_top(slab,self.layers)
        slab.pbc = self.pbc
        write(os.path.join(self.path,"slab_init.xyz"),slab)
        self.slab_path = os.path.join(self.path,"slab.xyz")
        if self.software != "XTB":
            fwslab = optimize_firework(os.path.join(self.path,"slab_init.xyz"),self.software,"slab",
                opt_method="BFGSLineSearch",socket=self.socket,software_kwargs=self.software_kwargs,
                run_kwargs={"fmax" : self.fmaxopt},out_path=os.path.join(self.path,"slab.xyz"),constraints=["freeze up to {}".format(self.freeze_ind)],priority=1000)
            wfslab = Workflow([fwslab], name=self.label+"_slab")
            self.launchpad.add_wf(wfslab)
            if skip_launch:
                return
            self.launch(single_job=True)
            while not os.path.exists(self.slab_path): #wait until slab optimizes, this is required anyway and makes the rest of the code simpler
                time.sleep(1)
            self.slab = read(self.slab_path)
        else: #testing
            self.slab = slab
            write(self.slab_path,slab)

    def analyze_slab(self):
        full_slab = self.slab
        
        if self.sites is None:
            logging.info("Attempting to automatically detect sites based on metal and facet using ACAT")
            cas = SlabAdsorptionSites(full_slab, self.surface_type,allow_6fold=False,composition_effect=False,
                            label_sites=True,
                            surrogate_metal=self.surrogate_metal)
            self.sites = cas.get_sites()
            self.site_adjacency = cas.get_neighbor_site_list()
        else:
            assert self.site_adjacency is not None 
            
        unique_site_lists,unique_site_pairs_lists,single_site_bond_params_lists,double_site_bond_params_lists = generate_unique_placements(full_slab,self.sites)

        self.single_site_bond_params_lists = single_site_bond_params_lists
        self.single_sites_lists = unique_site_lists
        self.double_site_bond_params_lists = double_site_bond_params_lists
        self.double_sites_lists = unique_site_pairs_lists

    def generate_mol_dict(self):
        """
        generates all unique Molecule objects based on the reactions and generates a dictionary
        mapping smiles to each unique Molecule object
        also updates self.rxns_list and self.spcs_list with addtional useful information for each reaction
        """
        if self.calculate_thermodynamic_references: #force inclusion of H2, H2O, CH4 and NH3 for thermochemistry referencing
            mols = [Molecule().from_smiles(sm) for sm in ["[H][H]","O","C","N"]]
        else:
            mols = []
        
        for r in self.spcs_list:
            mol = Molecule().from_adjacency_list(r["molecule"])
            mol.multiplicity = mol.get_radical_count() + 1
            mols.append(mol)
        
        for r in self.rxns_list:
            r["reactant_mols"] = []
            r["product_mols"] = []
            react = Molecule().from_adjacency_list(r["reactant"])
            prod = Molecule().from_adjacency_list(r["product"])
            react.clear_labeled_atoms()
            prod.clear_labeled_atoms()
            for mol in react.split():
                mol.multiplicity = mol.get_radical_count() + 1
                if not mol.is_surface_site():
                    mols.append(mol)
                    r["reactant_mols"].append(mol)
            for mol in prod.split():
                mol.multiplicity = mol.get_radical_count() + 1
                if not mol.is_surface_site():
                    mols.append(mol)
                    r["product_mols"].append(mol)

        unique_mols = []
        for mol in mols:
            for m in unique_mols:
                if mol.is_isomorphic(m):
                    break
            else:
                unique_mols.append(mol)

        for mol in unique_mols:
            mol.multiplicity = mol.get_radical_count() + 1

        mol_dict = {get_name(mol):mol for mol in unique_mols}
        self.mol_dict = mol_dict
        self.name_to_adjlist_dict = {sm:mol.to_adjacency_list() for sm,mol in mol_dict.items()}


        for r in self.rxns_list:
            r["reactant_names"] = []
            r["product_names"] = []

            for i,rmol in enumerate(r["reactant_mols"]):
                for sm,mol in mol_dict.items():
                    if mol is rmol or mol.is_isomorphic(rmol,save_order=True):
                        r["reactant_mols"][i] = mol
                        r["reactant_names"].append(sm)
                        break
                else:
                    print("rmol")
                    print(rmol.to_adjacency_list())
                    raise ValueError

            for i,rmol in enumerate(r["product_mols"]):
                for sm,mol in mol_dict.items():
                    if mol is rmol or mol.is_isomorphic(rmol,save_order=True):
                        r["product_mols"][i] = mol
                        r["product_names"].append(sm)
                        break
                else:
                    print("rmol")
                    print(rmol.to_adjacency_list())
                    raise ValueError

            r["reactant_mols"] = [x.to_adjacency_list() for x in r["reactant_mols"]]
            r["product_mols"] = [x.to_adjacency_list() for x in r["product_mols"]]

    def setup_adsorbates(self):
        """
        Generates initial guess geometries for adsorbates and gas phase species
        Generates maps connecting the molecule objects with these adsorbates
        """
        self.adsorbate_fw_dict = dict()
        for sm,mol in self.mol_dict.items():
            if len(mol.get_surface_sites()) > 0:
                software_kwargs = deepcopy(self.software_kwargs)
                if self.software != "XTB" and self.software != "TBLite":
                    opt_constraints = ["freeze up to {}".format(self.freeze_ind)]
                else:
                    opt_constraints = ["freeze up to "+str(self.nslab)]
                vib_constraints = ["freeze up to "+str(self.nslab)]
                vib_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":software_kwargs,
                                "constraints": ["freeze up to "+str(self.nslab)]}
            else: #gas phase
                software_kwargs = deepcopy(self.software_kwargs_gas)
                opt_constraints = []
                vib_constraints = []
                if len([a for a in mol.atoms if not a.is_surface_site()]) == 1 and self.software == "Espresso": #monoatomic species
                    software_kwargs["command"] = software_kwargs["command"].replace("< PREFIX.pwi > PREFIX.pwo","-ndiag 1 < PREFIX.pwi > PREFIX.pwo")
                    
                vib_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":software_kwargs,
                            "constraints": []}
    
            adest_task = MolecularAdsorbateEstimate({"mol": mol.to_adjacency_list(),"mol_name": sm, "slab_path": self.slab_path,"repeats": self.repeats,
                    "path": self.path,"metal": self.metal,"facet": self.surface_type, "sites": self.sites, "site_adjacency": {str(k):v for k,v in self.site_adjacency.items()},
                    "single_site_bond_params_lists": self.single_site_bond_params_lists, "single_sites_lists": self.single_sites_lists,
                    "double_site_bond_params_lists": self.double_site_bond_params_lists, "double_sites_lists": self.double_sites_lists,
                    "spawn_jobs": True, "vib_obj_dict": vib_obj_dict, 
                    "nslab":self.nslab,"Eharmtol":self.Eharmtol,"Eharmfiltertol":self.Eharmfiltertol,"Nharmmin": self.Nharmmin,"pbc": self.pbc,
                    "harm_f_software": self.harm_f_software, "harm_f_software_kwargs": self.harm_f_software_kwargs,
                    "opt_software": self.software,
                    "opt_software_kwargs": software_kwargs,
                    "opt_constraints": opt_constraints,
                    "vib_constraints": vib_constraints,"fmaxopt": self.fmaxopt,"socket": self.socket,"nprocs": self.nprocs_harm,
                    "postprocess": self.postprocess,
                     })
            
            fw = Firework([adest_task],parents=[],name="Adguess"+sm,spec={"_priority": 10})
            self.adsorbate_fw_dict[sm] = fw
            self.fws.append(fw)

    def generate_atom_maps(self):
        gratom_to_molecule_atom_maps = dict()
        gratom_to_molecule_surface_atom_maps = dict()
        for sm,mol in self.mol_dict.items():
            ads,mol_to_atoms_map = get_adsorbate(mol)
            
            gratom_to_molecule_atom_maps[sm] = {val:key for key,val in mol_to_atoms_map.items()}

            surf_index_atom_map = dict()
            for i,atm in enumerate(mol.atoms):
                if atm.is_bonded_to_surface():
                    surf_index_atom_map[mol_to_atoms_map[i]] = i

            gratom_to_molecule_surface_atom_maps[sm] = surf_index_atom_map

        self.gratom_to_molecule_atom_maps = gratom_to_molecule_atom_maps
        self.gratom_to_molecule_surface_atom_maps = gratom_to_molecule_surface_atom_maps

    def setup_transition_states(self,adsorbates_finished=False):
        """
        Sets up fireworks to generate and filter a set of TS estimates, optimize each unique TS estimate,
        and run vibrational and IRC calculations on the each unique final transition state
        Note the vibrational and IRC calculations are launched at the same time
        """
        if self.software != "XTB" and self.software != "TBLite":
            opt_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":self.software_kwargs_TS,
                "run_kwargs": {"fmax" : self.fmaxopt, "steps" : 70},"constraints": ["freeze up to {}".format(self.freeze_ind)],"sella":True,"order":1,}
        else:
            opt_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":self.software_kwargs_TS,
                "run_kwargs": {"fmax" : 0.02, "steps" : 70},"constraints": ["freeze up to "+str(self.nslab)],"sella":True,"order":1,}
        
        vib_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":self.software_kwargs,
                "constraints": ["freeze up to "+str(self.nslab)]}

        #logging.info
        logger.info(f"================= IRC mode is: {self.irc_mode} =======================")
        #pass through 
        
        for i,rxn in enumerate(self.rxns_list):
            #if irc_mode is "fixed" freeze all slab and conduct MolecularTSEstimate. 
            if self.irc_mode == "fixed":
                IRC_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":self.software_kwargs,
                    "run_kwargs": {"fmax" : self.fmaxirc, "steps" : 70},"constraints": ["freeze up to "+str(self.nslab)]}

            elif self.irc_mode == "relaxed":
                IRC_obj_dict = {"software":self.software,"label":"prefix","socket":self.socket,"software_kwargs":self.software_kwargs,
                    "run_kwargs": {"fmax" : self.fmaxirc, "steps" : 70},"constraints": ["freeze up to {}".format(self.freeze_ind)]}
        # if irc_mode = "skip" : do not conduct IRC
            else:
                logger.info("Skip IRC: IRC is not conducted")
                IRC_obj_dict = {}
                pass

            ts_path = os.path.join(self.path,"TS"+str(i))
            os.makedirs(ts_path)
            ts_task = MolecularTSEstimate({"rxn": rxn,"ts_path": ts_path,"slab_path": self.slab_path,"adsorbates_path": os.path.join(self.path,"Adsorbates"),
                    "rxns_file": self.rxns_file,"path": self.path,"metal": self.metal,"facet": self.surface_type, "sites": self.sites, "site_adjacency": {str(k):v for k,v in self.site_adjacency.items()},
                    "out_path": ts_path, "irc_mode": self.irc_mode,
                    "spawn_jobs": True, "opt_obj_dict": opt_obj_dict, "vib_obj_dict": vib_obj_dict, "IRC_obj_dict": IRC_obj_dict,
                    "nprocs": 48, "name_to_adjlist_dict": self.name_to_adjlist_dict,
                    "gratom_to_molecule_atom_maps":{sm: {str(k):v for k,v in d.items()} for sm,d in self.gratom_to_molecule_atom_maps.items()},
                    "gratom_to_molecule_surface_atom_maps":{sm: {str(k):v for k,v in d.items()} for sm,d in self.gratom_to_molecule_surface_atom_maps.items()},
                    "nslab":self.nslab,"Eharmtol":self.Eharmtol,"Eharmfiltertol":self.Eharmfiltertol,"Nharmmin":self.Nharmmin,
                    "max_num_hfsp_opts":self.max_num_hfsp_opts, "surrogate_metal":self.surrogate_metal,
                    "harm_f_software": self.harm_f_software, "harm_f_software_kwargs": self.harm_f_software_kwargs, "nprocs": self.nprocs_harm,
                    "postprocess": self.postprocess, "repeats": self.repeats})
            reactants = rxn["reactant_names"]
            products = rxn["product_names"]
            parents = []
            if not adsorbates_finished:
                for m in reactants+products:
                    parents.append(self.adsorbate_fw_dict[m])
                
            fw = Firework([ts_task],parents=parents,name="TS"+str(i)+"est",spec={"_allow_fizzled_parents": True,"_priority": 10})
            self.fws.append(fw)

    def launch(self,single_job=False):
        """
        Call appropriate rapidfire function
        """
        if self.queue:
            rapidfirequeue(self.launchpad,self.fworker,self.qadapter,njobs_queue=self.njobs_queue,nlaunches="infinite")
        elif not self.queue and (self.num_jobs == 1 or single_job):
            rapidfire(self.launchpad,self.fworker,nlaunches="infinite")
        else:
            launch_multiprocess(self.launchpad,self.fworker,"INFO","infinite",self.num_jobs,5)

    def execute(self,calculate_adsorbates=True,
                calculate_transition_states=True,launch=True):
        """
        generate and launch a Pynta Fireworks Workflow
        if calculate_adsorbates is true generates firework jobs for adsorbates, otherwise assumes they are not needed
        if calculate_transition_states is true generates fireworks jobs for transition states, otherwise assumes they are not needed
        if launch is true launches the fireworks workflow in infinite mode...this generates a process that will continue to spawn jobs
        if launch is false the Fireworks workflow is added to the launchpad, where it can be launched separately using fireworks commands
        """
        if self.slab_path is None: #handle slab
            self.generate_slab()

        self.analyze_slab()
        self.generate_mol_dict()
        self.generate_atom_maps()

        #adsorbate optimization
        if calculate_adsorbates:
            self.setup_adsorbates()

        if calculate_transition_states:
            #setup transition states
            self.setup_transition_states(adsorbates_finished=(not calculate_adsorbates))

        if len(self.fws) > 1000 and ((not calculate_adsorbates and calculate_transition_states) or (calculate_adsorbates and not calculate_transition_states)):
            for i,fw in enumerate(self.fws): #this size is difficult for fireworks so split up into individual independent workflows
                wf = Workflow([fw],name=self.label+"-"+str(i))
                self.launchpad.add_wf(wf)
        else:
            wf = Workflow(self.fws, name=self.label)
            self.launchpad.add_wf(wf)
            

        if launch:
            self.launch()


class CoverageDependence:
    def __init__(self,path,metal,surface_type,repeats,pynta_run_directory,software,software_kwargs,label,sites,site_adjacency,coad_stable_sites,adsorbates=[],transition_states=dict(),coadsorbates=[],
                 max_dist=3.0,frozen_layers=2,fmaxopt=0.05,Ncalc_per_iter=6,TS_opt_software_kwargs=None,launchpad_path=None,
                 fworker_path=None,queue=False,njobs_queue=0,reset_launchpad=False,queue_adapter_path=None,
                 num_jobs=25,surrogate_metal=None,concern_energy_tol=None,max_iters=np.inf,imag_freq_max=150.0):
        self.path = path
        self.metal = metal
        self.repeats = repeats
        self.nslab = np.product(repeats)
        self.pynta_run_directory = pynta_run_directory
        self.pairs_directory = os.path.join(self.path,"pairs")
        self.slab_path = os.path.join(self.pynta_run_directory,"slab.xyz")
        self.adsorbates_path = os.path.join(self.pynta_run_directory,"Adsorbates")
        self.coad_stable_sites = coad_stable_sites
        self.software = software
        self.software_kwargs = software_kwargs
        self.surface_type = surface_type
        self.facet = metal + surface_type
        self.sites = sites
        self.site_adjacency = site_adjacency
        self.Ncalc_per_iter = Ncalc_per_iter
        self.software_kwargs_TS = deepcopy(software_kwargs)
        self.concern_energy_tol = concern_energy_tol
        if TS_opt_software_kwargs:
            for key,val in TS_opt_software_kwargs.items():
                self.software_kwargs_TS[key] = val
        
        self.adsorbates = adsorbates
        self.transition_states = transition_states
        self.coadsorbates = coadsorbates
        self.max_dist = max_dist
        self.frozen_layers = frozen_layers
        self.layers = self.repeats[2]
        self.freeze_ind = int((self.nslab/self.layers)*self.frozen_layers)
        self.fmaxopt = fmaxopt
        self.label = label
        self.max_iters = max_iters
        self.imag_freq_max = imag_freq_max
        
        if launchpad_path:
            launchpad = LaunchPad.from_file(launchpad_path)
        else:
            launchpad = LaunchPad()

        if reset_launchpad:
            launchpad.reset('', require_password=False)
        self.launchpad = launchpad
        
        self.fworker_path = fworker_path
        if fworker_path:
            self.fworker = FWorker.from_file(fworker_path)
        else:
            self.fworker = FWorker()
            
        self.queue = queue
        self.njobs_queue = njobs_queue
        self.reset_launchpad = reset_launchpad
        if queue:
            self.qadapter = load_object_from_file(queue_adapter_path)
        self.num_jobs = num_jobs
        
        if surrogate_metal is None:
            self.surrogate_metal = metal
        else:
            self.surrogate_metal = surrogate_metal 
            
        self.pairs_fws = []
        self.fws = []
        
    def setup_pairs_calculations(self):
        tsdirs = [os.path.join(self.pynta_run_directory,t,ind) for t,ind in self.transition_states.items()]
        outdirs_ad,outdirs_ts = setup_pair_opts_for_rxns(self.path,self.pynta_run_directory,self.adsorbates,tsdirs,self.coadsorbates,self.surrogate_metal,self.surface_type,self.sites,self.site_adjacency,
                                                         max_dist=self.max_dist,imag_freq_max=self.imag_freq_max)
        
        for d in outdirs_ad:
            fwopt = optimize_firework(d,
                            self.software,"weakopt",
                            opt_method="MDMin",opt_kwargs={'dt': 0.05,"trajectory": "weakopt.traj"},software_kwargs=self.software_kwargs,order=0,
                            run_kwargs={"fmax" : 0.5, "steps" : 30},parents=[],
                              constraints=["freeze up to {}".format(self.freeze_ind)],
                            ignore_errors=True, metal=self.metal, facet=self.surface_type, priority=3)
            fwopt2 = optimize_firework(os.path.join(os.path.split(d)[0],"weakopt.xyz"),
                            self.software,"out",
                            opt_method="QuasiNewton",opt_kwargs={"trajectory": "out.traj"},software_kwargs=self.software_kwargs,order=0,
                            run_kwargs={"fmax" : self.fmaxopt, "steps" : 70},parents=[fwopt],
                              constraints=["freeze up to {}".format(self.freeze_ind)],
                            ignore_errors=True, metal=self.metal, facet=self.surface_type, priority=2)
        
            fwvib = vibrations_firework(os.path.join(os.path.split(d)[0],"out.xyz"),
                                        self.software,"vib",software_kwargs=self.software_kwargs,parents=[fwopt2],
                                        constraints=["freeze up to "+str(self.nslab)])
            self.pairs_fws.append(fwopt)
            self.pairs_fws.append(fwopt2)
            self.pairs_fws.append(fwvib)
        
        for d in outdirs_ts:
            fwopt = optimize_firework(d,
                            self.software,"out", sella=True, 
                            opt_kwargs={"trajectory": "out.traj"},software_kwargs=self.software_kwargs_TS,
                            order=1,
                            run_kwargs={"fmax" : self.fmaxopt, "steps" : 70},parents=[],
                              constraints=["freeze up to {}".format(self.freeze_ind)],
                            ignore_errors=True, metal=self.metal, facet=self.surface_type, priority=3)
            
            fwvib = vibrations_firework(os.path.join(os.path.split(d)[0],"out.xyz"),
                                        self.software,"vib",software_kwargs=self.software_kwargs,parents=[fwopt],
                                        constraints=["freeze up to "+str(self.nslab)])
            self.pairs_fws.append(fwopt)
            self.pairs_fws.append(fwvib)
            
        self.fws.extend(self.pairs_fws)
    
    def setup_active_learning_loop(self):
        admol_name_path_dict = {k: os.path.join(self.pynta_run_directory,k,v,"opt.xyz") for k,v in self.transition_states.items()}
        admol_name_structure_dict = dict()
        ads = list(set(self.adsorbates + self.coadsorbates))
        allowed_structure_site_structures = generate_allowed_structure_site_structures(os.path.join(self.pynta_run_directory,"Adsorbates"),self.sites,self.site_adjacency,self.nslab,max_dist=np.inf)

        for ts in self.transition_states.keys():
            info_path = os.path.join(self.pynta_run_directory,ts,"info.json")
            with open(info_path,'r') as f:
                info = json.load(f)
            reactants = Molecule().from_adjacency_list(info["reactants"])
            products = Molecule().from_adjacency_list(info["products"])
            keep_binding_vdW_bonds_in_reactants=False
            keep_vdW_surface_bonds_in_reactants=False
            mol = reactants
            for bd in mol.get_all_edges():
                if bd.order == 0:
                    if bd.atom1.is_surface_site() or bd.atom2.is_surface_site():
                        keep_binding_vdW_bonds_in_reactants = True
                        m = mol.copy(deep=True)
                        b = m.get_bond(m.atoms[mol.atoms.index(bd.atom1)],m.atoms[mol.atoms.index(bd.atom2)])
                        m.remove_bond(b)
                        out = m.split()
                        if len(out) == 1: #vdW bond is not only thing connecting adsorbate to surface
                            keep_vdW_surface_bonds_in_reactants = True
            keep_binding_vdW_bonds_in_products=False
            keep_vdW_surface_bonds_in_products=False
            mol = products
            for bd in mol.get_all_edges():
                if bd.order == 0:
                    if bd.atom1.is_surface_site() or bd.atom2.is_surface_site():
                        keep_binding_vdW_bonds_in_products = True
                        m = mol.copy(deep=True)
                        b = m.get_bond(m.atoms[mol.atoms.index(bd.atom1)],m.atoms[mol.atoms.index(bd.atom2)])
                        m.remove_bond(b)
                        out = m.split()
                        if len(out) == 1: #vdW bond is not only thing connecting adsorbate to surface
                            keep_vdW_surface_bonds_in_products = True
            
            keep_binding_vdW_bonds = keep_binding_vdW_bonds_in_reactants and keep_binding_vdW_bonds_in_products
            keep_vdW_surface_bonds = keep_vdW_surface_bonds_in_reactants and keep_vdW_surface_bonds_in_products
            
            atoms = read(admol_name_path_dict[ts])
            st,_,_ = generate_TS_2D(atoms, info_path,  self.metal, self.surface_type, self.sites, self.site_adjacency, self.nslab,
                     max_dist=np.inf, allowed_structure_site_structures=allowed_structure_site_structures,
                     keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
            admol_name_structure_dict[ts] = st
            with open(info_path,"r") as f:
                info = json.load(f)
                for name in info["species_names"]+info["reverse_names"]:
                    if name not in ads:
                        ads.append(name)
        
        for ad in ads:
            p = os.path.join(self.pynta_run_directory,"Adsorbates",ad)
            with open(os.path.join(p,"info.json")) as f:
                info = json.load(f)
                
            mol = Molecule().from_adjacency_list(info["adjlist"])
            
            if mol.contains_surface_site():
                keep_binding_vdW_bonds=False 
                keep_vdW_surface_bonds=False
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
                        
                ad_xyz = get_best_adsorbate_xyz(p,self.sites,self.site_adjacency,self.nslab,allowed_structure_site_structures,keep_binding_vdW_bonds,keep_vdW_surface_bonds)
                admol_name_path_dict[ad] = ad_xyz 
                atoms = read(ad_xyz)
                st,_,_ = generate_adsorbate_2D(atoms, self.sites, self.site_adjacency, self.nslab, max_dist=np.inf, allowed_structure_site_structures=allowed_structure_site_structures,
                                               keep_binding_vdW_bonds=keep_binding_vdW_bonds,keep_vdW_surface_bonds=keep_vdW_surface_bonds)
                admol_name_structure_dict[ad] = st
                
        calculation_directories = [] #identify pairs directories
        for p1 in os.listdir(os.path.join(self.path,"pairs")):
            for p2 in os.listdir(os.path.join(self.path,"pairs",p1)):
                calculation_directories.append(os.path.join(self.path,"pairs",p1,p2))
        
        
        fw = train_covdep_model_firework(self.path,admol_name_path_dict,admol_name_structure_dict,self.sites,self.site_adjacency,
                                self.pynta_run_directory, self.metal, self.surface_type, self.slab_path, calculation_directories, self.coadsorbates, 
                                self.coad_stable_sites, self.software, self.software_kwargs, self.software_kwargs_TS, self.freeze_ind, self.fmaxopt,
                                parents=self.fws, max_iters=self.max_iters,
                                Ncalc_per_iter=self.Ncalc_per_iter,iter=0,concern_energy_tol=self.concern_energy_tol,ignore_errors=True)

        self.fws.append(fw)
    
    def launch(self,single_job=False):
        """
        Call appropriate rapidfire function
        """
        if self.queue:
            rapidfirequeue(self.launchpad,self.fworker,self.qadapter,njobs_queue=self.njobs_queue,nlaunches="infinite")
        elif not self.queue and (self.num_jobs == 1 or single_job):
            rapidfire(self.launchpad,self.fworker,nlaunches="infinite")
        else:
            launch_multiprocess(self.launchpad,self.fworker,"INFO","infinite",self.num_jobs,5)
    
    def execute(self,run_pairs=True,run_active_learning=True,launch=False):
        if run_pairs:
            self.setup_pairs_calculations()
        if run_active_learning:
            self.setup_active_learning_loop()
        wf = Workflow(self.fws, name=self.label)
        self.launchpad.add_wf(wf)
        if launch:
            self.launch()


class PyntaConfiguration:
    """
    Fireworks workflow for elementary reactions between configurations in the site-less atom-bond representation (every
    atom, including every metal atom, explicit, see atoms_to_atom_bond_mol), which can involve restructuring of the surface

    Every distinct configuration (reactant or product of any reaction, compared by atom-bond connectivity) is handled
    once: a 3D guess is built from the best starting point among the structures in slab_paths and the configurations
    already optimized in path/Configurations (fewest bond changes, see rank_atom_bond_starting_points), optimized with
    spring potentials and then freely, and the optimized structures with the configuration's bonding get vibrations.
    For every reaction the optimized product is moved onto the frame of the optimized reactant by a symmetry operation
    of the slab, at the place the reaction yaml's labels put it relative to the reactant (this also covers reactions
    between equivalent configurations, ex: vacancy diffusion), and transition state guesses built between them are
    optimized with spring potentials (stretch factors from the bond stretch factor SIDT) and then to saddle points with
    Sella, and every unique saddle point gets vibrations and IRCs whose endpoints are checked against the reactant and
    product.

    Thermochemistry and rate coefficients (postprocess_configurations) are computed relative to reference slabs and gas
    phase references (CH4, H2O, H2 and NH3, computed in path/References/Gas), accounting for the vibrations of every free
    atom: each configuration's composition is matched by a combination of its reaction's reference slabs (ex: (N-1)/N
    of an N atom slab for a configuration with a vacancy) plus the gas references for the nonmetal atoms left over (see
    get_atom_bond_reference_coefficients), which is checked when the workflow is built, along with the degrees of
    freedom (the guesses built from the input slabs must have the fixed atoms and surface cell of a reference slab, see
    check_reference_degrees_of_freedom). A reference slab is a folder
    with slab.xyz (or slab_init.xyz to be optimized, with FixAtoms constraints), the workflow optimizes it if needed
    before generating any guesses of the configurations it references, and computes the vibrations of its free atoms
    (vib.json_vib.json) if they are missing. Postprocessing runs each time a
    configuration, transition state or reference finishes, over everything finished.

    Inputs:
        path: directory of the run
        rxns_file: reaction yaml file (see write_atom_bond_reaction_yaml), a list of reactions with labeled "reactant" and
            "product" atom-bond adjacency lists (every atom of the system) and optionally a "reaction" name
        slab_paths: path or list of paths to slab like structures the configurations can be generated from, atoms fixed
            by FixAtoms constraints in these stay fixed in every calculation
        starting_point_paths: optional additional starting points: xyz files, reference slab folders, configuration
            folders, Configurations folders or run folders of earlier runs (see get_atom_bond_starting_points), the
            configurations optimized in this run's Configurations folder are always used as well
        software, software_kwargs: calculator used for the optimizations, vibrations and IRCs
        label: name of the workflow
        reference_slab_paths: reference slab folder or list of folders used for every reaction without "reference_slabs"
            (a folder or list of folders) in the reaction yaml, a configuration in several reactions must have the same
            reference slabs in all of them
        software_kwargs_gas: software_kwargs for the gas phase references (default software_kwargs)
        fmaxopt, fmaxhard: force convergence threshold (eV/A) of the configuration, transition state, reference slab and
            gas phase reference optimizations, and the largest maximum force at which an optimization that does not
            converge within its steps (opt_steps, ts_opt_steps) is still accepted, with its lowest force structure
        postprocess: if True the thermochemistry and rate coefficients are computed in the workflow (postprocessing
            fireworks after each configuration, transition state and reference), which requires reference slabs for every
            reaction; without it they can be computed afterwards with postprocess_configurations as long as reference
            slabs are given (the reference slabs and gas phase references are computed and the reference checks applied
            whenever every reaction has reference slabs)
        metal, facet: labels for the RMG libraries
        vibration_method: "standard" (finite differences displacing one atom at a time, vibrations_firework) or "colored"
            (colored finite differences displacing atoms whose neighborhoods within the cutoff do not overlap together,
            colored_vibrations_firework, neglecting couplings beyond the cutoff, which saves force calculations when the
            cell is much larger than the cutoff), used for the configurations, transition states and reference slabs
            (the gas references use the standard method)
        vibration_cutoff: colored vibration cutoff (Angstrom), by default the middle of the largest gap between the metal
            neighbor shells of the input slabs (get_colored_vibration_cutoff, searched within vibration_cutoff_window
            times the nearest neighbor distance: the first shell of fcc and hcp metals, the first two of bcc metals,
            and the actual gap in alloys), the same for every calculation; a ValueError asks for it if the shells are
            not clearly separated
        vibration_cutoff_window: range of the default cutoff in units of the metal nearest neighbor distance
        vibration_delta: finite difference displacement (Angstrom) of the colored vibrations
        parallel_vibrations: if True each displaced structure of the colored vibrations is its own firework (ex: for DFT)
        mapping_time_limit: seconds a configuration estimate (or retry) may spend mapping the configuration onto its
            starting points before it stops (graph matching can take effectively forever for some heavily rearranged
            structures), the estimate then fails and the starting point it stopped at is skipped by later attempts
            (Configurations/<config>/mapping_timeouts.json), so the retry can try others; None for no limit
        found_reactions: if True a transition state whose IRCs do not give its reaction, but that has an imaginary
            frequency and IRC endpoints with different bonding, adds the reaction between its IRC endpoints to the run
            (TS<n> "found_TS<i>_<j>" in reactions.json, IRC endpoints that are not the reactant or product structure
            become structures of the configurations they match or of new configurations, whose vibrations are then
            computed), so its barrier and rate coefficients are postprocessed like the others' (see
            register_atom_bond_found_reaction)
        neb_fallback: if True a transition state guess whose IRCs do not validate gets a new guess (TS<i>/<m>, "source"
            "neb") from the highest image of a climbing image nudged elastic band between its reactant and product at the
            harmonic level of theory (harm_f_software), which is optimized to a saddle point, gets vibrations and is
            validated by IRCs like the spring based guesses (a failing band guess does not start another band, see
            AtomBondNEBTask)
        neb_kwargs: keyword arguments of get_atom_bond_neb_ts_guess (ex: nimages, fmax, steps)

    Outputs (similar to Pynta runs):
        path/Configurations/<config>/info.json: the configuration's adjacency list and the reactions it is in
        path/Configurations/<config>/<k>/: guess k, <k>_init.xyz, guess.json (its starting point), spring_<k>.xyz,
            <k>.xyz (optimized), trajectories and vib.json_vib.json
        path/TS<i>/info.json: reaction i, its reactant and product configurations and its guesses
        path/TS<i>/<j>/: guess j, init.xyz, product.xyz (aligned product), ts_guess.json, spring.xyz, opt.xyz (saddle point), trajectories,
            vib.json_vib.json, irc_forward.traj, irc_reverse.traj, irc_forward_end.xyz, irc_reverse_end.xyz and
            irc_validation.json; a guess from a nudged elastic band (neb_fallback) has neb.xyz and neb.traj in place of
            init.xyz and spring.xyz
        path/configurations.json: the configurations, the reactions they are reactants and products of and their reference
            slabs, path/reactions.json: the reactions, their configurations and reference slabs
        path/References/Gas/<species>/0/: gas phase references (0.xyz and vib.json_vib.json)
        path/thermo_library.py, path/reaction_library/, path/postprocessing.json: thermochemistry and kinetics
    """
    def __init__(self,path,rxns_file,slab_paths,software,software_kwargs,label,launchpad_path=None,fworker_path=None,
                 reset_launchpad=False,queue=False,njobs_queue=0,queue_adapter_path=None,num_jobs=25,socket=False,
                 TS_opt_software_kwargs=None,harm_f_software=None,harm_f_software_kwargs=None,
                 fmaxopt=0.02,fmaxhard=0.05,opt_steps=500,ts_opt_steps=500,spring_fmax=0.05,spring_steps=500,opt_method="BFGS",
                 fmaxirc=0.1,irc_steps=70,irc_relax_fmax=0.02,irc_dx_scales=(1.0,),
                 opt_constraints=["freeze fixed"],vib_constraints=["freeze fixed"],
                 stretch_model="sidt",stretch_tree_file=None,min_stretch_factor=0.9,max_num_ts_guesses=None,max_num_starting_points=1,max_retry_rounds=2,
                 configuration_guess_kwargs=None,ts_guess_kwargs=None,reference_slab_paths=None,software_kwargs_gas=None,
                 postprocess=True,metal="",facet="",starting_point_paths=None,vibration_method="standard",vibration_cutoff=None,
                 vibration_cutoff_window=(1.05,1.5),vibration_delta=0.01,parallel_vibrations=False,mapping_time_limit=1800,
                 found_reactions=True,neb_fallback=True,neb_kwargs=None):
        self.path = os.getcwd() if path is None else os.path.abspath(path)
        self.rxns_file = rxns_file
        self.slab_paths = self.get_paths(slab_paths)
        self.starting_point_paths = self.get_paths(starting_point_paths)
        #every starting point a configuration guess can be built from, resolved when each estimate runs
        self.starting_points = self.slab_paths + self.starting_point_paths + [os.path.join(self.path,"Configurations")]
        self.software = software
        self.software_kwargs = software_kwargs
        self.label = label
        self.socket = socket

        self.software_kwargs_TS = deepcopy(software_kwargs)
        if TS_opt_software_kwargs:
            for key,val in TS_opt_software_kwargs.items():
                self.software_kwargs_TS[key] = val
        #the spring optimizations only need to get close, so they can use a cheaper calculator (ex: a machine learning potential)
        self.harm_f_software = harm_f_software if harm_f_software is not None else software
        self.harm_f_software_kwargs = harm_f_software_kwargs if harm_f_software is not None else software_kwargs

        self.fmaxopt = fmaxopt
        self.fmaxhard = fmaxhard
        self.opt_steps = opt_steps
        self.ts_opt_steps = ts_opt_steps
        self.spring_fmax = spring_fmax
        self.spring_steps = spring_steps
        self.opt_method = opt_method
        self.fmaxirc = fmaxirc
        self.irc_steps = irc_steps
        self.irc_relax_fmax = irc_relax_fmax
        self.irc_dx_scales = list(irc_dx_scales)
        self.opt_constraints = opt_constraints
        self.vib_constraints = vib_constraints
        self.stretch_model = stretch_model
        self.stretch_tree_file = stretch_tree_file
        self.min_stretch_factor = min_stretch_factor
        self.max_num_ts_guesses = max_num_ts_guesses
        self.max_num_starting_points = max_num_starting_points
        self.max_retry_rounds = max_retry_rounds
        self.configuration_guess_kwargs = configuration_guess_kwargs
        self.ts_guess_kwargs = ts_guess_kwargs
        self.reference_slab_paths = self.get_paths(reference_slab_paths)
        self.software_kwargs_gas = software_kwargs_gas if software_kwargs_gas is not None else software_kwargs
        if vibration_method not in ["standard","colored"]:
            raise ValueError("vibration_method must be \"standard\" or \"colored\", not {}".format(vibration_method))
        self.vib_generator = "colored_vibrations_firework" if vibration_method == "colored" else "vibrations_firework"
        self.vib_kwargs = dict()
        if vibration_method == "colored":
            if vibration_cutoff is None: #one cutoff for every calculation, so the configurations and references match
                vibration_cutoff = get_colored_vibration_cutoff([read(p) for p in self.slab_paths],window=vibration_cutoff_window)
                logger.info("Colored vibration cutoff {:.3f} A, between the metal neighbor shells of the input slabs".format(vibration_cutoff))
            self.vib_kwargs = {"cutoff": vibration_cutoff, "delta": vibration_delta, "parallel": parallel_vibrations}
        self.mapping_time_limit = mapping_time_limit
        self.found_reactions = found_reactions
        self.neb_fallback = neb_fallback
        self.neb_kwargs = neb_kwargs if neb_kwargs else dict()
        self.postprocess = postprocess
        self.postprocess_obj_dict = {"run_path": self.path, "metal": metal, "facet": facet} if postprocess else None

        for p in self.slab_paths:
            if not any(isinstance(c,FixAtoms) for c in read(p).constraints):
                logger.warning("{} has no fixed atoms, every atom will be optimized and vibrated".format(p))

        if launchpad_path:
            launchpad = LaunchPad.from_file(launchpad_path)
        else:
            launchpad = LaunchPad()
        if reset_launchpad:
            launchpad.reset('', require_password=False)
        self.launchpad = launchpad

        if fworker_path:
            self.fworker = FWorker.from_file(fworker_path)
        else:
            self.fworker = FWorker()
        self.queue = queue
        self.njobs_queue = njobs_queue
        self.qadapter = load_object_from_file(queue_adapter_path) if queue else None
        self.num_jobs = num_jobs

        with open(self.rxns_file,'r') as f:
            self.rxns_list = yaml.safe_load(f)
        for i,rxn in enumerate(self.rxns_list):
            rxn["index"] = i
            if "reaction" not in rxn.keys():
                rxn["reaction"] = "rxn"+str(i)
            rxn["reference_slabs"] = self.get_paths(rxn["reference_slabs"]) if "reference_slabs" in rxn.keys() else self.reference_slab_paths
            if postprocess and not rxn["reference_slabs"]:
                raise ValueError("Reaction {} has no reference slabs, set reference_slab_paths or reference_slabs in the reaction yaml "
                                 "(or postprocess=False)".format(rxn["reaction"]))
        #with reference slabs for every reaction the references are computed and checked (with or without postprocessing in the workflow)
        self.references = all(rxn["reference_slabs"] for rxn in self.rxns_list)
        if not self.references and any(rxn["reference_slabs"] for rxn in self.rxns_list):
            raise ValueError("Give reference slabs for every reaction or for none, missing for {}".format(
                             [rxn["reaction"] for rxn in self.rxns_list if not rxn["reference_slabs"]]))

        self.configurations = None
        self.configuration_fw_dict = dict()
        self.reference_slab_fw_dict = dict()
        self.ts_estimates = []
        self.fws = []
        logger.info('PyntaConfiguration class is initiated')

    @staticmethod
    def get_paths(paths):
        """list of absolute paths from a path, list of paths or None"""
        if paths is None:
            return []
        return [os.path.abspath(p) for p in ([paths] if isinstance(paths,str) else paths)]


    def generate_configurations(self):
        """
        identifies the unique configurations (reactants and products of the reactions, compared by their atom-bond
        connectivity) and names them config0, config1, ..., each reaction gets the names of its reactant and product
        configurations and the mappings of its reactant and product Molecules' atoms onto theirs ("reactant_configuration_map",
        "product_configuration_map"), writes path/configurations.json, path/reactions.json and
        path/Configurations/<config>/info.json
        each configuration gets the reference slabs of its reactions, a configuration with different reference slabs in
        different reactions or whose composition cannot be referenced by its reference slabs and the gas phase
        references (get_atom_bond_reference_coefficients) raises a ValueError
        """
        configurations = []
        mols = []
        for rxn in self.rxns_list:
            for side in ["reactant","product"]:
                mol = atom_bond_mol_from_adjacency_list(rxn[side])
                for c,m in zip(configurations,mols):
                    if atom_bond_mols_isomorphic(mol,m):
                        mol_map = get_atom_bond_mol_map(mol,m)
                        break
                else:
                    for a in mol.atoms:
                        a.label = ""
                    c = {"name": "config"+str(len(configurations)), "adjlist": mol.to_adjacency_list(), "reactant_of": [], "product_of": []}
                    configurations.append(c)
                    mols.append(mol)
                    mol_map = {i:i for i in range(len(mol.atoms))} #the configuration is this Molecule, in its atom order
                rxn[side+"_configuration"] = c["name"]
                #the reaction Molecule's atoms -> the configuration Molecule's atoms, which the configuration's structures track
                rxn[side+"_configuration_map"] = {str(k):int(v) for k,v in mol_map.items()}
                c[side+"_of"].append(rxn["index"])
                if "reference_slabs" not in c.keys():
                    c["reference_slabs"] = rxn["reference_slabs"]
                elif sorted(c["reference_slabs"]) != sorted(rxn["reference_slabs"]):
                    raise ValueError("Configuration {} has the reference slabs {} in one reaction and {} in reaction {}, a configuration "
                                     "must have the same reference slabs in every reaction".format(c["name"],c["reference_slabs"],
                                     rxn["reference_slabs"],rxn["reaction"]))
        if self.references:
            reference_slabs = {d: read_atom_bond_reference_slab(d) for d in {d for c in configurations for d in c["reference_slabs"]}}
            for c,mol in zip(configurations,mols):
                try:
                    c["reference_coefficients"],c["gas_reference_composition"] = get_atom_bond_reference_coefficients(
                        get_element_counts([a.element.symbol for a in mol.atoms]),
                        [get_element_counts(reference_slabs[d].get_chemical_symbols()) for d in c["reference_slabs"]])
                except ValueError as e:
                    raise ValueError("Configuration {} (in reactions {}) cannot be referenced by its reference slabs {}: {}".format(
                                     c["name"],sorted(set(c["reactant_of"]+c["product_of"])),c["reference_slabs"],e))
            self.check_reference_degrees_of_freedom(configurations,mols,reference_slabs)
        self.configurations = configurations
        for c in configurations:
            os.makedirs(os.path.join(self.path,"Configurations",c["name"]),exist_ok=True)
            with open(os.path.join(self.path,"Configurations",c["name"],"info.json"),"w") as f:
                json.dump(c,f)
        with open(os.path.join(self.path,"configurations.json"),"w") as f:
            json.dump(configurations,f)
        with open(os.path.join(self.path,"reactions.json"),"w") as f:
            json.dump([{k: rxn[k] for k in ["index","reaction","reactant","product","reactant_configuration","product_configuration",
                        "reference_slabs"]} for rxn in self.rxns_list],f)

    def setup_reference_slabs(self):
        """
        Sets up fireworks completing every reference slab folder (see atom_bond_reference_slab_fireworks): the slab is
        optimized and its free atom vibrations computed if they are missing (with or without postprocessing), followed
        by the postprocessing if it is on; the configuration guesses wait for the optimizations of their reference slabs
        (setup_configurations)
        """
        for d in sorted({d for c in self.configurations for d in c["reference_slabs"]}):
            fws,fwopt = atom_bond_reference_slab_fireworks(d,self.software,self.software_kwargs,opt_method=self.opt_method,
                            fmaxopt=self.fmaxopt,opt_steps=self.opt_steps,fmaxhard=self.fmaxhard,socket=self.socket,
                            postprocess_obj_dict=self.postprocess_obj_dict,
                            vib_generator=self.vib_generator,vib_kwargs=self.vib_kwargs)
            self.fws.extend(fws)
            if fwopt is not None:
                self.reference_slab_fw_dict[d] = fwopt

    def setup_gas_references(self):
        """
        Sets up fireworks computing the gas phase references needed by the configurations (atom_bond_gas_reference_fireworks),
        each followed by postprocessing
        """
        elements = {e for c in self.configurations for e in c["gas_reference_composition"].keys()}
        pbc = tuple(bool(x) for x in read(self.slab_paths[0]).pbc)
        self.fws.extend(atom_bond_gas_reference_fireworks(os.path.join(self.path,"References","Gas"),elements,self.software,
                        self.software_kwargs_gas,pbc=pbc,opt_method=self.opt_method,fmaxopt=self.fmaxopt,fmaxhard=self.fmaxhard,
                        opt_steps=self.opt_steps,socket=self.socket,postprocess_obj_dict=self.postprocess_obj_dict))

    def check_reference_degrees_of_freedom(self,configurations,mols,reference_slabs):
        """
        quick checks before any calculation that the configurations can be referenced to their reference slabs in
        postprocessing: a configuration's frozen atoms and surface cell are inherited from the structure its guess is built
        from, and the configuration estimates (and retries) only use starting points whose frozen atoms and surface cell are
        those of one of the configuration's reference slabs (atom_bond_frozen_atoms_match), so at least one starting point
        available before the run (input slabs, starting_point_paths and configurations already in the run's
        Configurations folder) must have them, otherwise a ValueError is raised (this only compares coordinates, the
        guesses themselves are built and checked in the configuration estimates). The vibrations must cover exactly the
        free atoms, so vib_constraints must be ["freeze fixed"] (a ValueError otherwise) and opt_constraints should keep
        the fixed atoms of the starting structures (a warning otherwise). reference_slabs maps each reference slab folder
        to its structure.
        """
        if self.vib_constraints != ["freeze fixed"]:
            raise ValueError("Postprocessing needs the vibrations of every free atom, vib_constraints must be [\"freeze fixed\"], not {}".format(
                             self.vib_constraints))
        if "freeze fixed" not in self.opt_constraints:
            logger.warning("opt_constraints {} do not keep the fixed atoms of the starting structures, the configurations may not "
                           "match their reference slabs' fixed atoms".format(self.opt_constraints))
        starts = get_atom_bond_starting_points(self.starting_points)
        frames = dict() #reference slab folders -> starting points with their frozen atoms
        for c in configurations:
            key = tuple(sorted(c["reference_slabs"]))
            if key not in frames:
                refs = [reference_slabs[d] for d in key]
                frames[key] = [xyz for xyz,atoms in starts if any(atom_bond_frozen_atoms_match(atoms,ref) for ref in refs)]
            if len(frames[key]) == 0:
                raise ValueError("Configuration {} has no input slab or starting point with the frozen atoms and surface cell of its reference "
                                 "slabs {} ({}), the reference slabs need the same frozen atoms as the starting points".format(c["name"],
                                 c["reference_slabs"],"; ".join("{}: its frozen atoms or surface cell do not match".format(xyz) for xyz,atoms in starts)))

    def get_configuration_obj_dicts(self):
        """
        spring optimization, optimization and vibration settings for the configurations (see atom_bond_configuration_workflow)
        """
        spring_obj_dict = {"software": self.harm_f_software, "software_kwargs": self.harm_f_software_kwargs,
                           "opt_method": self.opt_method, "fmax": self.spring_fmax, "steps": self.spring_steps}
        opt_obj_dict = {"software": self.software, "software_kwargs": self.software_kwargs, "socket": self.socket,
                        "opt_method": self.opt_method, "run_kwargs": {"fmax": self.fmaxopt, "steps": self.opt_steps},
                        "fmaxhard": self.fmaxhard, "constraints": self.opt_constraints}
        vib_obj_dict = dict(self.vib_kwargs,software=self.software,socket=self.socket,software_kwargs=self.software_kwargs,
                            constraints=self.vib_constraints)
        return spring_obj_dict,opt_obj_dict,vib_obj_dict

    def get_configuration_estimate_obj_dict(self):
        """
        AtomBondConfigurationEstimate parameters shared by every configuration (optimization and vibration settings)
        """
        spring_obj_dict,opt_obj_dict,vib_obj_dict = self.get_configuration_obj_dicts()
        return {"spring_obj_dict": spring_obj_dict, "opt_obj_dict": opt_obj_dict, "vib_obj_dict": vib_obj_dict,
                "vib_generator": self.vib_generator, "guess_kwargs": self.configuration_guess_kwargs,
                "mapping_time_limit": self.mapping_time_limit,
                "postprocess_obj_dict": self.postprocess_obj_dict}

    def setup_configurations(self):
        """
        Sets up fireworks to generate an initial guess for each configuration from its best starting point, optimize the
        guesses with spring potentials and then freely and compute vibrations for the unique optimized structures with
        the configuration's bonding, the guesses wait for their reference slabs to be optimized (setup_reference_slabs)
        """
        for c in self.configurations:
            task = AtomBondConfigurationEstimate(dict(self.get_configuration_estimate_obj_dict(),mol=c["adjlist"],name=c["name"],
                    path=os.path.join(self.path,"Configurations",c["name"]),starting_points=self.starting_points,
                    max_num_starting_points=self.max_num_starting_points,spawn_jobs=True,
                    reference_slabs=c["reference_slabs"] if self.references else None))
            parents = [self.reference_slab_fw_dict[d] for d in c["reference_slabs"] if d in self.reference_slab_fw_dict]
            fw = Firework([task],parents=parents,name="Configguess"+c["name"],spec={"_priority": 10})
            self.configuration_fw_dict[c["name"]] = fw
            self.fws.append(fw)

    def setup_transition_states(self,configurations_finished=False):
        """
        Sets up fireworks to generate transition state guesses for each reaction between its optimized reactant and
        product configurations, optimize each guess with spring potentials and then to a saddle point, and run
        vibrational and validated IRC calculations on each unique saddle point
        """
        #the same settings as the configurations (the vibrations must match for the postprocessing), except the spring
        #optimization keeps the reacting bonds at their transition state lengths and the optimization finds a saddle point
        spring_obj_dict,opt_obj_dict,vib_obj_dict = self.get_configuration_obj_dicts()
        spring_obj_dict = dict(spring_obj_dict,guard_rails=False)
        opt_obj_dict = dict(opt_obj_dict,software_kwargs=self.software_kwargs_TS,run_kwargs={"fmax": self.fmaxopt, "steps": self.ts_opt_steps},
                            sella=True,order=1)
        irc_obj_dict = {"software": self.software, "software_kwargs": self.software_kwargs,
                        "dx_scales": self.irc_dx_scales, "constraints": self.opt_constraints,
                        "irc_kwargs": {"fmax": self.fmaxirc, "steps": self.irc_steps, "relax_fmax": self.irc_relax_fmax}}
        if self.found_reactions:
            irc_obj_dict["found_reaction_obj_dict"] = {"run_path": self.path, "vib_obj_dict": vib_obj_dict, "vib_generator": self.vib_generator,
                                                       "postprocess_obj_dict": self.postprocess_obj_dict}
        if self.neb_fallback:
            #the band's guesses are validated by IRCs with the same settings, which do not start another band
            irc_obj_dict["neb_obj_dict"] = {"software": spring_obj_dict["software"], "software_kwargs": spring_obj_dict["software_kwargs"],
                                            "neb_kwargs": self.neb_kwargs, "opt_obj_dict": opt_obj_dict, "vib_obj_dict": vib_obj_dict,
                                            "irc_obj_dict": dict(irc_obj_dict), "vib_generator": self.vib_generator}
        for i,rxn in enumerate(self.rxns_list):
            ts_path = os.path.join(self.path,"TS"+str(i))
            os.makedirs(ts_path,exist_ok=True)
            task = AtomBondTSEstimate({"rxn": {k: rxn[k] for k in ["reactant","product","index","reaction"]}, "ts_path": ts_path,
                    "reactant_path": os.path.join(self.path,"Configurations",rxn["reactant_configuration"]),
                    "product_path": os.path.join(self.path,"Configurations",rxn["product_configuration"]),
                    "spring_obj_dict": spring_obj_dict, "opt_obj_dict": opt_obj_dict, "vib_obj_dict": vib_obj_dict,
                    "irc_obj_dict": irc_obj_dict, "stretch_model": self.stretch_model, "stretch_tree_file": self.stretch_tree_file,
                    "min_stretch_factor": self.min_stretch_factor, "ts_guess_kwargs": self.ts_guess_kwargs,
                    "max_num_ts_guesses": self.max_num_ts_guesses, "spawn_jobs": True,
                    "defer_missing": self.max_retry_rounds > 0 and not configurations_finished,
                    "postprocess_obj_dict": self.postprocess_obj_dict, "vib_generator": self.vib_generator})
            self.ts_estimates.append({"reactant_configuration": rxn["reactant_configuration"],
                                      "product_configuration": rxn["product_configuration"], "task": dict(task)})
            parents = [] if configurations_finished else [self.configuration_fw_dict[rxn["reactant_configuration"]],
                                                          self.configuration_fw_dict[rxn["product_configuration"]]]
            parents = [fw for k,fw in enumerate(parents) if fw not in parents[:k]] #reactant and product can be the same configuration
            fw = Firework([task],parents=parents,name="TS"+str(i)+"est",spec={"_allow_fizzled_parents": True,"_priority": 10})
            self.fws.append(fw)

    def setup_retry(self):
        """
        Sets up a firework that, once every configuration optimization has finished, retries configurations that failed
        from a better starting point if one is now available (ex: another optimized configuration) and adds the
        transition state estimates that were deferred because of them, see AtomBondConfigurationRetry
        """
        task = AtomBondConfigurationRetry({"configurations": [{"name": c["name"], "adjlist": c["adjlist"],
                                                                "reference_slabs": c["reference_slabs"] if self.references else None}
                                                               for c in self.configurations],
                "configurations_path": os.path.join(self.path,"Configurations"), "starting_points": self.starting_points,
                "estimate_obj_dict": self.get_configuration_estimate_obj_dict(), "ts_estimates": self.ts_estimates,
                "max_retry_rounds": self.max_retry_rounds, "retry_round": 0})
        fw = Firework([task],parents=list(self.configuration_fw_dict.values()),name="Configretry0",
                      spec={"_allow_fizzled_parents": True,"_priority": 10})
        self.fws.append(fw)

    def launch(self,single_job=False):
        """
        Call appropriate rapidfire function
        """
        if self.queue:
            rapidfirequeue(self.launchpad,self.fworker,self.qadapter,njobs_queue=self.njobs_queue,nlaunches="infinite")
        elif not self.queue and (self.num_jobs == 1 or single_job):
            rapidfire(self.launchpad,self.fworker,nlaunches="infinite")
        else:
            #Fireworks' multiprocess launcher needs fork (its data server cannot be pickled for spawn, the macOS default)
            import multiprocessing
            if multiprocessing.get_start_method(allow_none=True) != "fork":
                multiprocessing.set_start_method("fork",force=True)
            launch_multiprocess(self.launchpad,self.fworker,"INFO","infinite",self.num_jobs,5)

    def execute(self,calculate_configurations=True,calculate_transition_states=True,launch=True):
        """
        generate and launch a PyntaConfiguration Fireworks Workflow
        if calculate_configurations is true generates firework jobs for the configurations, otherwise assumes they are
        already in path/Configurations
        if calculate_transition_states is true generates firework jobs for the transition states
        if launch is true launches the fireworks workflow in infinite mode...this generates a process that will continue to spawn jobs
        if launch is false the Fireworks workflow is added to the launchpad, where it can be launched separately using fireworks commands
        """
        self.generate_configurations()
        self.setup_reference_slabs() #before the configurations, whose guesses wait for the reference slab optimizations
        if calculate_configurations:
            self.setup_configurations()
        if calculate_transition_states:
            self.setup_transition_states(configurations_finished=(not calculate_configurations))
        if calculate_configurations and self.max_retry_rounds > 0:
            self.setup_retry()
        if self.references:
            self.setup_gas_references()
        wf = Workflow(self.fws, name=self.label)
        self.launchpad.add_wf(wf)
        if launch:
            self.launch()
