import unittest
from nose.plugins.attrib import attr
import os
import shutil
import json
import yaml
from collections import Counter
from pynta.main import Pynta, CoverageDependence, PyntaConfiguration
from pynta.tasks import AtomBondConfigurationEstimate, MolecularOptimizationTask
import tempfile
from pynta.transitionstate import get_atom_bond_starting_points
from pynta.utils import clean_pynta_path
from pynta.transitionstate import label_atom_bond_reaction, get_atom_bond_reaction_map, write_atom_bond_reaction_yaml
from pynta.geometricanalysis import atoms_to_atom_bond_mol
from ase.io import read, write
import ase.build
from ase.constraints import FixAtoms
from ase.calculators.emt import EMT
from ase.optimize import BFGS
from fireworks import LaunchPad, Workflow, Firework
from fireworks.core.rocket_launcher import rapidfire, launch_rocket
from acat.adsorption_sites import SlabAdsorptionSites
import numpy as np
import logging

@attr('functional')
class MainTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        """A function that is run ONCE before all unit tests in this class."""
        fpath = os.path.abspath(os.path.dirname(__file__))
        pynta_path = os.path.split(fpath)[0]
        cls.path = os.path.join(pynta_path,"test","pyntatest")
        clean_pynta_path(cls.path)
        cls.launchpath = os.path.join(cls.path,"launches")
        cls.covdep_path = os.path.join(pynta_path,"test","covdeptest")
        cls.launchpath_covdep = os.path.join(cls.covdep_path,"launches")

        # Ensure launch paths exist as directories (clean up if they're files)
        for p in (cls.launchpath, cls.launchpath_covdep):
            if os.path.isfile(p):
                os.remove(p)
            if not os.path.isdir(p):
                os.makedirs(p, exist_ok=True)

    @classmethod
    def tearDownClass(cls):
        """A function that is run ONCE after all unit tests in this class."""
        clean_pynta_path(cls.path,save_initial_guess=False) #clean Pynta stuff

        #remove launch files
        fnames = os.listdir(cls.launchpath)
        for n in fnames:
            pv = os.path.join(cls.launchpath,n)
            if os.path.isfile(pv) and n.split(".")[-1] != "yaml":
                os.remove(pv)
            else:
                shutil.rmtree(pv)
        
        # remove covdep files
        if os.path.exists(os.path.join(cls.covdep_path,"Iterations")):
            shutil.rmtree(os.path.join(cls.covdep_path,"Iterations"))
        if os.path.exists(os.path.join(cls.covdep_path,"Configurations")):
            shutil.rmtree(os.path.join(cls.covdep_path,"Configurations"))
        if os.path.exists(os.path.join(cls.covdep_path,"pairs_datums.json")):
            os.remove(os.path.join(cls.covdep_path,"pairs_datums.json"))
        
    def test_workflow(self):
        returndir = os.getcwd()
        os.chdir(self.launchpath)

        lpad_name=os.path.join(os.path.split(self.path)[0],"my_launchpad.yaml")
        lpad = LaunchPad.from_file(lpad_name)
        wfnames = [lpad.get_wf_summary_dict(wf_id)['name'] for wf_id in lpad.get_wf_ids()]
        name = "Pynta_functional_test_"
        ind = 0
        while name+str(ind) in wfnames:
            ind += 1
        name = name+str(ind)
        
        pyn = Pynta(path=self.path,
                rxns_file=os.path.join(self.path,"rxn_test.yaml"),
                software="XTB",
                surface_type="fcc111",metal="Cu",socket=False,queue=False,a=3.61,
                repeats=(3,3,4),label=name,num_jobs=1,max_num_hfsp_opts=2,
                software_kwargs={"method": "GFN1-xTB","verbosity":0},
                software_kwargs_gas={"method": "GFN1-xTB","verbosity":0},
               TS_opt_software_kwargs={},
               lattice_opt_software_kwargs={},
               slab_path=os.path.join(self.path,"slab.xyz"),
               Eharmtol=1.0, Nharmmin=2,nprocs_harm=4,
               launchpad_path=lpad_name,
               calculate_thermodynamic_references=False,
               )

        pyn.analyze_slab()
        pyn.generate_mol_dict()
        pyn.generate_atom_maps()

        #adsorbate optimization
        pyn.setup_adsorbates()
        
        #setup transition states
        pyn.setup_transition_states()

        wf = Workflow(pyn.fws, name=pyn.label)
        pyn.launchpad.add_wf(wf)

        wf_id = [wf_id for wf_id in pyn.launchpad.get_wf_ids() if pyn.launchpad.get_wf_summary_dict(wf_id)['name']==name][0]

        launch_rocket(pyn.launchpad,fworker=pyn.fworker)
        state = pyn.launchpad.get_wf_summary_dict(wf_id)["state"]

        while state == "RUNNING" or state == "READY" or state == "RESERVED":
            launch_rocket(pyn.launchpad,fworker=pyn.fworker)
            state = pyn.launchpad.get_wf_summary_dict(wf_id)["state"]

        self.assertTrue(pyn.launchpad.get_wf_summary_dict(wf_id)["state"]=="COMPLETED")
        
        self.assertTrue(os.path.exists(os.path.join(self.path,"thermo_library.py")))
        self.assertTrue(os.path.exists(os.path.join(self.path,"reaction_library","reactions.py")))
        self.assertTrue(os.path.exists(os.path.join(self.path,"reaction_library","dictionary.txt")))
        
        os.chdir(returndir)
        
    def test_cov_dep_workflow(self):
        returndir = os.getcwd()
        os.chdir(self.launchpath_covdep)

        lpad_name = os.path.join(os.path.split(self.covdep_path)[0],"my_launchpad.yaml")
        lpad = LaunchPad.from_file(lpad_name)
        wfnames = [lpad.get_wf_summary_dict(wf_id)['name'] for wf_id in lpad.get_wf_ids()]
        name = "CovDep_functional_test_"
        ind = 0
        while name+str(ind) in wfnames:
            ind += 1
        name = name+str(ind)
        
        pynta_path = os.path.join(self.covdep_path,"pyntaxtb") 
        slab = read(os.path.join(pynta_path,"slab.xyz"))
        metal = "Pt"
        facet = "fcc111"
        
        cas = SlabAdsorptionSites(slab, facet,allow_6fold=False,composition_effect=False,
                                    label_sites=True,
                                    surrogate_metal=metal)
        
        sites = cas.get_sites()
        site_adjacency = cas.get_neighbor_site_list()

        covdep = CoverageDependence(self.covdep_path,metal,facet,(3,3,4),pynta_path,software="XTB",software_kwargs={"method": "GFN1-xTB","verbosity":0},
                                    label=name,sites=sites,site_adjacency=site_adjacency,coad_stable_sites={"O=[Pt]":["fcc"],"[Pt]":["fcc"]},adsorbates=["CO[Pt]"],transition_states={"TS0":"9"},
                                    coadsorbates=["O=[Pt]","[Pt]"],
                        frozen_layers=4,fmaxopt=0.05,Ncalc_per_iter=1,launchpad_path=lpad_name,max_iters=1,
                                max_dist=1.0,imag_freq_max=np.inf,num_jobs=1)
        
        covdep.execute(run_pairs=False, run_active_learning=True, launch=False)
        
        wf_id = [wf_id for wf_id in covdep.launchpad.get_wf_ids() if covdep.launchpad.get_wf_summary_dict(wf_id)['name']==name][0]

        launch_rocket(covdep.launchpad,fworker=covdep.fworker)
        state = covdep.launchpad.get_wf_summary_dict(wf_id)["state"]

        while state == "RUNNING" or state == "READY" or state == "RESERVED":
            launch_rocket(covdep.launchpad,fworker=covdep.fworker)
            state = covdep.launchpad.get_wf_summary_dict(wf_id)["state"]

        self.assertTrue(covdep.launchpad.get_wf_summary_dict(wf_id)["state"]=="COMPLETED")
        
        self.assertTrue(os.path.exists(os.path.join(self.covdep_path,"Iterations","1","Ncoad_config_TS0_[Pt].json")))
        self.assertTrue(os.path.exists(os.path.join(self.covdep_path,"Iterations","1","regressor.json")))
        
        os.chdir(returndir)

def run_workflow(lpad,fworker,name):
    """
    launch fireworks until the workflow named name is no longer running, returns its final state
    each firework runs in its own launcher directory (rapidfire), as in real runs: tasks like the vibrations cache
    files in their working directory that would otherwise be reused by the next firework
    """
    wf_id = [wf_id for wf_id in lpad.get_wf_ids() if lpad.get_wf_summary_dict(wf_id)['name']==name][0]
    rapidfire(lpad,fworker,nlaunches=1)
    state = lpad.get_wf_summary_dict(wf_id)["state"]
    while state == "RUNNING" or state == "READY" or state == "RESERVED":
        rapidfire(lpad,fworker,nlaunches=1)
        state = lpad.get_wf_summary_dict(wf_id)["state"]
    return state

def get_wf_stored_data(lpad,name):
    """the stored data of each completed firework in the workflow named name, keyed by firework name (a list each)"""
    wf_id = [wf_id for wf_id in lpad.get_wf_ids() if lpad.get_wf_summary_dict(wf_id)['name']==name][0]
    out = dict()
    for fw_id in lpad.get_wf_by_fw_id(wf_id).id_fw.keys():
        fw = lpad.get_fw_by_id(fw_id)
        launch = fw.launches[-1] if fw.launches else None
        out.setdefault(fw.name,[]).append(launch.action.stored_data if launch is not None and launch.action else None)
    return out

@attr('functional')
class PyntaConfigurationTest(unittest.TestCase):
    """
    functional test of the PyntaConfiguration workflow on a Pd adatom hopping from an fcc to an hcp site on Pd(111)
    with EMT: configuration optimizations and vibrations, the transition state search with IRC validation, the
    reference slab optimization and vibrations, thermochemistry and rate coefficients and the retry of a failed
    configuration from a better starting point
    Pd rather than Cu: with EMT the stretch factor SIDT (fit to MACE-MH-1 data) gives the Cu hop a guess whose saddle is
    not this hop, while the Pd hop validates
    """
    metal = "Pd"

    @classmethod
    def setUpClass(cls):
        fpath = os.path.abspath(os.path.dirname(__file__))
        cls.path = os.path.join(os.path.split(fpath)[0],"test","pyntaconfigtest")
        if os.path.exists(cls.path):
            shutil.rmtree(cls.path)
        cls.launchpath = os.path.join(cls.path,"launches")
        os.makedirs(cls.launchpath)

        def relaxed_adatom(site):
            atoms = ase.build.fcc111(cls.metal,(3,3,3),vacuum=10.0)
            ase.build.add_adsorbate(atoms,cls.metal,2.0,site)
            atoms.set_constraint(FixAtoms(indices=list(range(9))))
            atoms.calc = EMT()
            BFGS(atoms,logfile=None).run(fmax=0.02,steps=500)
            return atoms
        R = relaxed_adatom("fcc")
        P = relaxed_adatom("hcp")
        rmol,pmol = label_atom_bond_reaction(atoms_to_atom_bond_mol(R),atoms_to_atom_bond_mol(P),get_atom_bond_reaction_map(R,P))
        cls.rxns_file = os.path.join(cls.path,"rxns.yaml")
        write_atom_bond_reaction_yaml(cls.rxns_file,[{"reactant":rmol,"product":pmol,"reaction":cls.metal+"_adatom_fcc_to_hcp"}])
        #the only starting point is the relaxed fcc adatom slab, the hcp configuration is built from it
        cls.slab_path = os.path.join(cls.path,"slab.xyz")
        write(cls.slab_path,R)
        cls.hcp_path = os.path.join(cls.path,"hcp.xyz")
        write(cls.hcp_path,P)
        #the reference slab folder only has the unrelaxed bare slab, the workflow optimizes it and computes its vibrations
        cls.reference_slab_path = os.path.join(cls.path,"reference_slab")
        os.makedirs(cls.reference_slab_path)
        bare = ase.build.fcc111(cls.metal,(3,3,3),vacuum=10.0)
        bare.set_constraint(FixAtoms(indices=list(range(9))))
        write(os.path.join(cls.reference_slab_path,"slab_init.xyz"),bare)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.path)

    def get_workflow(self,name):
        lpad_name = os.path.join(os.path.split(self.path)[0],"my_launchpad.yaml")
        return PyntaConfiguration(self.path,self.rxns_file,self.slab_path,"EMT",{},name,launchpad_path=lpad_name,num_jobs=1,
                                  fmaxopt=0.02,max_retry_rounds=2,reference_slab_paths=self.reference_slab_path,metal=self.metal,facet="fcc111")

    def get_unique_name(self,lpad,name):
        wfnames = [lpad.get_wf_summary_dict(wf_id)['name'] for wf_id in lpad.get_wf_ids()]
        ind = 0
        while name+str(ind) in wfnames:
            ind += 1
        return name+str(ind)

    def check_transition_state(self,ts_path):
        info = json.load(open(os.path.join(ts_path,"info.json")))
        self.assertEqual(info["reactant_configuration"],"config0")
        self.assertEqual(info["product_configuration"],"config1")
        validated = [g for g in info["guesses"] if os.path.exists(os.path.join(ts_path,str(g["index"]),"irc_validation.json"))]
        self.assertGreater(len(validated),0)
        for g in validated:
            d = os.path.join(ts_path,str(g["index"]))
            v = json.load(open(os.path.join(d,"irc_validation.json")))
            self.assertTrue(v["valid"])
            self.assertTrue(v["vib_hessian"]) #the IRCs ran after the vibrations, starting from their Hessian
            for f in ["init.xyz","product.xyz","spring.xyz","opt.xyz","irc_forward.traj","irc_reverse.traj","vib.json_vib.json"]:
                self.assertTrue(os.path.exists(os.path.join(d,f)),f)
            #a first order saddle point: one imaginary frequency
            freqs = [complex(x) for x in json.load(open(os.path.join(d,"vib.json_vib.json")))["frequencies"]]
            self.assertEqual(len([x for x in freqs if abs(x.imag) > 1e-3]),1)
            barrier = read(os.path.join(d,"opt.xyz")).get_potential_energy() - read(g["reactant_xyz"]).get_potential_energy()
            self.assertGreater(barrier,0.0)
            self.assertLess(barrier,0.5)

    def check_postprocessing(self,lowest):
        """
        the reference slab was optimized and its free atom vibrations computed, no gas references were needed (only Pd),
        and the thermochemistry (28/27 of the 27 atom reference slab for each 28 atom configuration) and kinetics of
        the lowest energy structures (lowest: configuration name -> guess) were written
        """
        for f in ["slab.xyz","vib.json_vib.json","complete.sgnl","info.json"]:
            self.assertTrue(os.path.exists(os.path.join(self.reference_slab_path,f)),f)
        self.assertFalse(os.path.exists(os.path.join(self.path,"References","Gas")))
        summary = json.load(open(os.path.join(self.path,"postprocessing.json")))
        for name,k in lowest.items():
            self.assertEqual(summary["configurations"][name]["lowest_energy_valid"],k)
            spc = summary["configurations"][name][k]
            self.assertTrue(spc["valid"])
            self.assertAlmostEqual(spc["reference_coefficients"][0],28/27)
            self.assertEqual(spc["gas_reference_composition"],{})
            self.assertTrue(spc["thermo_references_available"])
            self.assertTrue(np.isfinite(spc["Hf298_kJ_per_mol"]) and np.isfinite(spc["S298_J_per_mol_K"]))
        ts = summary["reactions"]["TS0"]
        kin = ts[ts["lowest_barrier_valid"]]
        self.assertTrue(kin["valid"])
        self.assertEqual((kin["reactant_configuration"],kin["product_configuration"]),("config0","config1"))
        self.assertGreater(kin["barrier_forward_eV"],0.0)
        self.assertLess(kin["barrier_forward_eV"],0.5)
        self.assertAlmostEqual(kin["barrier_forward_eV"]-kin["barrier_reverse_eV"],kin["reaction_energy_eV"])
        self.assertEqual(len(kin["imaginary_frequencies_cm-1"]),1)
        self.assertTrue(all(k > 0 for k in kin["k_forward_s-1"].values()))
        self.assertGreater(kin["k_forward_s-1"]["1000.0"],kin["k_forward_s-1"]["298.15"])
        thermo = open(os.path.join(self.path,"thermo_library.py")).read()
        self.assertIn('label = "config0"',thermo)
        self.assertIn('label = "config1"',thermo)
        self.assertIn('label = "config0 <=> config1"',open(os.path.join(self.path,"reaction_library","reactions.py")).read())

    def test_optimization_thresholds(self):
        #optimizations converge to 0.02 eV/A by default and one that runs out of steps is accepted below 0.05 eV/A
        lpad_name = os.path.join(os.path.split(self.path)[0],"my_launchpad.yaml")
        pc = PyntaConfiguration(self.path,self.rxns_file,self.slab_path,"EMT",{},"thresholds",launchpad_path=lpad_name,
                                reference_slab_paths=self.reference_slab_path)
        _,opt,_ = pc.get_configuration_obj_dicts()
        self.assertEqual((opt["run_kwargs"]["fmax"],opt["fmaxhard"]),(0.02,0.05))
        self.assertEqual(pc.get_configuration_estimate_obj_dict()["opt_obj_dict"]["fmaxhard"],0.05)
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            try:
                a = ase.build.fcc111("Cu",(2,2,3),vacuum=8.0)
                a.set_constraint(FixAtoms(indices=list(range(8))))
                a.positions[-1,2] += 0.1
                write("init.xyz",a)
                for fmaxhard,accepted in ((0.0,False),(10.0,True)):
                    t = MolecularOptimizationTask({"xyz": "init.xyz","software": "EMT","label": "opt"+str(fmaxhard),"opt_method": "BFGS",
                                                   "run_kwargs": {"fmax": 1e-6,"steps": 2},"constraints": ["freeze fixed"],
                                                   "fmaxhard": fmaxhard,"ignore_errors": True})
                    action = t.run_task({})
                    self.assertEqual(action.stored_data["converged"],accepted)
                    self.assertEqual(os.path.exists("opt"+str(fmaxhard)+".xyz"),accepted)
            finally:
                os.chdir(cwd)

    def test_reference_prechecks(self):
        #the reference checks run while the workflow is built, before any calculation
        lpad_name = os.path.join(os.path.split(self.path)[0],"my_launchpad.yaml")
        path = os.path.join(self.path,"precheck")
        def build(rxns_file=None,reference=None,slab_path=None,**kwargs):
            pc = PyntaConfiguration(path,rxns_file if rxns_file else self.rxns_file,slab_path if slab_path else self.slab_path,"EMT",{},"precheck",
                                    launchpad_path=lpad_name,reference_slab_paths=reference if reference else self.reference_slab_path,**kwargs)
            pc.generate_configurations()
            return pc
        def reference_slab(name,atoms):
            d = os.path.join(self.path,name)
            os.makedirs(d,exist_ok=True)
            write(os.path.join(d,"slab_init.xyz"),atoms)
            return d

        #the 28 atom configurations built from the input slab keep its 9 fixed atoms, as does the bare reference slab
        pc = build()
        self.assertEqual([c["reference_coefficients"] for c in pc.configurations],[[28/27],[28/27]])

        #a reference slab frozen differently (two layers) cannot reference the configurations' vibrations
        bare = ase.build.fcc111(self.metal,(3,3,3),vacuum=10.0)
        bare.set_constraint(FixAtoms(indices=list(range(18))))
        two_layers = reference_slab("reference_two_layers",bare)
        with self.assertRaisesRegex(ValueError,"has no input slab or starting point with the frozen atoms.*slab.xyz: its frozen atoms or surface cell do not match"):
            build(reference=two_layers)
        #nor can a reference slab with a different surface cell
        wide = ase.build.fcc111(self.metal,(4,3,3),vacuum=10.0)
        wide.set_constraint(FixAtoms(indices=list(range(12))))
        with self.assertRaisesRegex(ValueError,"has no input slab or starting point with the frozen atoms"):
            build(reference=reference_slab("reference_wide",wide))
        #a reference slab of another metal cannot reference the Pd atoms
        ag = ase.build.fcc111("Ag",(3,3,3),vacuum=10.0)
        ag.set_constraint(FixAtoms(indices=list(range(9))))
        with self.assertRaisesRegex(ValueError,"additional reference slab"):
            build(reference=reference_slab("reference_Ag",ag))
        #the vibrations must cover exactly the free atoms
        with self.assertRaisesRegex(ValueError,"vib_constraints"):
            build(vib_constraints=["freeze up to 18"])

        #a reference slab that is not optimized yet is optimized before any configuration guess is generated, its
        #vibrations (computed with or without postprocessing) do not hold the guesses up
        fresh = reference_slab("reference_fresh",read(os.path.join(self.reference_slab_path,"slab_init.xyz")))
        for postprocess in [True,False]:
            pc = build(reference=fresh,postprocess=postprocess)
            pc.setup_reference_slabs()
            self.assertEqual([fw.name for fw in pc.fws],["slabopt","vib.jsonvib"]+(["reference_fresh_postprocessing"] if postprocess else []))
            pc.setup_configurations()
            for fw in pc.fws:
                if fw.name.startswith("Configguess"):
                    self.assertEqual([p.name for p in fw.parents],["slabopt"])

        #without postprocessing in the workflow the references are still computed and checked (postprocessing afterwards)
        pc = build(postprocess=False)
        self.assertTrue(pc.references)
        self.assertIsNone(pc.postprocess_obj_dict)
        self.assertEqual(pc.configurations[0]["reference_coefficients"],[28/27])

        #the colored vibration cutoff defaults to the middle of the gap between the input slab's metal neighbor shells,
        #one for every calculation
        from pynta.geometricanalysis import get_metal_nearest_neighbor_distance, get_colored_vibration_cutoff
        pc = build(vibration_method="colored")
        self.assertAlmostEqual(pc.vib_kwargs["cutoff"],get_colored_vibration_cutoff(read(self.slab_path)))
        self.assertTrue(get_metal_nearest_neighbor_distance(read(self.slab_path)) < pc.vib_kwargs["cutoff"] < 3.61)
        self.assertEqual(pc.get_configuration_obj_dicts()[2]["cutoff"],pc.vib_kwargs["cutoff"])
        self.assertEqual(build(vibration_method="colored",vibration_cutoff=3.0).vib_kwargs["cutoff"],3.0)

        #a configuration must have the same reference slabs in every reaction
        rxns = yaml.safe_load(open(self.rxns_file))
        rxns.append(dict(rxns[0],reaction="reverse",reactant=rxns[0]["product"],product=rxns[0]["reactant"],
                         reference_slabs=reference_slab("reference_other",read(os.path.join(self.reference_slab_path,"slab_init.xyz")))))
        rxns_file = os.path.join(self.path,"rxns_conflict.yaml")
        yaml.dump(rxns,open(rxns_file,"w"))
        with self.assertRaisesRegex(ValueError,"same reference slabs in every reaction"):
            build(rxns_file=rxns_file)

        #at runtime the estimate skips starting points whose guess cannot be referenced: the fcc adatom configuration
        #frozen in two layers ranks first (no bond changes) but the hcp adatom structure (two bond changes) is used
        fcc_two_layers = read(self.slab_path)
        fcc_two_layers.set_constraint(FixAtoms(indices=list(range(18))))
        bad_start = os.path.join(self.path,"fcc_two_layers.xyz")
        write(bad_start,fcc_two_layers)
        pc = build()
        c = [c for c in pc.configurations if c["name"] == "config0"][0]
        task = AtomBondConfigurationEstimate(dict(pc.get_configuration_estimate_obj_dict(),mol=c["adjlist"],name="config0",
                    path=os.path.join(path,"estimate","config0"),starting_points=[bad_start,self.hcp_path],
                    max_num_starting_points=1,spawn_jobs=False,reference_slabs=c["reference_slabs"]))
        task.run_task({})
        guess = json.load(open(os.path.join(path,"estimate","config0","0","guess.json")))
        self.assertEqual(guess["start_xyz"],self.hcp_path)
        self.assertGreater(guess["start_rank"][4],0) #it needed bond changes, the skipped start did not
        #without reference slabs the best ranked start is used
        task = AtomBondConfigurationEstimate(dict(pc.get_configuration_estimate_obj_dict(),mol=c["adjlist"],name="config0",
                    path=os.path.join(path,"estimate_unreferenced","config0"),starting_points=[bad_start,self.hcp_path],
                    max_num_starting_points=1,spawn_jobs=False))
        task.run_task({})
        self.assertEqual(json.load(open(os.path.join(path,"estimate_unreferenced","config0","0","guess.json")))["start_xyz"],bad_start)

        #with only the two layer frozen input slab nothing can be referenced, a starting point folder (reference slab
        #style, holding the hcp adatom structure) given in starting_point_paths makes the configurations buildable
        with self.assertRaisesRegex(ValueError,"has no input slab or starting point"):
            build(slab_path=bad_start)
        hcp_folder = reference_slab("hcp_starting_point",read(self.hcp_path))
        pc = build(slab_path=bad_start,starting_point_paths=[hcp_folder])
        self.assertIn(os.path.join(hcp_folder,"slab_init.xyz"),[xyz for xyz,atoms in get_atom_bond_starting_points(pc.starting_points)])

    def test_colored_vibration_workflow(self):
        #the workflow with colored finite difference vibrations, each displaced structure its own firework: the
        #configurations, transition state and reference slab all get them and the postprocessing waits for them
        returndir = os.getcwd()
        os.chdir(self.launchpath)
        try:
            path = os.path.join(self.path,"colored")
            reference = os.path.join(path,"reference_slab")
            os.makedirs(reference)
            shutil.copy(os.path.join(self.reference_slab_path,"slab_init.xyz"),reference)
            lpad_name = os.path.join(os.path.split(self.path)[0],"my_launchpad.yaml")
            pc = PyntaConfiguration(path,self.rxns_file,self.slab_path,"EMT",{},"tmp",launchpad_path=lpad_name,num_jobs=1,fmaxopt=0.02,
                                    reference_slab_paths=reference,metal=self.metal,facet="fcc111",vibration_method="colored",
                                    vibration_cutoff=3.0,parallel_vibrations=True)
            with self.assertRaises(ValueError):
                PyntaConfiguration(path,self.rxns_file,self.slab_path,"EMT",{},"tmp",launchpad_path=lpad_name,
                                   reference_slab_paths=reference,vibration_method="sparse")
            name = self.get_unique_name(pc.launchpad,"PyntaConfiguration_colored_functional_test_")
            pc.label = name
            pc.execute(launch=False)
            self.assertEqual(run_workflow(pc.launchpad,pc.fworker,name),"COMPLETED")
            vib_files = [os.path.join(reference,"vib.json_vib.json"),os.path.join(path,"Configurations","config0","0","vib.json_vib.json"),
                         os.path.join(path,"Configurations","config1","0","vib.json_vib.json")]
            summary = json.load(open(os.path.join(path,"postprocessing.json")))
            ts = summary["reactions"]["TS0"]
            vib_files.append(os.path.join(os.path.dirname(ts[ts["lowest_barrier_valid"]]["transition_state"]),"vib.json_vib.json"))
            for f in vib_files:
                vib = json.load(open(f))
                self.assertEqual((vib["method"],vib["cutoff"]),("colored finite differences",3.0),f)
            self.assertEqual(json.load(open(os.path.join(reference,"info.json")))["vibrations"]["generator"],"colored_vibrations_firework")
            kin = ts[ts["lowest_barrier_valid"]]
            self.assertTrue(kin["valid"])
            self.assertEqual(len(kin["imaginary_frequencies_cm-1"]),1)
            self.assertTrue(all(summary["configurations"][c][summary["configurations"][c]["lowest_energy_valid"]]["valid"] for c in ["config0","config1"]))
        finally:
            os.chdir(returndir)

    def test_configuration_workflow_and_retry(self):
        returndir = os.getcwd()
        os.chdir(self.launchpath)
        try:
            #the full workflow: each configuration optimized once, the transition state found and validated
            pc = self.get_workflow("tmp")
            name = self.get_unique_name(pc.launchpad,"PyntaConfiguration_functional_test_")
            pc.label = name
            pc.execute(launch=False)
            self.assertEqual([(c["name"],c["reactant_of"],c["product_of"]) for c in pc.configurations],[("config0",[0],[]),("config1",[],[0])])
            self.assertEqual(run_workflow(pc.launchpad,pc.fworker,name),"COMPLETED")
            #the guesses, spring optimizations, optimizations, saddle point searches and collects run inside the configuration
            #and transition state estimates: the only optimization firework is the reference slab's
            wf = pc.launchpad.workflows.find_one({"name": name},{"nodes": 1})
            tasks = Counter(f["spec"]["_tasks"][0]["_fw_name"] for f in pc.launchpad.fireworks.find({"fw_id": {"$in": wf["nodes"]}},{"spec._tasks._fw_name": 1}))
            self.assertEqual(tasks["{{pynta.tasks.AtomBondConfigurationEstimate}}"],2)
            self.assertEqual(tasks["{{pynta.tasks.AtomBondTSEstimate}}"],1)
            self.assertEqual(tasks["{{pynta.tasks.MolecularOptimizationTask}}"],1)
            for t in ["{{pynta.tasks.AtomBondSpringOptimizationTask}}","{{pynta.tasks.MolecularCollect}}"]:
                self.assertNotIn(t,tasks)

            confs = os.path.join(self.path,"Configurations")
            for c in ["config0","config1"]:
                self.assertEqual(sorted(p for p in os.listdir(os.path.join(confs,c)) if os.path.isdir(os.path.join(confs,c,p))),["0"])
                for f in ["0_init.xyz","guess.json","spring_0.xyz","0.xyz","vib.json_vib.json"]:
                    self.assertTrue(os.path.exists(os.path.join(confs,c,"0",f)),f)
            #the hcp adatom was built from the input slab, which is the fcc adatom configuration
            self.assertEqual(json.load(open(os.path.join(confs,"config1","0","guess.json")))["start_xyz"],self.slab_path)
            self.check_transition_state(os.path.join(self.path,"TS0"))
            self.assertEqual(get_wf_stored_data(pc.launchpad,name)["Configretry0"],[{"failed": []}])
            self.check_postprocessing({"config0": "0", "config1": "0"})

            #a failed hcp configuration: its optimized structure is gone and the start it was tried from ranks worse
            #than the optimized fcc configuration, so the retry rebuilds it from that and adds the transition state
            #estimate again, then the next round finds nothing to retry
            d = os.path.join(confs,"config1","0")
            for f in os.listdir(d):
                if f != "guess.json":
                    p = os.path.join(d,f)
                    shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
            guess = json.load(open(os.path.join(d,"guess.json")))
            guess["start_rank"] = [0,0,0,0,99,0,0]
            json.dump(guess,open(os.path.join(d,"guess.json"),"w"))
            shutil.rmtree(os.path.join(self.path,"TS0"))

            pc = self.get_workflow("tmp")
            name = self.get_unique_name(pc.launchpad,"PyntaConfiguration_retry_functional_test_")
            pc.generate_configurations()
            pc.setup_configurations()
            pc.setup_transition_states()
            pc.setup_retry()
            retry_fw = pc.fws[-1]
            self.assertEqual(retry_fw.name,"Configretry0")
            pc.launchpad.add_wf(Workflow([Firework(retry_fw.tasks,name=retry_fw.name,spec=retry_fw.spec)],name=name))
            self.assertEqual(run_workflow(pc.launchpad,pc.fworker,name),"COMPLETED")

            stored = get_wf_stored_data(pc.launchpad,name)
            fcc = os.path.join(confs,"config0","0","0.xyz")
            self.assertEqual(stored["Configretry0"],[{"failed": ["config1"], "retried": ["config1"]}])
            self.assertEqual(stored["Configretryconfig1_0"],[{}]) #the retry mode estimate found a better start, optimized it and added its vibrations
            self.assertEqual(stored["Configretry1"],[{"failed": []}])
            retried = json.load(open(os.path.join(confs,"config1","1","guess.json")))
            self.assertEqual(retried["start_xyz"],fcc)
            for f in ["1.xyz","vib.json_vib.json"]:
                self.assertTrue(os.path.exists(os.path.join(confs,"config1","1",f)),f)
            self.check_transition_state(os.path.join(self.path,"TS0"))
            self.check_postprocessing({"config0": "0", "config1": "1"})
        finally:
            os.chdir(returndir)

if __name__ == '__main__':
    unittest.main()
