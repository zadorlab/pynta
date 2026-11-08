import unittest
import os
import json
import shutil
import tempfile
import numpy as np
import ase.build
from ase.io import write
from ase.optimize import BFGS
from ase.constraints import FixAtoms
from ase.calculators.emt import EMT
from ase.vibrations import Vibrations
from pynta.postprocessing import *

def relaxed(atoms):
    atoms = atoms.copy()
    atoms.set_constraint(FixAtoms(indices=list(range(9))))
    atoms.calc = EMT()
    BFGS(atoms,logfile=None).run(fmax=0.01,steps=500)
    return atoms

def write_free_atom_vibrations(atoms,d):
    """optimized structure (with energy) and free atom vibrations as the workflow writes them: d/<name>.xyz and vib.json_vib.json"""
    os.makedirs(d,exist_ok=True)
    write(os.path.join(d,"opt.xyz"),atoms) #before the finite differences, which leave displaced results on the calculator
    fixed = get_fixed_atom_indices(atoms)
    a = atoms.copy()
    a.calc = EMT()
    vib = Vibrations(a,indices=[i for i in range(len(a)) if i not in fixed],name=os.path.join(d,"vib"))
    vib.run()
    with open(os.path.join(d,"vib.json_vib.json"),"w") as f:
        json.dump({"hessian": vib.get_vibrations().get_hessian_2d().tolist()},f)
    return os.path.join(d,"opt.xyz"),os.path.join(d,"vib.json_vib.json")

class AtomBondReferenceTest(unittest.TestCase):
    """referencing whole cell atom-bond configurations to reference slabs and gas phase references"""

    def test_reference_coefficients(self):
        slab = {"Pt": 36}
        #a vacancy uses (N-1)/N of the slab, an adatom (N+1)/N, adsorbate atoms come from the gas references
        self.assertEqual(get_atom_bond_reference_coefficients({"Pt": 35},[slab])[0],[35/36])
        coefs,gas = get_atom_bond_reference_coefficients({"Pt": 37, "O": 1, "H": 1},[slab])
        self.assertAlmostEqual(coefs[0],37/36)
        self.assertEqual(gas,{"O": 1.0, "H": 1.0})
        #a reference slab with an adsorbate the configuration lacks leaves a negative gas reference composition
        coefs,gas = get_atom_bond_reference_coefficients({"Pt": 36},[{"Pt": 36, "O": 1}])
        self.assertEqual((coefs,gas),([1.0],{"O": -1.0}))
        #an alloy reference slab works while the configuration keeps its metal ratio
        alloy = {"Ag": 18, "Fe": 18}
        self.assertAlmostEqual(get_atom_bond_reference_coefficients({"Ag": 17, "Fe": 17},[alloy])[0][0],17/18)
        with self.assertRaisesRegex(ValueError,"additional reference slab"):
            get_atom_bond_reference_coefficients({"Ag": 17, "Fe": 18},[alloy])
        #a second reference slab references the metals independently
        coefs,gas = get_atom_bond_reference_coefficients({"Ag": 17, "Fe": 18},[alloy,{"Ag": 36}])
        self.assertTrue(np.allclose(coefs,[1.0,-1/36]))
        #redundant reference slabs would make the coefficients ambiguous
        with self.assertRaisesRegex(ValueError,"not independent"):
            get_atom_bond_reference_coefficients({"Ag": 17, "Fe": 18},[alloy,{"Ag": 36},{"Fe": 36}])
        #there is no gas reference for S and a metal configuration needs a reference slab
        with self.assertRaisesRegex(ValueError,"no gas phase references"):
            get_atom_bond_reference_coefficients({"Pt": 36, "S": 1},[slab])
        with self.assertRaisesRegex(ValueError,"needs a reference slab"):
            get_atom_bond_reference_coefficients({"Pt": 36},[])

    def test_frozen_atoms_match(self):
        #two frozen layers: a translated copy (also by a lattice vector) matches, a different stacking of the frozen layers does not
        slab = ase.build.fcc111("Cu",(3,3,4),vacuum=10.0)
        slab.set_constraint(FixAtoms(indices=list(range(18))))
        shifted = slab.copy()
        shifted.positions += np.array([0.7,0.3,1.5]) + slab.cell[0]/3
        shifted.wrap()
        self.assertTrue(atom_bond_frozen_atoms_match(shifted,slab))
        restacked = slab.copy()
        restacked.positions[9:18] += (slab.cell[0]+slab.cell[1])/9 #second frozen layer moved to the other hollow
        self.assertFalse(atom_bond_frozen_atoms_match(restacked,slab))
        self.assertEqual(len(get_atom_bond_reference_problems(restacked,[slab])),1)
        self.assertEqual(get_atom_bond_reference_problems(restacked,[slab,restacked]),[])
        #the free atoms do not matter
        moved = slab.copy()
        moved.positions[30] += np.array([0.5,0.0,0.5])
        self.assertTrue(atom_bond_frozen_atoms_match(moved,slab))

    def test_harmonic_vibrational_thermo(self):
        #the shared helper reproduces the harmonic oscillator formulas
        freqs = [100.0,500.0,1500.0]
        logQ,S,dH,Cv = get_harmonic_vibrational_thermo(freqs,[300.0])
        x = np.array(freqs) * 6.62607e-34 * 2.99792458e10 / 1.38065e-23 / 300.0
        self.assertAlmostEqual(np.exp(logQ[0]),np.prod(1.0/(1.0-np.exp(-x))))
        self.assertAlmostEqual(S[0],8.3144621*np.sum(-np.log(1.0-np.exp(-x)) + x*np.exp(-x)/(1.0-np.exp(-x))))
        self.assertAlmostEqual(dH[0],8.3144621*300.0*np.sum(x*np.exp(-x)/(1.0-np.exp(-x))))
        self.assertAlmostEqual(Cv[0],8.3144621*np.sum(x**2*np.exp(-x)/(1.0-np.exp(-x))**2))

    def test_atom_bond_surface_configuration(self):
        #a Cu adatom on Cu(111) referenced to the bare slab: 28/27 of the slab's ZPE corrected energy and vibrations
        d = tempfile.mkdtemp()
        try:
            slab = relaxed(ase.build.fcc111("Cu",(3,3,3),vacuum=10.0))
            ad = slab.copy()
            ase.build.add_adsorbate(ad,"Cu",2.0,"fcc")
            ad = relaxed(ad)
            slab_opt,slab_vib = write_free_atom_vibrations(slab,os.path.join(d,"slab"))
            ad_opt,ad_vib = write_free_atom_vibrations(ad,os.path.join(d,"ad"))
            slab_vibdata = get_free_atom_vibdata(slab_opt,slab_vib)
            ad_vibdata = get_free_atom_vibdata(ad_opt,ad_vib)
            self.assertEqual(sorted(ad_vibdata.get_indices()),list(range(9,28)))

            from pynta.geometricanalysis import atoms_to_atom_bond_mol
            spc = AtomBondSurfaceConfiguration(read(ad_opt),atoms_to_atom_bond_mol(ad),ad_vibdata,"Cu_adatom",
                                               [(read(slab_opt),slab_vibdata)],metal="Cu",facet="fcc111")
            spc.run()
            self.assertTrue(spc.valid)
            self.assertEqual(spc.valid_info,[])
            self.assertAlmostEqual(spc.reference_coefficients[0],28/27)
            self.assertEqual(spc.gas_composition,{})
            Eref = 28/27*(slab.get_potential_energy()+slab_vibdata.get_zero_point_energy())
            self.assertAlmostEqual(spc.Eslab,Eref)
            #no gas references, so the 0 K heat of formation is the ZPE corrected energy relative to the reference
            self.assertAlmostEqual(spc.heat_of_formation_0K,(ad.get_potential_energy()+ad_vibdata.get_zero_point_energy()-Eref)*96.485*1000.0)
            #the vibrational entropy is the adatom configuration's minus 28/27 of the slab's
            real = lambda v: [np.complex128(x).real for x in v.get_frequencies() if np.complex128(x).real != 0]
            S_ad = get_harmonic_vibrational_thermo(real(ad_vibdata),[298.15])[1][0]
            S_slab = get_harmonic_vibrational_thermo(real(slab_vibdata),[298.15])[1][0]
            self.assertAlmostEqual(spc.S[0],S_ad-28/27*S_slab)
            self.assertTrue(np.isfinite(spc.H[0]) and hasattr(spc,"nasa"))

            #a configuration whose frozen atoms differ from the reference slab's is flagged invalid
            moved = read(ad_opt)
            moved.set_constraint(FixAtoms(indices=list(range(18))))
            self.assertEqual(len(get_atom_bond_reference_problems(moved,[read(slab_opt)])),1)
            #a transition state without an imaginary frequency (here the adatom minimum) is flagged invalid
            self.assertEqual(get_imaginary_frequencies(ad_vibdata),[])
            ts = AtomBondSurfaceConfiguration(read(ad_opt),atoms_to_atom_bond_mol(ad),ad_vibdata,"Cu_adatom",
                                              [(read(slab_opt),slab_vibdata)],metal="Cu",facet="fcc111",is_TS=True)
            self.assertFalse(ts.valid)
            self.assertEqual(ts.valid_info,["the transition state has no imaginary frequency"])
            #vibrations that do not cover the free atoms are rejected
            with self.assertRaises(ValueError):
                get_free_atom_vibdata(ad_opt,slab_vib)
        finally:
            shutil.rmtree(d)

if __name__ == '__main__':
    unittest.main()

class ColoredVibrationsTest(unittest.TestCase):
    """colored finite difference vibrations (colored_vibrations_firework) against standard ASE finite differences"""

    @classmethod
    def setUpClass(cls):
        cls.d = tempfile.mkdtemp()
        slab = ase.build.fcc111("Cu",(4,4,3),vacuum=10.0)
        slab.set_constraint(FixAtoms(indices=list(range(16))))
        slab.calc = EMT()
        BFGS(slab,logfile=None).run(fmax=0.01,steps=500)
        cls.xyz = os.path.join(cls.d,"slab.xyz")
        write(cls.xyz,slab)
        cls.free = list(range(16,48))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.d)

    def run_in(self,name,fw):
        """run a firework's tasks (and any detoured fireworks') in their own directory, as a launcher would"""
        d = os.path.join(self.d,name)
        os.makedirs(d,exist_ok=True)
        cwd = os.getcwd()
        os.chdir(d)
        try:
            out = []
            for t in fw.tasks:
                action = t.run_task({})
                if action and action.detours:
                    for k,sub in enumerate(action.detours[0].fws):
                        out.extend(self.run_in(name+"_"+str(k),sub))
                if action and action.stored_data:
                    out.append(action.stored_data)
            return out
        finally:
            os.chdir(cwd)

    def frequencies(self,out_dir,label):
        return np.array([np.complex128(x).real for x in json.load(open(os.path.join(out_dir,label+"_vib.json")))["frequencies"]])

    def test_colored_vibration_cutoff(self):
        #the default cutoff is the middle of the largest gap between the metal neighbor shells: between the first and second
        #shells of fcc metals, between the second and third of bcc metals, adatoms do not move the nearest neighbor distance
        cu = read(self.xyz)
        nn = get_metal_nearest_neighbor_distance(cu)
        self.assertAlmostEqual(nn,3.61/np.sqrt(2),delta=0.05)
        ad = cu.copy()
        top = max(range(len(cu)),key=lambda i: cu.positions[i,2])
        ad.append(ase.Atom("Cu",cu.positions[top]+np.array([0.0,0.0,2.3]))) #an adatom on top of a surface atom
        self.assertAlmostEqual(get_metal_nearest_neighbor_distance(ad),nn,delta=1e-6)
        cutoff = get_colored_vibration_cutoff(cu)
        self.assertAlmostEqual(cutoff/nn,(1.0+np.sqrt(2))/2,delta=0.05)
        fe = ase.build.bcc110("Fe",(3,3,4),vacuum=10.0,a=2.87)
        self.assertTrue(2.87 < get_colored_vibration_cutoff(fe) < 2.87*np.sqrt(2))
        #several structures share one cutoff
        shifted = cu.copy()
        shifted.positions += np.array([0.4,0.7,1.0])
        self.assertAlmostEqual(get_colored_vibration_cutoff([cu,shifted]),cutoff)
        #a narrow gap is accepted with a warning
        slightly = cu.copy()
        slightly.positions += np.random.default_rng(0).normal(0.0,0.14,slightly.positions.shape) #a gap of about 0.05 x nn
        with self.assertLogs(level="WARNING") as logs:
            get_colored_vibration_cutoff(slightly)
        self.assertTrue(any("only" in m for m in logs.output))
        #shells smeared together (here by large random displacements) have no clear gap, a cutoff must be given
        smeared = cu.copy()
        smeared.positions += np.random.default_rng(0).normal(0.0,0.25,smeared.positions.shape)
        with self.assertRaisesRegex(ValueError,"not clearly separated"):
            get_colored_vibration_cutoff(smeared)
        with self.assertRaisesRegex(ValueError,"needs metal atoms"):
            get_colored_vibration_cutoff(ase.build.molecule("H2O"))
        #the firework uses it when no cutoff is given
        from pynta.tasks import colored_vibrations_firework
        out = os.path.join(self.d,"default_out"); os.makedirs(out)
        self.run_in("default",colored_vibrations_firework(self.xyz,"EMT","vib.json",out_path=out,constraints=["freeze fixed"]))
        self.assertAlmostEqual(json.load(open(os.path.join(out,"vib.json_vib.json")))["cutoff"],cutoff)

    def test_colored_vibrations(self):
        from pynta.tasks import vibrations_firework, colored_vibrations_firework
        standard_dir = os.path.join(self.d,"standard_out"); os.makedirs(standard_dir)
        self.run_in("standard",vibrations_firework(self.xyz,"EMT","vib.json",software_kwargs={},out_path=standard_dir,constraints=["freeze fixed"]))
        H_standard = np.array(json.load(open(os.path.join(standard_dir,"vib.json_vib.json")))["hessian"])
        f_standard = self.frequencies(standard_dir,"vib.json")

        #a cutoff covering the whole cell puts every atom in its own group: the standard finite differences, exactly
        big_dir = os.path.join(self.d,"big_out"); os.makedirs(big_dir)
        stored = self.run_in("big",colored_vibrations_firework(self.xyz,"EMT","vib.json",out_path=big_dir,constraints=["freeze fixed"],cutoff=30.0))
        self.assertEqual(stored[0]["groups"],32)
        self.assertTrue(np.allclose(np.array(json.load(open(os.path.join(big_dir,"vib.json_vib.json")))["hessian"]),0.5*(H_standard+H_standard.T),atol=1e-8))

        #a short cutoff needs far fewer force calculations and gives nearly the same frequencies
        serial_dir = os.path.join(self.d,"serial_out"); os.makedirs(serial_dir)
        stored = self.run_in("serial",colored_vibrations_firework(self.xyz,"EMT","vib.json",out_path=serial_dir,constraints=["freeze fixed"],cutoff=3.0))
        self.assertEqual(stored[0]["vibrating_atoms"],32)
        self.assertLessEqual(stored[0]["force_calls"],6*32//2) #16 groups for 32 atoms in this 10 A cell
        f_colored = self.frequencies(serial_dir,"vib.json")
        self.assertLess(np.max(np.abs(f_colored-f_standard)),15.0)
        for f in ["vib.json_vib.json","vib.0.traj"]:
            self.assertTrue(os.path.exists(os.path.join(serial_dir,f)),f)
        #the groups are distance-2 independent: no vibrating atom is within the cutoff of two atoms of a group
        slab = read(self.xyz)
        groups,neighbors = get_colored_vibration_groups(slab,self.free,3.0)
        self.assertEqual(sorted(i for g in groups for i in g),list(range(32)))
        for g in groups:
            self.assertTrue(np.all(neighbors[:,g].sum(axis=1) <= 1))

        #parallel: one firework per displaced structure and an assembly firework, the same result as serial
        parallel_dir = os.path.join(self.d,"parallel_out"); os.makedirs(parallel_dir)
        fw = colored_vibrations_firework(self.xyz,"EMT","vib.json",out_path=parallel_dir,constraints=["freeze fixed"],cutoff=3.0,parallel=True)
        action = fw.tasks[0].run_task({})
        detour = action.detours[0]
        self.assertEqual(len(detour.fws),stored[0]["force_calls"]+1) #the forces fireworks and the assembly
        self.run_in("parallel",fw)
        self.assertTrue(np.allclose(np.array(json.load(open(os.path.join(parallel_dir,"vib.json_vib.json")))["hessian"]),
                                    np.array(json.load(open(os.path.join(serial_dir,"vib.json_vib.json")))["hessian"]),atol=1e-10))
        #the output is read by the postprocessing like the standard vibrations
        vibdata = get_free_atom_vibdata(self.xyz,os.path.join(parallel_dir,"vib.json_vib.json"))
        self.assertEqual(sorted(vibdata.get_indices()),self.free)

class RunTrainingReactionsTest(unittest.TestCase):
    """stretch factor training reactions extracted from a postprocessed PyntaConfiguration run"""

    def setUp(self):
        slab = ase.build.fcc111("Cu",(3,3,3),vacuum=10.0)
        R,P = slab.copy(),slab.copy()
        ase.build.add_adsorbate(R,"Cu",2.0,"fcc")
        ase.build.add_adsorbate(P,"Cu",2.0,"hcp")
        self.R,self.P = relaxed(R),relaxed(P)
        self.TS = self.R.copy()
        self.TS.positions[-1] = (self.R.positions[-1]+self.P.positions[-1])/2 #a bridge site guess stands in for the saddle point
        self.dir = tempfile.mkdtemp()
        self.run = os.path.join(self.dir,"run")
        n = len(self.R)
        #the product configuration was optimized with its atoms in another order: its Molecule (the reaction's product
        #Molecule, in self.P's order) is tracked onto the structure by its guess's mol_to_atoms_map
        self.rmol,self.pmol = atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P)
        self.P_source = self.P[list(range(n))[::-1]]
        for name,atoms,mol,m in (("config0",self.R,self.rmol,{i:i for i in range(n)}),("config1",self.P_source,self.pmol,{i:n-1-i for i in range(n)})):
            d = os.path.join(self.run,"Configurations",name,"0")
            os.makedirs(d)
            write(os.path.join(d,"0.xyz"),atoms)
            with open(os.path.join(d,"guess.json"),"w") as f:
                json.dump({"mol_to_atoms_map": {str(k):v for k,v in m.items()}},f)
            with open(os.path.join(self.run,"Configurations",name,"info.json"),"w") as f:
                json.dump({"name": name,"adjlist": mol.to_adjacency_list()},f)
        #the IRC endpoints are unoptimized structures near the minima
        self.ends = [a.copy() for a in (self.P,self.R)]
        for a in self.ends:
            a.positions[-1] += [0.05,0.0,0.05]
        #TS0: a valid target, TS1: a found reaction with a forward barrier under 0.05 eV, TS2: a saddle point with a second
        #imaginary mode of 80 cm^-1, TS3: excluded by name, TS4: validated through symmetry equivalent copies of the minima
        cases = [("hop",0.3,0.3,[150.0,10.0],False,True),("found_TS0_1",0.02,0.3,[150.0],True,True),("hop2",0.3,0.3,[150.0,80.0],False,True),
                 ("hop3",0.3,0.3,[150.0],False,True),("hop4",0.3,0.3,[150.0],False,False)]
        reactions,summary = [],{}
        for k,(name,Ef,Er,imag,found,exact) in enumerate(cases):
            d = os.path.join(self.run,"TS{}".format(k),"0")
            os.makedirs(d)
            write(os.path.join(d,"opt.xyz"),self.TS)
            write(os.path.join(d,"product.xyz"),self.P)
            write(os.path.join(d,"irc_forward_end.xyz"),self.ends[0])
            write(os.path.join(d,"irc_reverse_end.xyz"),self.ends[1])
            with open(os.path.join(d,"irc_validation.json"),"w") as f:
                json.dump({"forward": {"matches": "product" if exact else None,"isomorphic_to": ["product"]},
                           "reverse": {"matches": "reactant" if exact else None,"isomorphic_to": ["reactant"]},
                           "exact": exact,"symmetry_equivalent": not exact,"valid": True},f)
            #stored paths of the run where it was first run, since moved
            old = os.path.join(self.dir,"old_location")
            with open(os.path.join(self.run,"TS{}".format(k),"info.json"),"w") as f:
                json.dump({"guesses": [{"index": 0,"reactant_xyz": os.path.join(old,"Configurations","config0","0","0.xyz"),
                           "product_xyz": os.path.join(old,"TS{}".format(k),"0","product.xyz"),
                           "product_source_xyz": os.path.join(old,"Configurations","config1","0","0.xyz"),
                           "product_to_reactant_map": {str(i):i for i in range(n)},
                           "product_mol_to_atoms_map": {str(i):i for i in range(n)},"alignment": "tracked"}]},f)
            r = {"index": k,"reaction": name,"reactant": self.rmol.to_adjacency_list(),"product": self.pmol.to_adjacency_list(),
                 "reactant_configuration": "config0","product_configuration": "config1","product_configuration_map": {str(i):i for i in range(n)}}
            if found:
                r["found_from"] = "TS0/0"
            reactions.append(r)
            summary["TS{}".format(k)] = {"0": {"barrier_forward_eV": Ef,"barrier_reverse_eV": Er,"imaginary_frequencies_cm-1": imag},
                                        "lowest_barrier_valid": "0"}
        with open(os.path.join(self.run,"reactions.json"),"w") as f:
            json.dump(reactions,f)
        with open(os.path.join(self.run,"configurations.json"),"w") as f:
            json.dump([],f)
        with open(os.path.join(self.run,"postprocessing.json"),"w") as f:
            json.dump({"reactions": summary},f)

    def tearDown(self):
        shutil.rmtree(self.dir)

    def test_run_training_reactions(self):
        from pynta.transitionstate import read_atom_bond_ts_reactions, get_atom_bond_stretch_data, atom_bond_ts_reactions_path
        out_path,out_file = os.path.join(self.dir,"extracted"),os.path.join(self.dir,"extracted.json")
        #no barrier or imaginary mode filters by default; transition states validated through symmetry equivalent copies
        #are left out, their minima are not at their saddle point
        out = get_atom_bond_run_training_reactions(self.run,exclude=["hop3"],out_path=out_path,out_file=out_file)
        self.assertEqual([x["name"] for x in out["reactions"]],["hop","run_found_TS0_1","hop2"])
        self.assertEqual(sorted(n for n,_ in out["skipped"]),["hop3","hop4"])
        x = out["reactions"][0]
        #the minima the transition state was found between, not the IRC endpoints: the product as optimized, with the map
        #of its atoms onto the reactant's from the tracked mappings
        n = len(self.R)
        self.assertTrue(np.allclose(x["reactant"].positions,self.R.positions))
        self.assertTrue(np.allclose(x["product"].positions,self.P_source.positions))
        self.assertEqual(x["product_to_reactant_map"],{n-1-i:i for i in range(n)})
        self.assertEqual(x["alignment"],"tracked")
        expected = get_atom_bond_stretch_data(self.R,self.P,self.TS,{i:i for i in range(n)},reaction="hop")
        self.assertGreater(len(expected),0)
        self.assertEqual([(d["bond"],d["kind"]) for d in x["data"]],[(d["bond"],d["kind"]) for d in expected])
        self.assertTrue(np.allclose([d["value"] for d in x["data"]],[d["value"] for d in expected])) #xyz rounding
        #the reactions are written in the training set's format and their data in the training data file's, elsewhere
        self.assertEqual(sorted(read_atom_bond_ts_reactions(out_path)),["hop","hop2","run_found_TS0_1"])
        with open(out_file) as f:
            self.assertEqual(len(json.load(f)),sum(len(x["data"]) for x in out["reactions"]))
        #a tracked mapping that does not give the aligned product's bonds (here: shifted by one atom) is refused
        bad = os.path.join(self.run,"TS0","info.json")
        info = json.load(open(bad))
        info["guesses"][0]["product_mol_to_atoms_map"] = {str(i):(i+1)%n for i in range(n)}
        json.dump(info,open(bad,"w"))
        out = get_atom_bond_run_training_reactions(self.run,exclude=["hop3"])
        self.assertIn(("hop","the tracked product mapping does not give the aligned product's bonds"),out["skipped"])
        #the filters, when asked for
        out = get_atom_bond_run_training_reactions(self.run,min_barrier=0.05,max_secondary_imaginary_frequency=50.0)
        self.assertEqual([x["name"] for x in out["reactions"]],["hop3"])
        with self.assertRaises(ValueError):
            get_atom_bond_run_training_reactions(self.run,out_path=atom_bond_ts_reactions_path)
