import unittest
import os
import json
import numpy as np
import ase.build
from ase.io import read
from ase.optimize import BFGS
from ase.constraints import FixAtoms
from ase.calculators.emt import EMT
from pynta.transitionstate import *

def relax_emt(atoms):
    atoms = atoms.copy()
    atoms.set_constraint(FixAtoms(indices=list(range(9))))
    atoms.calc = EMT()
    BFGS(atoms,logfile=None).run(fmax=0.02,steps=500)
    return atoms

def adatom(site):
    atoms = ase.build.fcc111("Cu",(3,3,3),vacuum=10.0)
    ase.build.add_adsorbate(atoms,"Cu",2.0,site)
    return atoms

class FakeSIDT:
    """stands in for an SIDT: returns a fixed log stretch factor and node name (with data unless num_data is 0)"""
    class Node:
        def __init__(self,name,num_data):
            self.name = name
            self.rule = type("Rule",(),{"num_data":num_data})()
    def __init__(self,value,node="Root_child",fail=False,num_data=1):
        self.value = value
        self.node = node
        self.fail = fail
        self.root = FakeSIDT.Node("Root",1)
        self.nodes = {"Root":self.root,node:FakeSIDT.Node(node,num_data)}
    def evaluate(self,mol,trace=False):
        if self.fail:
            raise ValueError("no match")
        self.labeled = sorted(i for i,a in enumerate(mol.atoms) if a.label == "*")
        self.opposite = sorted(i for i,a in enumerate(mol.atoms) if a.label == "*o")
        return self.value,self.node

class AtomBondTSTest(unittest.TestCase):
    """transition state guesses between atom-bond configurations, for a Cu adatom hopping from an fcc to an hcp site"""

    @classmethod
    def setUpClass(cls):
        cls.R = relax_emt(adatom("fcc"))
        cls.P = relax_emt(adatom("hcp"))
        cls.map = get_atom_bond_reaction_map(cls.R,cls.P)

    def test_label_and_yaml_round_trip(self):
        rmol,pmol = label_atom_bond_reaction(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)
        labeled = [i for i,a in enumerate(rmol.atoms) if a.label]
        self.assertEqual(len(labeled),3) #the adatom, the atom it leaves and the atom it bonds to
        self.assertIn(27,labeled)
        for i in labeled:
            self.assertEqual(pmol.atoms[[j for j,r in self.map.items() if r == i][0]].label,rmol.atoms[i].label)
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","atom_bond_reaction_test.yaml")
        try:
            write_atom_bond_reaction_yaml(path,[{"reactant":rmol,"product":pmol,"reaction":"Cu adatom fcc to hcp"}])
            rxn = read_atom_bond_reaction_yaml(path)[0]
        finally:
            if os.path.exists(path):
                os.remove(path)
        self.assertEqual(rxn["reaction"],"Cu adatom fcc to hcp")
        self.assertTrue(rxn["reactant"].is_isomorphic(rmol,check_labels=True))
        self.assertTrue(rxn["product"].is_isomorphic(pmol,check_labels=True))
        #the label constrained mapping between the yaml Molecules and the mapping of the geometries consistent with them
        self.assertGreater(len(get_atom_bond_label_maps(rxn["reactant"],rxn["product"])),0)
        self.assertEqual(get_atom_bond_reaction_map(self.R,self.P,rxn["reactant"],rxn["product"]),self.map)

    def test_reaction_map_permuted_product(self):
        #the product geometry with its atoms in a different order maps back onto the moving adatom and unmoved atoms
        perm = list(range(len(self.P)))[::-1]
        P = self.P[perm]
        mapping = get_atom_bond_reaction_map(self.R,P)
        self.assertEqual(mapping,{k:perm[k] for k in range(len(P))})
        self.assertEqual(get_min_displacement_map(self.R,P),mapping)

    def test_ts_mol_and_reacting_bonds(self):
        ts_mol = get_atom_bond_ts_mol(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)
        reaction_bonds = [bd for bd in ts_mol.get_all_edges() if bd.is_reaction_bond()]
        self.assertEqual(len(reaction_bonds),2)
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        self.assertEqual(sorted(b["broken"] for b in reacting_bonds),[False,True])
        for b in reacting_bonds:
            self.assertIn(27,(b["ind1"],b["ind2"]))
            self.assertAlmostEqual(b["factor"],1.2)
            self.assertAlmostEqual(b["deq"],1.2*b["d"])
        self.assertEqual(len(potentials["atom_bond_potentials"]),2)
        self.assertEqual(len(potentials["atom_retention_potentials"]),len(ts_mol.get_all_edges())-2)
        #the starting geometry is about halfway between the reactant and product (exactly with linear interpolation)
        half = 0.5*np.linalg.norm(self.P.positions[27]-self.R.positions[27])
        self.assertAlmostEqual(np.linalg.norm(atoms.positions[27]-self.R.positions[27]),half,delta=0.05)
        linear = get_atom_bond_ts_guess(self.R,self.P,self.map,interpolation_method="linear")[0]
        self.assertAlmostEqual(np.linalg.norm(linear.positions[27]-self.R.positions[27]),half,places=6)
        #the IRC step: 0.1 A times the square root of the moving atoms' effective mass
        disp = get_atom_bond_reaction_displacement(self.R,self.P,self.map)
        self.assertAlmostEqual(np.linalg.norm(disp[27]),np.linalg.norm(self.P.positions[27]-self.R.positions[27]),places=6)
        disp[:,:] = 0.0
        disp[27] = 1.0
        self.assertAlmostEqual(get_atom_bond_irc_dx(self.R,disp),0.1*np.sqrt(self.R.get_masses()[27]))

    def test_stretch_models(self):
        ts_mol = get_atom_bond_ts_mol(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)
        _,_,_,bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        broken = {(b["ind1"],b["ind2"]) for b in bonds if b["broken"]}
        (bi,bj), = broken
        (fi,fj), = [(b["ind1"],b["ind2"]) for b in bonds if not b["broken"]]
        heuristic = HeuristicBondStretch(nonmetal=1.4,metal_nonmetal=1.25,metal=1.15)
        self.assertAlmostEqual(heuristic(ts_mol,bi,bj),1.15)
        self.assertAlmostEqual(heuristic.factor("nonmetal-metal"),1.25)
        #the tree sees the bond's atoms labeled "*" and its partners on the other side of the reaction "*o"
        mol = get_atom_bond_stretch_mol(ts_mol,bi,bj,broken)
        self.assertEqual(sorted(k for k,a in enumerate(mol.atoms) if a.label == "*"),[bi,bj])
        self.assertEqual([k for k,a in enumerate(mol.atoms) if a.label == "*o"],[fi if fj == 27 else fj])
        sidt = FakeSIDT(np.log(1.5))
        model = SIDTBondStretch(sidt,fallback=heuristic)
        self.assertAlmostEqual(model(ts_mol,fi,fj,broken),1.5)
        self.assertEqual((sidt.labeled,sidt.opposite),([fi,fj],[bi if bj == 27 else bj]))
        #fallbacks: only the root matches, the node has no data, evaluation fails; and the smallest factor
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(1.5),node="Root"),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(1.5),num_data=0),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(0.0,fail=True),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(0.8)),fallback=heuristic,min_factor=1.0)(ts_mol,bi,bj,broken),1.0)

    def test_ts_guess_and_saddle_emt(self):
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        guess,Espring = optimize_atom_bond_ts_guess(atoms,potentials,software=EMT(),fmax=0.05)
        for b in reacting_bonds:
            self.assertAlmostEqual(guess.get_distance(b["ind1"],b["ind2"],mic=True),b["deq"],delta=0.05)
        ts,converged = optimize_atom_bond_ts(guess,software=EMT(),fmax=0.02)
        self.assertTrue(converged)
        self.assertEqual(sorted(ts.constraints[0].get_indices()),list(range(9)))
        #the saddle is bonded to both the atom the adatom leaves and the one it moves to (a bridge site)
        nbrs = get_atom_bond_mol_neighbors(atoms_to_atom_bond_mol(ts))[27]
        for b in reacting_bonds:
            self.assertIn(b["ind1"] if b["ind2"] == 27 else b["ind2"],nbrs)

    def test_validate_atom_bond_ts(self):
        valid = validate_atom_bond_ts(self.R,self.P,self.R,self.P)
        self.assertTrue(valid["valid"])
        self.assertEqual((valid["forward"]["matches"],valid["reverse"]["matches"]),("reactant","product"))
        same = validate_atom_bond_ts(self.P,self.P,self.R,self.P)
        self.assertFalse(same["valid"])
        self.assertTrue(same["same_endpoints"])
        self.assertEqual(same["forward"]["matches"],"product")
        #an endpoint with identical atoms exchanged (the adatom and a surface atom) is still the reactant
        perm = list(range(len(self.R)))
        perm[18],perm[27] = 27,18
        swapped = validate_atom_bond_ts(self.R[perm],self.P,self.R,self.P)
        self.assertEqual(swapped["forward"]["matches"],"reactant")
        self.assertTrue(swapped["valid"])

    def test_interpolation_exchange(self):
        #an Au adatom and a Cu surface atom exchanging places pass through each other on the straight line between
        #the reactant and product, the IDPP start keeps them apart
        R = self.R.copy(); R.set_constraint(self.R.constraints)
        R[27].symbol = "Au"
        surf = sorted(get_atom_bond_mol_neighbors(atoms_to_atom_bond_mol(R))[27],key=lambda j: -R.positions[j,2])[0]
        P = R.copy(); P.set_constraint(R.constraints)
        P.positions[27],P.positions[surf] = R.positions[surf].copy(),R.positions[27].copy()
        mapping = {i:i for i in range(len(R))}
        for method,closest in (("linear",lambda d: self.assertLess(d,0.1)),("idpp",lambda d: self.assertGreater(d,1.5))):
            a = get_atom_bond_interpolation(R,P,mapping,method=method)
            closest(a.get_distance(27,surf,mic=True))
            self.assertTrue(np.allclose(a.positions[:9],R.positions[:9]))  #fixed atoms stay

    def test_stretch_training_data(self):
        #a saddle from the guess (stand in for a validated transition state) gives one datum per reacting bond
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        ts,_ = optimize_atom_bond_ts_guess(atoms,potentials,software=EMT(),fmax=0.05)
        data = get_atom_bond_stretch_data(self.R,self.P,ts,reaction="cu_hop")
        self.assertEqual(sorted(d["kind"] for d in data),["broken","formed"])
        for d,b in zip(sorted(data,key=lambda x: x["kind"]),sorted(reacting_bonds,key=lambda x: not x["broken"])):
            self.assertAlmostEqual(d["factor"],ts.get_distance(b["ind1"],b["ind2"],mic=True)/b["d"],places=6)
            self.assertAlmostEqual(d["value"],np.log(d["factor"]))
            self.assertEqual(sorted(l.split()[1] for l in d["mol"].splitlines() if l.split() and l.split()[1].startswith("*")),["*","*","*o"])
        #the two bonds are not symmetry equivalent so they stay separate datums, a duplicate merges
        datums = get_atom_bond_stretch_datums(data+[data[0]])
        self.assertEqual([d.weight for d in datums],[2.0,1.0])
        self.assertEqual(datums[0].reaction,"cu_hop")
        #reaction set round trip, training and reloading the tree
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","atom_bond_ts_reactions_test")
        tree_file = path+"_tree.json"
        try:
            save_atom_bond_ts_reaction("cu_hop",self.R,self.P,ts,comment="EMT test",path=path,software=EMT(),level_of_theory="EMT")
            reactions = read_atom_bond_ts_reactions(path)
            self.assertEqual(list(reactions),["cu_hop"])
            R2,P2,TS2,entry = reactions["cu_hop"]
            self.assertTrue(np.allclose(TS2.positions,ts.positions))
            self.assertEqual(sorted(TS2.constraints[0].get_indices()),list(range(9)))
            self.assertEqual(entry["comment"],"EMT test")
            ets = ts.copy(); ets.calc = EMT(); er = self.R.copy(); er.calc = EMT()
            self.assertAlmostEqual(entry["barrier_forward"],ets.get_potential_energy()-er.get_potential_energy())
            self.assertEqual(entry["level_of_theory"],"EMT")
            #the 2D representations: labeled reactant and product Molecules, the TS Molecule and the atom map
            rxn = read_atom_bond_reaction_yaml(os.path.join(path,"cu_hop","reaction.yaml"))[0]
            self.assertTrue(rxn["reactant"].is_isomorphic(label_atom_bond_reaction(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)[0],check_labels=True))
            self.assertEqual({int(k):v for k,v in rxn["product_to_reactant_map"].items()},self.map)
            self.assertIn(",R}",rxn["transition_state"])   # the reacting bonds
            data2 = write_atom_bond_stretch_training_data(path,out_file=path+"_data.json")
            self.assertEqual(len(data2),2)
            tree = train_atom_bond_stretch_sidt(data2,out_file=tree_file)
            loaded = load_atom_bond_stretch_sidt(tree_file)
            model = SIDTBondStretch(loaded,min_factor=0.9)
            broken = {(b["ind1"],b["ind2"]) for b in reacting_bonds if b["broken"]}
            #refitting to one bond's datum gives every node that datum's value
            single = get_atom_bond_stretch_datums(data2[:1])
            loaded.fit_tree(single)
            self.assertAlmostEqual(loaded.evaluate(single[0].mol),single[0].value)
            self.assertTrue(all(n.rule.num_data in (0,1) for n in loaded.nodes.values()))
            loaded.fit_tree(get_atom_bond_stretch_datums(data2))
            for b in reacting_bonds:  #the tree reproduces its training values (their mean, the two bonds look the same to it)
                f = [d["factor"] for d in data if d["bond"] == [b["ind1"],b["ind2"]]][0]
                self.assertAlmostEqual(model(ts_mol,b["ind1"],b["ind2"],broken_pairs=broken),max(f,0.9),places=3)
        finally:
            import shutil
            shutil.rmtree(path,ignore_errors=True)
            for f in (tree_file,path+"_data.json"):
                if os.path.exists(f):
                    os.remove(f)

    def test_shipped_stretch_sidt(self):
        #the reaction set, training data and tree saved in pynta/models are consistent: every reaction has its
        #geometries and the training data covers every reaction
        reactions = json.load(open(os.path.join(atom_bond_ts_reactions_path,"reactions.json")))
        for name in reactions:
            for label in ("reactant","product","ts"):
                self.assertTrue(os.path.exists(os.path.join(atom_bond_ts_reactions_path,name,label+".xyz")))
        data = json.load(open(atom_bond_ts_training_file))
        self.assertEqual({d["reaction"] for d in data},set(reactions))
        #on vacancy formation reactions, where one stretch factor for every bond is a poor estimate, the tree is
        #closer to the TS factors than the heuristic
        tree = load_atom_bond_stretch_sidt()
        h = HeuristicBondStretch()
        heur = lambda d: np.log(h.factor(get_atom_bond_stretch_pair_kind(d)))
        sample = get_atom_bond_stretch_datums([d for d in data if d["reaction"] in ("Cu100_N_vacancy0","Ni100_C_vacancy0","Rh100_OH_vacancy1")])
        errs = [abs(tree.evaluate(d.mol)-d.value) for d in sample]
        self.assertTrue(all(np.isfinite(errs)))
        self.assertLess(np.mean(errs),np.mean([abs(heur(d)-d.value) for d in sample]))

    def run_mace_ts(self,R,P):
        calc = to_ase_software("MACECalculator",{"model_paths": os.environ["MACE_MH1_MODEL_PATH"], "device": "cpu",
                                                 "default_dtype": "float64", "dispersion": True, "head": "oc20_usemppbe"})
        mapping = get_atom_bond_reaction_map(R,P)
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(R,P,mapping)
        guess,_ = optimize_atom_bond_ts_guess(atoms,potentials,software=calc)
        ts,converged = optimize_atom_bond_ts(guess,software=calc)
        self.assertTrue(converged)
        forward,reverse,validation = run_and_validate_atom_bond_ts_ircs(ts,R,P,software=calc,product_to_reactant_map=mapping)
        return validation

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_adatom_hop_ts_mace(self):
        #needs the mass weighted IRC step (get_atom_bond_irc_dx), with Pynta's dx = 0.1 both IRCs end at the product
        calc = to_ase_software("MACECalculator",{"model_paths": os.environ["MACE_MH1_MODEL_PATH"], "device": "cpu",
                                                 "default_dtype": "float64", "dispersion": True, "head": "oc20_usemppbe"})
        def relax(atoms):
            atoms = atoms.copy()
            atoms.set_constraint(FixAtoms(indices=list(range(9))))
            atoms.calc = calc
            BFGS(atoms,logfile=None).run(fmax=0.02,steps=800)
            return atoms
        result = self.run_mace_ts(relax(adatom("fcc")),relax(adatom("hcp")))
        self.assertTrue(result["valid"])

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_pt211_O_hop_ts_mace(self):
        #O at the foot of a Pt(211) step hopping to bridge two step edge Pt, the first step of Pt35 moving to bond the O
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","Pt211_Pt_diffusion")
        result = self.run_mace_ts(read(os.path.join(path,"O_step_edge.xyz")),read(os.path.join(path,"O_step_edge_bridge.xyz")))
        self.assertTrue(result["valid"])

if __name__ == '__main__':
    unittest.main()
