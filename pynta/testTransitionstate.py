import unittest
import collections
import os
import json
import tempfile
import numpy as np
import ase.build
from ase.io import read
from ase.optimize import BFGS
from ase.constraints import FixAtoms
from ase.calculators.emt import EMT
from ase.vibrations import Vibrations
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

    def test_product_slab_map(self):
        #a product guess built from the reactant structure with the reaction's labeled Molecules has the product bonding
        #with the adatom moving from where it is in the reactant, and keeps the reactant atom order
        rmol,pmol = label_atom_bond_reaction(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)
        R = self.R[list(range(len(self.R)))[::-1]] #the reactant structure need not share the Molecule's atom order
        m = get_atom_bond_product_slab_map(rmol,pmol,R)
        guess,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(pmol,R,mol_slab_map=m)
        self.assertEqual(len(guess),len(R))
        self.assertEqual(sorted(mol_to_atoms_map.values()),list(range(len(R))))
        self.assertEqual(get_atom_bond_mismatches(guess,pmol,mol_to_atoms_map),([],[]))
        self.assertEqual(get_atom_bond_mismatches_permuted(guess,self.P),0)
        self.assertEqual(get_atom_bond_mismatches_permuted(R,self.R),0)
        #the configurations are distinguished by their connectivity, not their atom order
        self.assertTrue(atom_bond_mols_isomorphic(atoms_to_atom_bond_mol(R),rmol))
        self.assertFalse(atom_bond_mols_isomorphic(rmol,pmol))

    def test_aligned_product_and_starting_points(self):
        #a product optimized somewhere else in the cell (here shifted by a lattice vector, atoms reordered) is moved onto
        #the reactant's frame and atom order with the change where the labels put it
        rmol,pmol = label_atom_bond_reaction(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(self.P),self.map)
        P = self.P[list(range(len(self.P)))[::-1]]
        P.positions += P.cell[0]/3 + 2*P.cell[1]/3
        P.wrap()
        aligned = get_atom_bond_aligned_product(self.R,P,rmol,pmol)
        self.assertIsNotNone(aligned)
        self.assertEqual(aligned.get_chemical_symbols(),self.R.get_chemical_symbols())
        self.assertTrue(np.allclose(aligned.positions[:9],self.R.positions[:9])) #fixed atoms stay put
        self.assertEqual(get_atom_bond_mismatches_permuted(aligned,self.P),0)
        #with the tracked mappings of the Molecules onto the structures (rmol is in R's atom order, pmol in self.P's, which P
        #reverses) no correspondence is searched for, and the product lands in the same place, each atom where the
        #reaction's labels put it
        n = len(P)
        tracked,product_map = get_atom_bond_tracked_aligned_product(self.R,P,rmol,pmol,{i:i for i in range(n)},{i:n-1-i for i in range(n)})
        self.assertTrue(np.allclose(tracked.positions,aligned.positions))
        self.assertEqual(product_map,{p:r for p,r in self.map.items()})
        moved,rmap,pmap = get_atom_bond_aligned_product(self.R,P,rmol,pmol,return_maps=True)
        self.assertTrue(np.allclose(moved.positions,aligned.positions))
        self.assertEqual(get_atom_bond_mismatches(moved,pmol,pmap),([],[]))
        #a tracked mapping that is not a symmetry operation of the slab (two fixed atoms exchanged) is refused
        swapped = {i:n-1-i for i in range(n)}
        swapped[0],swapped[1] = swapped[1],swapped[0]
        self.assertIsNone(get_atom_bond_tracked_aligned_product(self.R,P,rmol,pmol,{i:i for i in range(n)},swapped))
        #a product whose adatom sits just past the cutoff from its hollow site atoms (borderline contacts) is still aligned,
        #by both the tracked mappings and a search
        Pb = self.P.copy()
        cut = get_atom_bond_cutoff("Cu","Cu")
        hollow = [j for i,j in get_atom_bond_graph_bonds(Pb) if i == 27] + [i for i,j in get_atom_bond_graph_bonds(Pb) if j == 27]
        hollow = [h for h in hollow if Pb.positions[h][2] < Pb.positions[27][2]-0.5]
        r = np.linalg.norm(Pb.get_distances(27,hollow,mic=True,vector=True)[:,:2],axis=1).max()
        Pb.positions[27,2] = Pb.positions[hollow,2].mean()+np.sqrt((cut+0.02)**2-r**2)
        self.assertTrue(all(cut < d < cut+0.05 for d in Pb.get_distances(27,hollow,mic=True)))
        self.assertFalse(atoms_match_atom_bond_mol(Pb,pmol,margin=0.0))
        self.assertTrue(atoms_match_atom_bond_mol(Pb,pmol))
        Pb = Pb[list(range(n))[::-1]]
        self.assertIsNotNone(get_atom_bond_tracked_aligned_product(self.R,Pb,rmol,pmol,{i:i for i in range(n)},{i:n-1-i for i in range(n)}))
        self.assertIsNotNone(get_atom_bond_aligned_product(self.R,Pb,rmol,pmol))
        #the reactant is not the product configuration, so it cannot be moved onto it
        self.assertIsNone(get_atom_bond_aligned_product(self.R,self.R,rmol,pmol))
        #starting points: only those closest in composition are ranked, so the bare slab (an atom short) is left out
        #while the reactant is there, and the bare slab is used when it is the only option
        bare = relax_emt(ase.build.fcc111("Cu",(3,3,3),vacuum=10.0))
        self.assertEqual([k for rank,k in rank_atom_bond_starting_points(pmol,[bare,self.R])],[1])
        ranked = rank_atom_bond_starting_points(pmol,[bare])
        self.assertEqual([k for rank,k in ranked],[0])
        self.assertEqual(ranked[0][0][:2],(1,1)) #one element count difference, one atom to add

    def test_starting_points(self):
        #starting points from an xyz file, a reference slab folder, a configuration folder, a Configurations folder and a
        #run folder, configuration structures only when they have their configuration's bonding
        import tempfile, shutil
        from ase.io import write
        d = tempfile.mkdtemp()
        try:
            run = os.path.join(d,"run")
            conf = os.path.join(run,"Configurations","config0")
            for prefix,atoms in [("0",self.R),("1",self.P)]: #the hcp structure does not have config0's bonding
                os.makedirs(os.path.join(conf,prefix))
                write(os.path.join(conf,prefix,prefix+".xyz"),atoms)
                json.dump({"prefix": prefix},open(os.path.join(conf,prefix,"guess.json"),"w"))
            json.dump({"name": "config0", "adjlist": atoms_to_atom_bond_mol(self.R).to_adjacency_list()},open(os.path.join(conf,"info.json"),"w"))
            os.makedirs(os.path.join(run,"TS0"))
            json.dump({"name": "rxn", "guesses": []},open(os.path.join(run,"TS0","info.json"),"w")) #no adjlist, not a configuration
            slab_dir = os.path.join(d,"reference_slab")
            os.makedirs(slab_dir)
            write(os.path.join(slab_dir,"slab_init.xyz"),self.P)
            xyz = os.path.join(d,"start.xyz")
            write(xyz,self.P)
            optimized = os.path.join(conf,"0","0.xyz")
            self.assertEqual([p for p,a in get_atom_bond_starting_points([xyz])],[xyz])
            self.assertEqual([p for p,a in get_atom_bond_starting_points([slab_dir])],[os.path.join(slab_dir,"slab_init.xyz")])
            for p in [conf,os.path.join(run,"Configurations"),run]:
                self.assertEqual([x for x,a in get_atom_bond_starting_points([p])],[optimized])
            #duplicates are removed and missing paths skipped
            starts = get_atom_bond_starting_points([xyz,run,conf,slab_dir,os.path.join(d,"missing")])
            self.assertEqual([x for x,a in starts],[xyz,optimized,os.path.join(slab_dir,"slab_init.xyz")])
            self.assertEqual(len(starts[1][1]),len(self.R))
        finally:
            shutil.rmtree(d)

    def test_configuration_guess_search_time_limit(self):
        #the guess search can run in its own time limited process, and starting points whose mapping timed out are skipped
        import tempfile, shutil, math, time
        from ase.io import write
        from pynta.utils import call_with_time_limit, CallTimeLimitError
        from pynta.tasks import run_configuration_guess_search
        self.assertEqual(call_with_time_limit(math.factorial,(6,),time_limit=60),720)
        with self.assertRaises(CallTimeLimitError):
            call_with_time_limit(time.sleep,(60,),time_limit=2)
        with self.assertRaises(ValueError): #exceptions in the child are raised again
            call_with_time_limit(math.factorial,(-1,),time_limit=60)
        d = tempfile.mkdtemp()
        try:
            xyz = os.path.join(d,"start.xyz")
            write(xyz,self.R)
            kwargs = {"mol_adjlist": atoms_to_atom_bond_mol(self.P).to_adjacency_list(), "starting_points": [xyz], "max_num": 1}
            direct,_ = run_configuration_guess_search(os.path.join(d,"conf"),"hcp",kwargs)
            limited,_ = run_configuration_guess_search(os.path.join(d,"conf"),"hcp",kwargs,time_limit=300)
            self.assertEqual([g[1] for g in direct],[xyz])
            self.assertTrue(np.allclose(limited[0][2].positions,direct[0][2].positions))
            json.dump([xyz],open(os.path.join(d,"conf","mapping_timeouts.json"),"w"))
            self.assertEqual(run_configuration_guess_search(os.path.join(d,"conf"),"hcp",kwargs)[0],[])
        finally:
            shutil.rmtree(d)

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
        #and every atom's coordination number, its non-reacting bonds, as in the training data's Molecules
        ncoord = [a.props["Ncoord"] for a in mol.atoms]
        self.assertEqual(ncoord,[sum(1 for b in a.bonds.values() if not b.is_reaction_bond()) for a in ts_mol.atoms])
        self.assertLess(ncoord[27],len(mol.atoms[27].bonds)) #the hopping adatom's reacting bonds do not count
        datum, = [d for d in get_atom_bond_stretch_datums(get_atom_bond_stretch_data(self.R,self.P,self.R,self.map)) if
                  sorted(k for k,a in enumerate(d.mol.atoms) if a.label == "*") == sorted((bi,bj))]
        self.assertEqual([a.props["Ncoord"] for a in datum.mol.atoms],ncoord)
        #coordination numbers of tree nodes survive writing and reading their groups, including 0
        g = Group().from_adjacency_list("1 * R u0 n0 {2,R}\n2 * R u0 n[7,8] {1,R}\n")
        g2 = Group().from_adjacency_list(g.to_adjacency_list())
        self.assertEqual([a.props.get("Ncoord") for a in g2.atoms],[[0],[7,8]])
        sidt = FakeSIDT(np.log(1.5))
        model = SIDTBondStretch(sidt,fallback=heuristic)
        self.assertAlmostEqual(model(ts_mol,fi,fj,broken),1.5)
        self.assertEqual((sidt.labeled,sidt.opposite),([fi,fj],[bi if bj == 27 else bj]))
        #fallbacks: only the root matches, the node has no data, evaluation fails; and the smallest factor
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(1.5),node="Root"),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(1.5),num_data=0),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(0.0,fail=True),fallback=heuristic)(ts_mol,bi,bj,broken),1.15)
        self.assertAlmostEqual(SIDTBondStretch(FakeSIDT(np.log(0.8)),fallback=heuristic,min_factor=1.0)(ts_mol,bi,bj,broken),1.0)

    def test_resonance_forms(self):
        from ase import Atoms
        #a bidentate formate over two neighboring top sites, its O 0.25 A further from the surface given index o2
        slab = self.R[:27]
        a,b = 18,19
        pa = slab.positions[a]
        pb = pa+slab.get_distance(a,b,mic=True,vector=True)
        mid = (pa+pb)/2
        def formate(raised):
            s = slab.copy()
            O1,O2 = mid+0.8*(pa-mid)+[0,0,2.0],mid+0.8*(pb-mid)+[0,0,2.0]
            s += Atoms("OCOH",positions=[O1+[0,0,0.25*(raised == 27)],mid+[0,0,2.7],O2+[0,0,0.25*(raised == 29)],mid+[0,0,3.8]])
            return s
        R,P = formate(29),formate(27)
        mr,mp = atoms_to_atom_bond_mol(R),atoms_to_atom_bond_mol(P)
        for mol in (mr,mp):
            self.assertEqual(sorted(get_atom_bond_mol_bonds(mol)),sorted(get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(R,bond_orders=False))))
            self.assertEqual(len(get_atom_bond_resonance_forms(mol)),2)
        #the covalent surface bond goes to the O closer to the surface, the C=O double bond to the other O
        site = lambda mol,o: [bd.order for nbr,bd in mol.atoms[o].edges.items() if nbr.element.symbol == "Cu"][0]
        self.assertEqual((site(mr,27),site(mr,29)),(1.0,0.0))
        self.assertEqual((site(mp,27),site(mp,29)),(0.0,1.0))
        self.assertEqual(mr.get_bond(mr.atoms[28],mr.atoms[29]).order,2.0)
        #comparisons do not depend on the resonance form: the reactant geometry validates against the product geometry's
        #Molecule (same connectivity), which in the other resonance form is not isomorphic by bond orders
        self.assertTrue(atom_bond_mols_isomorphic(mr,mp))
        v = validate_atom_bond_ts(R,P,R,P)
        self.assertEqual((v["forward"]["isomorphic_to"],v["reverse"]["isomorphic_to"]),(["reactant","product"],["reactant","product"]))
        #training data: each reacting bond once per resonance form that gives a different Molecule, weights summing to 1
        H = R.copy()
        H += Atoms("H",positions=[slab.positions[22]+[0,0,1.5]])
        H2 = H.copy()
        H2.positions[-1] = slab.positions[24]+[0,0,1.5]
        identity = {k:k for k in range(len(H))}
        data = get_atom_bond_stretch_data(H,H2,H,identity)
        bonds = collections.defaultdict(list)
        for d in data:
            bonds[(tuple(d["bond"]),d["kind"])].append(d["weight"])
        self.assertTrue(all(abs(sum(w)-1.0) < 1e-9 and len(w) <= 2 for w in bonds.values()))
        self.assertTrue(any(len(w) == 2 for w in bonds.values()))
        #prediction: the mean log stretch factor over the resonance forms
        class ResonanceSIDT(FakeSIDT):
            def evaluate(self,mol,trace=False):
                return (np.log(1.2) if mol.get_bond(mol.atoms[27],mol.atoms[28]).order == 1.0 else np.log(1.8)),"Root_child"
        ts_mol = get_atom_bond_ts_mol(atoms_to_atom_bond_mol(H),atoms_to_atom_bond_mol(H2),identity)
        (i,j),kind = next(k for k,w in bonds.items() if len(w) == 2)
        broken = {k[0] for k in bonds if k[1] == "broken"}
        self.assertAlmostEqual(SIDTBondStretch(ResonanceSIDT(0.0))(ts_mol,i,j,broken),np.sqrt(1.2*1.8))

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
        #the same hop at an equivalent site (the adatom moved by a surface lattice vector in both endpoints) connects
        #symmetry equivalent copies of the reactant and product, in either direction, and is the target reaction there;
        #the reactant and the product configuration at another hcp site are also connected, by a different reaction
        R2,P2 = self.R.copy(),self.P.copy()
        for a in (R2,P2):
            a.positions[27] += self.R.cell[0]/3
            a.wrap()
        shifted = validate_atom_bond_ts(R2,P2,self.R,self.P)
        self.assertEqual((shifted["forward"]["matches"],shifted["reverse"]["matches"]),(None,None))
        self.assertEqual((shifted["forward"]["isomorphic_to"],shifted["reverse"]["isomorphic_to"]),(["reactant"],["product"]))
        self.assertFalse(shifted["exact"])
        self.assertTrue(shifted["symmetry_equivalent"])
        self.assertTrue(shifted["equivalent_reaction"])
        self.assertTrue(shifted["valid"])
        self.assertTrue(validate_atom_bond_ts(P2,R2,self.R,self.P)["equivalent_reaction"])
        other = validate_atom_bond_ts(self.R,P2,self.R,self.P)
        self.assertEqual((other["forward"]["matches"],other["reverse"]["isomorphic_to"]),("reactant",["product"]))
        self.assertTrue(other["valid"])
        self.assertFalse(other["equivalent_reaction"])
        self.assertFalse(valid["symmetry_equivalent"]) #only when the endpoints are not the targets themselves
        self.assertTrue(valid["equivalent_reaction"])
        #two copies of the same configuration are not a reaction, even when the reactant and product are isomorphic
        self.assertFalse(validate_atom_bond_ts(R2,R2,self.R,self.R)["valid"])

    def test_configurations_match(self):
        from ase.calculators.singlepoint import SinglePointCalculator
        #the adatom pulled away from a surface atom to just inside the Cu-Cu bonding cutoff (about 3.24 A here), then the
        #two moved 0.05 A apart each, past it
        u = self.R.get_distance(18,27,mic=True,vector=True)
        u /= np.linalg.norm(u)
        ref = self.R.copy()
        ref.positions[27] += 0.75*u
        a = ref.copy()
        a.positions[27] += 0.05*u
        a.positions[18] -= 0.05*u
        self.assertEqual(get_atom_bond_mismatches_permuted(a,ref),1)
        self.assertTrue(atom_bond_configurations_match(a,ref))
        self.assertEqual(validate_atom_bond_ts(a,self.P,ref,self.P)["forward"]["matches"],"reactant")
        self.assertFalse(atom_bond_configurations_match(self.P,self.R)) #the hop moves the adatom too far
        b = a.copy()
        b.positions[27] += 0.2*u
        self.assertFalse(atom_bond_configurations_match(b,ref))
        #energies, when both have them, must agree too
        ref.calc = SinglePointCalculator(ref,energy=0.0)
        a.calc = SinglePointCalculator(a,energy=0.005)
        self.assertTrue(atom_bond_configurations_match(a,ref))
        a.calc = SinglePointCalculator(a,energy=0.05)
        self.assertFalse(atom_bond_configurations_match(a,ref))
        #a lower energy relaxation of the slab around the same adsorbate bonding matches further away, a higher one does not
        b.calc = SinglePointCalculator(b,energy=-0.05)
        self.assertFalse(atom_bond_configurations_match(b,ref)) #off by default: a lower structure may be another minimum
        self.assertTrue(atom_bond_configurations_match(b,ref,lower_max_energy=0.1))
        self.assertFalse(atom_bond_configurations_match(b,ref,lower_max_energy=0.04))
        b.calc = SinglePointCalculator(b,energy=0.05)
        self.assertFalse(atom_bond_configurations_match(b,ref,lower_max_energy=0.1))
        b.calc = SinglePointCalculator(b,energy=-0.05)
        b.positions[27] += 0.4*u #more than lower_max_displacement
        self.assertFalse(atom_bond_configurations_match(b,ref,lower_max_energy=0.1))
        hop = self.P.copy() #a metal atom hop is a different configuration even when it is lower in energy
        hop.calc = SinglePointCalculator(hop,energy=-0.05)
        r0 = self.R.copy()
        r0.calc = SinglePointCalculator(r0,energy=0.0)
        self.assertFalse(atom_bond_configurations_match(hop,r0,lower_max_energy=0.1))
        #a flipped bond to an adsorbate atom is a different configuration however small the move, unless both distances
        #are within atom_bond_cutoff_margin of the cutoff (a borderline contact)
        o = self.R.copy()
        o.symbols[27] = "O"
        cut = get_atom_bond_cutoff(o.get_chemical_symbols()[18],"O")
        o.positions[27] = o.positions[18]+(cut-0.1)*u
        o2 = o.copy()
        o2.positions[27] += 0.17*u
        self.assertEqual(get_atom_bond_mismatches_permuted(o2,o),1)
        self.assertFalse(atom_bond_configurations_match(o2,o))
        o.positions[27] = o.positions[18]+(cut-0.03)*u
        o2.positions[27] = o.positions[27]+0.06*u
        self.assertEqual(get_atom_bond_mismatches_permuted(o2,o),1)
        self.assertTrue(atom_bond_configurations_match(o2,o))

    def test_validate_atom_bond_ts_geometry(self):
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        guess,_ = optimize_atom_bond_ts_guess(atoms,potentials,software=EMT(),fmax=0.05)
        ts,converged = optimize_atom_bond_ts(guess,software=EMT(),fmax=0.02)
        ts.calc = EMT()
        free = [i for i in range(len(ts)) if i not in get_fixed_atom_indices(ts)]
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            try:
                vib = Vibrations(ts,indices=free,name="vib")
                vib.run()
                self.assertGreater(abs(vib.get_frequencies()[0].imag),0)
                mode = vib.get_mode(0)
                vib.write_mode(n=0)
                #the mode read back from the animated mode file is the same direction
                read_mode = get_atom_bond_imaginary_mode(os.path.join(d,"vib.0.traj"))
                self.assertAlmostEqual(abs(np.dot(read_mode.flatten(),mode.flatten()))/np.linalg.norm(read_mode)/np.linalg.norm(mode),1.0,places=3)
            finally:
                os.chdir(cwd)
        #the bridge saddle has the bonds of the reaction's TS and its mode stretches the bonds breaking and forming
        geo = validate_atom_bond_ts_geometry(ts,mode,self.R,self.P)
        self.assertTrue(geo["valid"])
        self.assertEqual((geo["missing_bonds"],geo["extra_bonds"]),([],[]))
        self.assertEqual(sorted((i,j) for i,j,a in geo["reaction_bond_alignments"]),
                         sorted(tuple(sorted((b["ind1"],b["ind2"]))) for b in reacting_bonds))
        self.assertTrue(all(a > 0.7 for i,j,a in geo["reaction_bond_alignments"]))
        self.assertTrue(all(a < 0.4 for i,j,a in geo["fixed_bond_alignments"]))
        #a mode moving the adatom straight up stretches its other bonds as much as the reaction bonds
        up = np.zeros((len(ts),3))
        up[27,2] = 1.0
        self.assertFalse(validate_atom_bond_ts_geometry(ts,up,self.R,self.P)["alignment_valid"])

        #both IRCs back at the reactant (a long IRC): valid through the geometry check, which a wrong mode fails
        irc = validate_atom_bond_ts(self.R,self.R,self.R,self.P)
        irc["irc_steps"] = {"forward": 20, "reverse": 20}
        res = validate_atom_bond_ts_result(irc,ts,mode,self.R,self.P)
        self.assertTrue(res["same_side"])
        self.assertFalse(res["short_irc"])
        self.assertTrue(res["valid"])
        self.assertEqual(res["validated_by"],"ts_geometry")
        self.assertIsNone(validate_atom_bond_ts_result(irc,ts,up,self.R,self.P)["validated_by"])
        self.assertEqual(validate_atom_bond_ts_result(dict(irc,valid=True,symmetry_equivalent=True),ts,mode,self.R,self.P)["validated_by"],
                         "irc_symmetry_equivalent")
        #one IRC at the reactant and the other at a different structure after long IRCs is not checked further, with a
        #short IRC it is
        neither = dict(irc,forward=dict(irc["forward"],matches=None,isomorphic_to=[]))
        self.assertNotIn("ts_geometry",validate_atom_bond_ts_result(neither,ts,mode,self.R,self.P))
        neither["irc_steps"] = {"forward": 2, "reverse": 20}
        short = validate_atom_bond_ts_result(neither,ts,mode,self.R,self.P)
        self.assertTrue(short["short_irc"])
        self.assertEqual(short["validated_by"],"ts_geometry")

    def test_irc_from_vib_hessian(self):
        from ase.calculators.singlepoint import SinglePointCalculator
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        guess,_ = optimize_atom_bond_ts_guess(atoms,potentials,software=EMT(),fmax=0.05)
        ts,converged = optimize_atom_bond_ts(guess,software=EMT(),fmax=0.02)
        ts.calc = EMT()
        fixed = get_fixed_atom_indices(ts)
        free = [i for i in range(len(ts)) if i not in fixed]
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            try:
                vib = Vibrations(ts,indices=free,name="vib")
                vib.run()
                Hf = vib.get_vibrations().get_hessian_2d()
                with open("vib.json_vib.json","w") as f:
                    json.dump({"hessian": Hf.tolist()},f)
                H = get_atom_bond_vib_hessian(ts,"vib.json_vib.json")
                #the free atoms' block is the vibrational Hessian, the fixed atoms are uncoupled
                self.assertEqual(H.shape,(3*len(ts),3*len(ts)))
                cart = [3*i+k for i in free for k in range(3)]
                self.assertTrue(np.allclose(H[np.ix_(cart,cart)],Hf))
                f0 = min(fixed)
                self.assertTrue(np.allclose(H[3*f0],np.eye(3*len(ts))[3*f0]))
                #a Hessian of other atoms is refused
                with open("bad_vib.json","w") as f:
                    json.dump({"hessian": Hf[:-3,:-3].tolist()},f)
                self.assertRaises(ValueError,get_atom_bond_vib_hessian,ts,"bad_vib.json")
                #the saddle correction moves a structure displaced along the imaginary mode back to the saddle point
                m = np.repeat(ts.get_masses(),3)
                v = np.linalg.eigh(H/np.sqrt(np.outer(m,m)))[1][:,0]/np.sqrt(m)
                off = ts.copy()
                off.set_constraint(ts.constraints)
                off.positions += 0.05*(v/np.linalg.norm(v)).reshape(-1,3)
                off.calc = EMT()
                shift = get_atom_bond_saddle_newton_shift(off,H,off.get_forces())
                self.assertTrue(np.allclose(shift[sorted(fixed)],0.0))
                before = np.linalg.norm(off.positions-ts.positions)
                self.assertLess(np.linalg.norm(off.positions+shift-ts.positions),0.3*before)
                #the IRC step from the imaginary mode's reduced mass: about the hopping Cu adatom's mass, and about 1
                #(H) if the adatom were that light
                cu = self.R.get_masses()[27]
                self.assertTrue(0.1*np.sqrt(0.5*cu) < get_atom_bond_mode_irc_dx(ts,H) <= 0.1*np.sqrt(cu)*1.001)
                light = ts.copy()
                light.set_masses([1.0 if i == 27 else mass for i,mass in enumerate(ts.get_masses())])
                self.assertAlmostEqual(get_atom_bond_mode_irc_dx(light,H),0.1,delta=0.02)
                #IRCs started from it connect the reactant and product, with the step from the imaginary mode
                forward,reverse = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H)
                self.assertLess(forward.info["saddle_shift"],0.05)
                self.assertTrue(validate_atom_bond_ts(forward,reverse,self.R,self.P)["valid"])
                forward,reverse,v = run_and_validate_atom_bond_ts_ircs(ts,self.R,self.P,software="EMT",software_kwargs={},hessian=H)
                self.assertTrue(v["valid"])
                self.assertAlmostEqual(v["dx"],get_atom_bond_mode_irc_dx(ts,H))
                #endpoints with the bonding of known configurations are taken to be them instead of being relaxed
                forward,reverse = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,configurations=(self.R,self.P))
                self.assertEqual(sorted([forward.info["configuration"],reverse.info["configuration"]]),[0,1])
                for end in (forward,reverse):
                    ref = (self.R,self.P)[end.info["configuration"]]
                    self.assertTrue(np.allclose(end.positions,ref.positions))
                    self.assertAlmostEqual(end.get_potential_energy(),ref.get_potential_energy())
                #a configuration in another atom order (two surface atoms swapped) is taken in the IRC's atom order
                perm = list(range(len(self.P)))
                perm[18],perm[19] = 19,18
                swapped = self.P[perm]
                swapped.calc = EMT()
                ends = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,configurations=(self.R,swapped))
                end, = [e for e in ends if e.info["configuration"] == 1]
                self.assertTrue(np.allclose(end.positions,self.P.positions))
                #the lowest mode from Lanczos iterations: the imaginary mode at the saddle, a real one at the reactant
                calc = get_atom_bond_calculator("EMT",{})
                mode = get_atom_bond_hessian_mode_displacement(ts,H)
                freq,_ = get_atom_bond_lowest_curvature(ts,calc,start=mode)
                self.assertAlmostEqual(freq,-abs(vib.get_frequencies()[0]),delta=0.05*abs(vib.get_frequencies()[0]))
                self.assertGreater(get_atom_bond_lowest_curvature(self.R,calc,start=mode,iterations=30)[0],0.0)
                #IRCs that stop at the saddle (no steps): their relaxed endpoints stay there unless they are displaced
                #along the imaginary mode, to opposite sides, until they reach minima
                Ets = ts.get_potential_energy()
                ends = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,steps=0,max_pushes=0)
                self.assertTrue(all(abs(e.get_potential_energy()-Ets) < 0.01 and e.info["irc_fallback"] is None for e in ends))
                self.assertFalse(validate_atom_bond_ts(*ends,self.R,self.P)["valid"])
                ends = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,steps=0)
                self.assertTrue(all(e.info["irc_fallback"] == "saddle 0.15" and e.info["lowest_frequency"] > 0 for e in ends))
                self.assertTrue(validate_atom_bond_ts(*ends,self.R,self.P)["valid"])
                #endpoints lower in energy than the configurations they match, with no barrier between them, keep their
                #own structures and energies, and validate only as such
                Rh,Ph = self.R.copy(),self.P.copy()
                Rh.calc = SinglePointCalculator(Rh,energy=self.R.get_potential_energy()+0.05)
                Ph.calc = SinglePointCalculator(Ph,energy=self.P.get_potential_energy()+0.05)
                ends = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,steps=0,configurations=(Rh,Ph))
                self.assertEqual(sorted(e.info["configuration"] for e in ends),[0,1])
                for e in ends:
                    ref = (Rh,Ph)[e.info["configuration"]]
                    self.assertAlmostEqual(e.info["lower_variant"],ref.get_potential_energy()-e.get_potential_energy())
                    self.assertAlmostEqual(e.info["lower_variant"],0.05,delta=0.005)
                self.assertTrue(validate_atom_bond_ts(*ends,Rh,Ph)["valid"]) #the same bonding
                #with a barrier between them (here an impossible path tolerance) they are taken to be the configurations
                ends = run_atom_bond_ts_ircs(ts,software="EMT",software_kwargs={},hessian=H,steps=0,configurations=(Rh,Ph),path_tol=-1.0)
                for e in ends:
                    ref = (Rh,Ph)[e.info["configuration"]]
                    self.assertIsNone(e.info["lower_variant"])
                    self.assertAlmostEqual(e.get_potential_energy(),ref.get_potential_energy())
            finally:
                os.chdir(cwd)

    def test_lower_variant_structures(self):
        from ase.calculators.singlepoint import SinglePointCalculator
        from pynta.tasks import register_atom_bond_lower_variants
        with tempfile.TemporaryDirectory() as run:
            configurations = []
            for k,atoms in enumerate((self.R,self.P)):
                mol = atoms_to_atom_bond_mol(atoms)
                configurations.append({"name": "config"+str(k), "adjlist": mol.to_adjacency_list()})
                os.makedirs(os.path.join(run,"Configurations","config"+str(k),"0"))
            with open(os.path.join(run,"configurations.json"),"w") as f:
                json.dump(configurations,f)
            with open(os.path.join(run,"reactions.json"),"w") as f:
                json.dump([{"index": 0, "reaction": "hop", "reactant_configuration": "config0", "product_configuration": "config1"}],f)
            ts_dir = os.path.join(run,"TS0","0")
            os.makedirs(ts_dir)
            lower = self.P.copy()
            lower.calc = SinglePointCalculator(lower,energy=-1.0)
            lower.info.update({"configuration": 1, "lower_variant": 0.03})
            same = self.R.copy()
            same.info.update({"configuration": 0, "lower_variant": None})
            registration = register_atom_bond_lower_variants(run,ts_dir,[("forward",same),("reverse",lower)])
            d = os.path.join(run,"Configurations","config1","1")
            self.assertEqual(registration,{"reaction": "TS0", "new_structures": [("config1",d)]})
            saved = read(os.path.join(d,"1.xyz"))
            self.assertTrue(np.allclose(saved.positions,self.P.positions))
            self.assertAlmostEqual(saved.get_potential_energy(),-1.0)
            with open(os.path.join(d,"guess.json"),"r") as f:
                guess = json.load(f)
            self.assertEqual(guess["found_from"],"TS0/0 reverse lower variant")
            self.assertEqual(len(guess["mol_to_atoms_map"]),len(self.P))
            self.assertFalse(os.path.exists(os.path.join(run,"Configurations","config0","1")))

    def test_vib_irc_dependency(self):
        #the IRCs added for a saddle point wait for its vibrations (they start from their Hessian), also without a
        #postprocessing firework
        import ase.io
        from pynta.tasks import MolecularCollect
        with tempfile.TemporaryDirectory() as d:
            xyz = os.path.join(d,"0","opt.xyz")
            os.makedirs(os.path.dirname(xyz))
            ase.io.write(xyz,self.R)
            task = MolecularCollect({"xyzs": [xyz], "check_symm": False, "fw_generators": [["atom_bond_vib_irc_fireworks"]],
                "fw_generator_dicts": [[{"vib_obj_dict": {"software": "EMT"}, "irc_obj_dict": {"software": "EMT"}}]],
                "out_names": [["irc"]], "future_check_symms": [], "label": "TS0", "repeats": None, "postprocess_obj_dict": None})
            wf = task.run_task({}).detours[0]
            names = {fw.fw_id: fw.name for fw in wf.fws}
            self.assertEqual({names[p]: [names[c] for c in ch] for p,ch in wf.links.items()},{"vib.jsonvib": ["irc_IRC"], "irc_IRC": []})

    def test_found_reaction(self):
        #the target is a hop to the equivalent fcc site one lattice vector away, but the saddle point is the fcc -> hcp hop:
        #its IRCs end at the reactant and at an hcp adatom, so the IRC task adds the reaction between them to the run (the
        #hcp adatom as a new configuration whose vibrations are added) and, run again, adds a second guess to that reaction
        import ase.io
        from pynta.tasks import atom_bond_irc_firework, vibrations_firework, run_fireworks_in_process
        from pynta.transitionstate import check_atom_bond_found_reaction
        from pynta.postprocessing import get_atom_bond_kinetics
        P2 = self.R.copy(); P2.set_constraint(self.R.constraints)
        P2.positions[27] += self.R.cell[0]/3
        identity = {i:i for i in range(len(self.R))}
        atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(self.R,self.P,self.map)
        guess,_ = optimize_atom_bond_ts_guess(atoms,potentials,software=EMT(),fmax=0.05)
        ts,converged = optimize_atom_bond_ts(guess,software=EMT(),fmax=0.02)
        ts.calc = EMT(); ts.get_potential_energy()
        free = [i for i in range(len(ts)) if i not in get_fixed_atom_indices(ts)]
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as run:
            try:
                os.chdir(run)
                #the bare slab as the reference slab, its vibrations and the reactant's computed like the workflow's
                ref = os.path.join(run,"reference")
                os.makedirs(ref)
                bare = relax_emt(self.R[:27])
                bare.calc = EMT(); bare.get_potential_energy()
                ase.io.write(os.path.join(ref,"slab.xyz"),bare)
                vibs = [vibrations_firework(os.path.join(ref,"slab.xyz"),"EMT","vib.json",out_path=os.path.join(ref,"vib.json"),
                                            constraints=["freeze fixed"])]
                rmol = atoms_to_atom_bond_mol(self.R)
                for a in rmol.atoms:
                    a.label = ""
                with open("configurations.json","w") as f:
                    json.dump([{"name": "config0", "adjlist": rmol.to_adjacency_list(), "reactant_of": [0], "product_of": [0],
                                "reference_slabs": [ref]}],f)
                lr,lp = label_atom_bond_reaction(atoms_to_atom_bond_mol(self.R),atoms_to_atom_bond_mol(P2),identity)
                with open("reactions.json","w") as f:
                    json.dump([{"index": 0, "reaction": "fcc_to_fcc", "reactant": lr.to_adjacency_list(), "product": lp.to_adjacency_list(),
                                "reactant_configuration": "config0", "product_configuration": "config0", "reference_slabs": [ref]}],f)
                os.makedirs(os.path.join("Configurations","config0","0"))
                rxyz = os.path.join(run,"Configurations","config0","0","0.xyz")
                R = self.R.copy(); R.calc = EMT(); R.get_potential_energy()
                ase.io.write(rxyz,R)
                with open(os.path.join(os.path.dirname(rxyz),"guess.json"),"w") as f:
                    json.dump({"prefix": "0"},f)
                vibs.append(vibrations_firework(rxyz,"EMT","vib.json",out_path=os.path.join(os.path.dirname(rxyz),"vib.json"),
                                                constraints=["freeze fixed"]))
                d = os.path.join(run,"TS0","0")
                os.makedirs(d)
                ase.io.write(os.path.join(d,"opt.xyz"),ts)
                ase.io.write(os.path.join(d,"product.xyz"),P2)
                with open(os.path.join(d,"ts_guess.json"),"w") as f:
                    json.dump({"index": 0, "reactant_xyz": rxyz, "product_xyz": os.path.join(d,"product.xyz"),
                               "product_source_xyz": rxyz, "product_to_reactant_map": {str(i):i for i in identity}},f)
                vib = Vibrations(ts,indices=free,name=os.path.join(run,"vib"))
                vib.run()
                vdata = vib.get_vibrations()
                with open(os.path.join(d,"vib.json_vib.json"),"w") as f:
                    json.dump({"hessian": vdata.get_hessian_2d().tolist(),"frequencies": [str(x) for x in vdata.get_frequencies()]},f)
                found_obj_dict = {"run_path": run, "vib_obj_dict": {"software": "EMT", "constraints": ["freeze fixed"]}}
                for attempt in range(2):
                    os.makedirs(os.path.join(run,"launch"+str(attempt)))
                    os.chdir(os.path.join(run,"launch"+str(attempt)))
                    task = atom_bond_irc_firework(os.path.join(d,"opt.xyz"),"EMT","irc",hessian_path=os.path.join(d,"vib.json_vib.json"),
                                                  found_reaction_obj_dict=found_obj_dict).tasks[0]
                    action = task.run_task({})
                    #adding fireworks makes FireWorks skip the firework's copy task, so the task copies its outputs itself
                    for name in ["irc_forward_end.xyz","irc_reverse_end.xyz","irc_validation.json"]:
                        self.assertTrue(os.path.exists(os.path.join(d,name)),name)
                    v = action.stored_data["validation"]
                    self.assertFalse(v["valid"])
                    found = v["found_reaction"]
                    self.assertTrue(found["found"])
                    self.assertGreater(found["barrier_forward"],0.0)
                    self.assertEqual(found["reaction"],"TS1")
                    self.assertEqual(found["guess"],attempt)
                    self.assertEqual(found["new_reaction"],attempt == 0)
                    self.assertEqual(found["new_configurations"],["config1"] if attempt == 0 else [])
                    #the hcp adatom's vibrations (the reactant is the existing fcc structure)
                    self.assertEqual(len(action.additions),1)
                    vibs.extend(action.additions)
                    with open(os.path.join(run,"reactions.json"),"r") as f:
                        found_rxn = json.load(f)[1]
                    self.assertEqual((found_rxn["reactant_configuration"],found_rxn["product_configuration"],found_rxn["found_from"]),
                                     ("config0","config1","TS0/0"))
                    g = os.path.join(run,"TS1",str(attempt))
                    for name in ["opt.xyz","vib.json_vib.json","irc_forward_end.xyz","irc_reverse_end.xyz","irc_validation.json"]:
                        self.assertTrue(os.path.exists(os.path.join(g,name)),name)
                    with open(os.path.join(g,"irc_validation.json"),"r") as f:
                        self.assertTrue(json.load(f)["exact"])
                    with open(os.path.join(run,"TS1","info.json"),"r") as f:
                        info = json.load(f)
                    self.assertEqual(info["guesses"][-1]["reactant_xyz"],rxyz)
                    #the hcp end is a structure of config1, in the transition state's atom order, with a found_from guess.json
                    hcp = info["guesses"][-1]["product_xyz"]
                    self.assertEqual(os.path.dirname(os.path.dirname(hcp)),os.path.join(run,"Configurations","config1"))
                    self.assertTrue(os.path.exists(os.path.join(os.path.dirname(hcp),"guess.json")))
                    self.assertTrue(atom_bond_mols_isomorphic(atoms_to_atom_bond_mol(read(hcp)),atoms_to_atom_bond_mol(self.P)))
                with open(os.path.join(run,"configurations.json"),"r") as f:
                    self.assertEqual([c["name"] for c in json.load(f)],["config0","config1"])
                #with the vibrations computed, the found reaction's kinetics are postprocessed from its first guess
                os.chdir(run)
                run_fireworks_in_process(vibs)
                kins = get_atom_bond_kinetics(run,"TS1")
                self.assertEqual(sorted(kins.keys()),["0","1"])
                for k,kin in kins.items():
                    self.assertTrue(kin.valid)
                    self.assertGreater(kin.barrier_f,0.0)
                #endpoints with the same bonding are not a reaction
                self.assertFalse(check_atom_bond_found_reaction(ts,R,R,["100j"])["found"])
            finally:
                os.chdir(cwd)

    def test_neb_fallback(self):
        #a "saddle point" that is the reactant minimum fails its IRC validation (both IRCs stay at the reactant), so the
        #IRC task detours to a nudged elastic band between the reactant and product, whose highest image becomes guess 1,
        #is optimized to the fcc -> hcp saddle point and validated by its IRCs, which do not start another band
        import ase.io
        from pynta.tasks import atom_bond_irc_firework, run_fireworks_in_process
        R = self.R.copy(); R.calc = EMT(); R.get_potential_energy()
        P = R.copy(); P.set_constraint(R.constraints)
        for p,r in self.map.items():
            P.positions[r] = self.P.positions[p]
        neb_obj_dict = {"software": "EMT", "neb_kwargs": {"nimages": 5},
                        "opt_obj_dict": {"software": "EMT", "sella": True, "order": 1, "run_kwargs": {"fmax": 0.02, "steps": 200},
                                         "constraints": ["freeze fixed"]},
                        "vib_obj_dict": {"software": "EMT", "constraints": ["freeze fixed"]},
                        "irc_obj_dict": {"software": "EMT"}}
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as run:
            try:
                ts_path = os.path.join(run,"TS0")
                d = os.path.join(ts_path,"0")
                os.makedirs(d)
                rxyz,pxyz = os.path.join(run,"R.xyz"),os.path.join(d,"product.xyz")
                ase.io.write(rxyz,R)
                ase.io.write(pxyz,P)
                ase.io.write(os.path.join(d,"opt.xyz"),R)
                guess = {"index": 0, "reactant_xyz": rxyz, "product_xyz": pxyz, "product_source_xyz": pxyz,
                         "product_to_reactant_map": {str(i): i for i in range(len(R))}}
                with open(os.path.join(d,"ts_guess.json"),"w") as f:
                    json.dump(guess,f)
                with open(os.path.join(ts_path,"info.json"),"w") as f:
                    json.dump({"name": "fcc_to_hcp", "index": 0, "guesses": [guess]},f)
                os.makedirs(os.path.join(run,"launch"))
                os.chdir(os.path.join(run,"launch"))
                action = atom_bond_irc_firework(os.path.join(d,"opt.xyz"),"EMT","irc",irc_kwargs={"steps": 20},
                                                neb_obj_dict=neb_obj_dict).tasks[0].run_task({})
                self.assertFalse(action.stored_data["valid"])
                self.assertTrue(action.stored_data["validation"]["neb_fallback"])
                self.assertEqual(len(action.detours),1)
                self.assertTrue(os.path.exists(os.path.join(d,"irc_validation.json"))) #copied though the copy task is skipped
                #the band, the new guess and its saddle point
                os.chdir(run)
                neb_action = run_fireworks_in_process(action.detours,workdir=os.path.join(run,"neb"))[0]
                g = os.path.join(ts_path,"1")
                with open(os.path.join(ts_path,"info.json"),"r") as f:
                    info = json.load(f)
                self.assertEqual([x["index"] for x in info["guesses"]],[0,1])
                new = info["guesses"][1]
                self.assertEqual((new["source"],new["neb_from"]),("neb",0))
                self.assertGreater(max(new["neb"]["energies"]),0.0)
                self.assertTrue(os.path.exists(os.path.join(g,"opt.xyz")))
                #its vibrations and then IRCs, which validate it
                fws = neb_action.detours[0].fws
                self.assertEqual([fw.name for fw in fws],["vib.jsonvib","irc_IRC"])
                actions = run_fireworks_in_process(fws,workdir=os.path.join(run,"vibirc"))
                with open(os.path.join(g,"irc_validation.json"),"r") as f:
                    v = json.load(f)
                self.assertTrue(v["valid"])
                self.assertTrue(v["vib_hessian"])
                self.assertFalse(actions[-1].detours)
            finally:
                os.chdir(cwd)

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
        data = get_atom_bond_stretch_data(self.R,self.P,ts,self.map,reaction="cu_hop")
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
            save_atom_bond_ts_reaction("cu_hop",self.R,self.P,ts,self.map,comment="EMT test",path=path,software=EMT(),level_of_theory="EMT")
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
            self.assertEqual(read_atom_bond_ts_reaction_map("cu_hop",path),self.map)
            #the map is the caller's, checked but never derived: one that is not a bijection, or a TS in another order, is refused
            bad = dict(self.map)
            bad[0] = bad[1]
            self.assertRaises(ValueError,save_atom_bond_ts_reaction,"bad",self.R,self.P,ts,bad,path=path)
            self.assertRaises(ValueError,save_atom_bond_ts_reaction,"bad",self.R,self.P,ts[:-1],self.map,path=path)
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
        forward,reverse,validation = run_and_validate_atom_bond_ts_ircs(ts,R,P,software=calc)
        return validation

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_adatom_hop_ts_mace(self):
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
