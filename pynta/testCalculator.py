import unittest
import os
from pynta.calculator import *
from ase.io import read

class UtilsTest(unittest.TestCase):

    def test_get_lattice_parameters(self):
        a = get_lattice_parameters('Cu','fcc111','EMT',dict())
        self.assertAlmostEqual(a,3.5898294220923366)

    def test_run_harmonically_forced(self):
        fpath = os.path.abspath(os.path.dirname(__file__))
        atoms = read(os.path.join(os.path.split(fpath)[0],"pynta/testing_data/CH2_Ru0001_dissoc_init.xyz"))
        harm_dict = {"harmonic energy": 0.003004935452450757, "harmonic force": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.03715139805848659, -0.5989027528842809, 0.7340574578789104], [0.0, 0.0, 0.0], [0.03579299529037104, 0.9053324017503849, -0.204660094328337]], "atom_bond_potentials": [{"ind1": 36, "ind2": 38, "k": 100.0, "deq": 1.5781941646206141}], "site_bond_potentials": [{"ind": 36, "site_pos": [6.82467097, 3.94022995, 15.819851064573047], "k": 100.0, "deq": 0.0}, {"ind": 38, "site_pos": [6.82448852, 5.51655804, 15.469391200279716], "k": 100.0, "deq": 0.17858443277482008}], "molecule_to_atom_maps": [{"0": 0, "1": 1, "2": 2}], "ase_to_mol_num": {"37": 0, "36": 0, "38": 0}}
        atomsout,Eharm,Fharm = run_harmonically_forced(atoms,harm_dict["atom_bond_potentials"],harm_dict["site_bond_potentials"],36,
        molecule_to_atom_maps=harm_dict["molecule_to_atom_maps"],ase_to_mol_num=harm_dict["ase_to_mol_num"],harm_f_software="TBLite",
                                harm_f_software_kwargs={"method": "GFN1-xTB","verbosity": 0},constraints=["freeze all Ru"])
        
        self.assertAlmostEqual(Eharm,0.003068380496279619)

    def test_spring_potentials(self):
        atoms = Atoms("OHCu",positions=[[0.0,0.0,0.0],[1.0,0.3,0.1],[2.1,-0.4,0.5]])
        abps = [{"ind1":0,"ind2":2,"k":10.0,"deq":1.9}]
        arps = [{"ind1":0,"ind2":1,"k":20.0,"dmin":1.67}]

        #repulsion only acts inside dmin
        E,F = get_energy_forces_atom_repulsion(atoms,0,2,20.0,1.67)
        self.assertEqual(E,0.0)
        self.assertTrue(np.all(F == 0.0))
        E,F = get_energy_forces_atom_repulsion(atoms,0,1,20.0,1.67)
        self.assertAlmostEqual(E,20.0*(atoms.get_distance(0,1)-1.67)**2)
        self.assertLess(F[0][0],0.0) #pushes O away from H
        self.assertTrue(np.allclose(F[0],-F[1]))

        #forces match finite differences of the energy
        E,F = get_energy_forces_springs(atoms,abps,arps)
        h = 1e-5
        for i in range(len(atoms)):
            for j in range(3):
                ap = atoms.copy()
                ap.positions[i,j] += h
                am = atoms.copy()
                am.positions[i,j] -= h
                fd = -(get_energy_forces_springs(ap,abps,arps)[0]-get_energy_forces_springs(am,abps,arps)[0])/(2*h)
                self.assertAlmostEqual(F[i,j],fd,places=5)

        atoms.calc = SpringCalculator(atom_bond_potentials=abps,atom_repulsion_potentials=arps)
        self.assertAlmostEqual(atoms.get_potential_energy(),E)
        self.assertTrue(np.allclose(atoms.get_forces(),F))

    def test_atom_retention(self):
        atoms = Atoms("OHCu",positions=[[0.0,0.0,0.0],[1.0,0.3,0.1],[2.6,-0.4,0.5]],cell=[10.0,10.0,10.0],pbc=True)
        pots = [{"ind1":0,"ind2":1,"k":10.0,"dmax":1.37},{"ind1":0,"ind2":2,"k":5.0,"dmax":2.38}]
        E,F = get_energy_forces_atom_retention(atoms,pots)
        #only the stretched O-Cu bond is active
        dOCu = atoms.get_distance(0,2)
        self.assertAlmostEqual(E,5.0*(dOCu-2.38)**2)
        self.assertEqual(F[1].tolist(),[0.0,0.0,0.0])
        self.assertGreater(F[0][0],0.0) #O pulled toward Cu
        self.assertTrue(np.allclose(F[0],-F[2]))
        #acts across periodic boundaries
        atoms.positions[2] = [7.0,0.0,0.0] #3.0 from O through the boundary
        E,F = get_energy_forces_atom_retention(atoms,pots)
        self.assertAlmostEqual(E,5.0*(3.0-2.38)**2)
        self.assertLess(F[0][0],0.0) #O pulled toward the image of Cu at x=-3
        #forces match finite differences
        h = 1e-5
        E,F = get_energy_forces_springs(atoms,atom_retention_potentials=pots)
        for i in range(len(atoms)):
            for j in range(3):
                ap = atoms.copy()
                ap.positions[i,j] += h
                am = atoms.copy()
                am.positions[i,j] -= h
                fd = -(get_energy_forces_springs(ap,atom_retention_potentials=pots)[0]-get_energy_forces_springs(am,atom_retention_potentials=pots)[0])/(2*h)
                self.assertAlmostEqual(F[i,j],fd,places=5)

    def test_nonbonded_repulsion(self):
        #O-H 1.0 apart (dmin 1.67), O-Cu 2.3 apart (dmin 2.68), H-Cu 3.3 apart (dmin 2.33)
        atoms = Atoms("OHCu",positions=[[0.0,0.0,0.0],[1.0,0.0,0.0],[-2.3,0.0,0.0]],cell=[10.0,10.0,10.0],pbc=True)
        nbr = {"k":1.0,"bonded_pairs":[],"repulsion_factor":1.0,"repulsion_skin":0.7}
        E,F = get_energy_forces_nonbonded_repulsion(atoms,**nbr)
        dOH = covalent_radii[8]+covalent_radii[1]+0.7
        dOCu = covalent_radii[8]+covalent_radii[29]+0.7
        self.assertAlmostEqual(E,(1.0-dOH)**2+(2.3-dOCu)**2)
        self.assertAlmostEqual(np.sum(F),0.0)
        self.assertGreater(F[1][0],0.0) #H pushed away from O
        self.assertLess(F[2][0],0.0) #Cu pushed away from O

        #bonded pairs are excluded
        E,F = get_energy_forces_nonbonded_repulsion(atoms,1.0,bonded_pairs=[[1,0]])
        self.assertAlmostEqual(E,(2.3-dOCu)**2)
        self.assertEqual(F[1][0],0.0)

        #does not apply beyond dmin, including across periodic boundaries
        atoms.positions[2] = [7.0,0.0,0.0] #3.0 from O through the boundary
        E,F = get_energy_forces_nonbonded_repulsion(atoms,1.0,bonded_pairs=[[0,1]])
        self.assertEqual(E,0.0)
        self.assertTrue(np.all(F == 0.0))
        atoms.positions[2] = [7.9,0.0,0.0] #2.1 from O through the boundary
        E,F = get_energy_forces_nonbonded_repulsion(atoms,1.0,bonded_pairs=[[0,1]])
        self.assertAlmostEqual(E,(2.1-dOCu)**2)
        self.assertLess(F[2][0],0.0) #pushed away from the periodic image of O at x=10

        #forces match finite differences
        nbr = {"k":1.0,"bonded_pairs":[[0,1]]}
        h = 1e-5
        E,F = get_energy_forces_springs(atoms,nonbonded_repulsion=nbr)
        for i in range(len(atoms)):
            for j in range(3):
                ap = atoms.copy()
                ap.positions[i,j] += h
                am = atoms.copy()
                am.positions[i,j] -= h
                fd = -(get_energy_forces_springs(ap,nonbonded_repulsion=nbr)[0]-get_energy_forces_springs(am,nonbonded_repulsion=nbr)[0])/(2*h)
                self.assertAlmostEqual(F[i,j],fd,places=5)
        
if __name__ == '__main__':
    unittest.main()
