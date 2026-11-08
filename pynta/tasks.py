from ase import Atoms
from ase.optimize import *
from ase.constraints import *
from ase.io import write, read
from ase.io.trajectory import Trajectory
from ase.calculators.socketio import SocketIOCalculator
from ase.vibrations import Vibrations
from ase.calculators.mixing import SumCalculator
from molecule.molecule import Molecule, Group, ATOMTYPES
from sella import Sella, Constraints, IRC
from fireworks import *
from fireworks.core.rocket_launcher import rapidfire
from fireworks.utilities.fw_utilities import explicit_serialize
from fireworks.queue.queue_launcher import rapidfire as rapidfirequeue
from fireworks.utilities.fw_serializers import load_object_from_file
from fireworks.core.fworker import FWorker
import fireworks.fw_config
from pysidt.sidt import *
import pynta.models
from pynta.transitionstate import get_unique_optimized_adsorbates,determine_TS_construction,get_unique_TS_structs,generate_constraints_harmonic_parameters,get_unique_TS_templates_site_pairings
from pynta.transitionstate import (atom_bond_mol_from_adjacency_list,
    get_atom_bond_ts_guess,run_and_validate_atom_bond_ts_ircs,get_atom_bond_vib_hessian,HeuristicBondStretch,SIDTBondStretch,load_atom_bond_stretch_sidt,
    get_atom_bond_aligned_product,get_atom_bond_tracked_aligned_product,get_atom_bond_mol_map,get_atom_bond_configurations,get_atom_bond_reaction_configuration_structures,get_atom_bond_starting_points,iter_referenceable_atom_bond_guesses,
    find_atom_bond_configuration_guesses,check_atom_bond_found_reaction,label_atom_bond_reaction,get_atom_bond_ts_mol,get_atom_bond_label_maps,
    validate_atom_bond_ts,atom_bond_reactions_equivalent,get_atom_bond_neb_ts_guess)
from pynta.utils import *
from pynta.calculator import run_harmonically_forced, map_harmonically_forced, add_sella_constraint
from pynta.mol import *
from pynta.coveragedependence import get_unstable_pairs, mol_to_atoms, get_configs_for_calculation, get_cov_energies_configs_concern_tree, get_configurations, train_sidt_cov_dep_regressor, process_calculation
from pynta.geometricanalysis import *
from pynta.adsorbate import construct_initial_guess_files
from pynta.postprocessing import (postprocess, write_rmg_libraries, postprocess_configurations, write_atom_bond_postprocessing,
    atom_bond_gas_reference_names, atom_bond_gas_reference_molecules, read_atom_bond_reference_slab)
import ase.build
import numpy as np
import json
import copy
from copy import deepcopy
import sys
import shutil
import time
import logging
import signal
from contextlib import contextmanager
from copy import deepcopy
from joblib import Parallel, delayed
import os 

class OptimizationTask(FiretaskBase):
    def run_task(self, fw_spec):
        raise NotImplementedError

class EnergyTask(FiretaskBase):
    def run_task(self, fw_spec):
        raise NotImplementedError

class VibrationTask(FiretaskBase):
    def run_task(self, fw_spec):
        raise NotImplementedError

class CollectTask(FiretaskBase):
    def run_task(self, fw_spec):
        raise NotImplementedError

@explicit_serialize
class DoNothingTask(FiretaskBase):
    def run_task(self, fw_spec):
        return FWAction()

def get_constraints(sp,constraints,strict=False):
    """
    ase constraints for the structure sp from Pynta's constraint specifications: dictionaries for construct_constraint,
    "freeze half slab", "freeze fixed" (keep the FixAtoms constraints sp was read with), "freeze all <element>" and
    "freeze up to <n>"
    returns the constraints and the indices of the atoms the last specification that determines them leaves free (None
    if none does, dictionaries do not), which are the atoms the vibrations are computed for
    unrecognized specifications raise a ValueError if strict, otherwise they are ignored
    """
    out_constraints = []
    indices = None
    for c in constraints:
        if isinstance(c,dict):
            out_constraints.append(construct_constraint(c))
        elif c == "freeze half slab":
            out_constraints.append(FixAtoms([atom.index for atom in sp if atom.position[2] < sp.cell[2, 2] / 2.]))
            indices = [atom.index for atom in sp if atom.position[2] > sp.cell[2, 2] / 2.]
        elif c == "freeze fixed":
            out_constraints.extend([x for x in sp.constraints if isinstance(x,FixAtoms)])
            fixed = get_fixed_atom_indices(sp)
            indices = [i for i in range(len(sp)) if i not in fixed]
        elif c.split()[0] == "freeze" and c.split()[1] == "all": #ex: "freeze all Cu"
            sym = c.split()[2]
            out_constraints.append(FixAtoms(indices=[atom.index for atom in sp if atom.symbol == sym]))
            indices = [atom.index for atom in sp if atom.symbol != sym]
        elif c.split()[0] == "freeze" and c.split()[1] == "up" and c.split()[2] == "to":
            n = int(c.split()[3])
            out_constraints.append(FixAtoms(indices=list(range(n))))
            indices = [i for i in range(len(sp)) if i >= n]
        elif strict:
            raise ValueError
    return out_constraints,indices

def optimize_firework(xyz,software,label,opt_method=None,sella=None,socket=False,order=0,software_kwargs={},opt_kwargs={},
                      run_kwargs={},constraints=[],parents=[],out_path=None,time_limit_hrs=np.inf,fmaxhard=0.0,ignore_errors=False,
                      target_site_num=None,metal=None,facet=None,priority=1,allow_fizzled_parents=False):
    d = {"xyz" : xyz, "software" : software,"label" : label}
    if opt_method: d["opt_method"] = opt_method
    if software_kwargs: d["software_kwargs"] = software_kwargs
    if opt_kwargs: d["opt_kwargs"] = opt_kwargs
    if run_kwargs: d["run_kwargs"] = run_kwargs
    if constraints: d["constraints"] = constraints
    sella = True if sella or (sella is None and order != 0) else False
    if not sella: assert order == 0 #without Sella only minization is possible
    d["order"] = order
    d["sella"] = sella
    d["socket"] = socket
    d["time_limit_hrs"] = time_limit_hrs
    d["fmaxhard"] = fmaxhard
    d["ignore_errors"] = ignore_errors
    d["target_site_num"] = target_site_num
    d["metal"] = metal
    d["facet"] = facet
    t1 = MolecularOptimizationTask(d)
    directory = os.path.dirname(xyz)
    if out_path is None: out_path = os.path.join(directory,label+".xyz")
    t2 = FileTransferTask({'files': [{'src': label+'.xyz', 'dest': out_path}, {'src': label+'.traj', 'dest': os.path.join(directory,label+".traj")}],
            'mode': 'copy', 'ignore_errors' : ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"opt",spec={"_allow_fizzled_parents": allow_fizzled_parents,"_priority": priority})

@explicit_serialize
class MolecularOptimizationTask(OptimizationTask):
    required_params = ["software","label"]
    optional_params = ["software_kwargs","opt_method",
        "opt_kwargs","run_kwargs", "constraints","sella","order","socket","time_limit_hrs","fmaxhard","ignore_errors","target_site_num","metal","facet"]
    def run_task(self, fw_spec):
        errors = []
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        socket = self["socket"] if "socket" in self.keys() else False
        if socket:
            unixsocket = "ase_"+self["software"].lower()+"_"+self["label"]+"_"+self["xyz"].replace("/","_").replace(".","_")
            socket_address = os.path.join("/tmp","ipi_"+unixsocket)
            if "command" in software_kwargs.keys() and "{unixsocket}" in software_kwargs["command"]:
                software_kwargs["command"] = software_kwargs["command"].format(unixsocket=unixsocket)

        software = to_ase_software(self["software"],software_kwargs)
       
        opt_kwargs = deepcopy(self["opt_kwargs"]) if "opt_kwargs" in self.keys() else dict()
        opt_method = name_to_ase_opt(self["opt_method"]) if "opt_method" in self.keys() else BFGS
        run_kwargs = deepcopy(self["run_kwargs"]) if "run_kwargs" in self.keys() else dict()
        sella = self["sella"] if "sella" in self.keys() else False
        order = self["order"] if "order" in self.keys() else 0
        time_limit_hrs = self["time_limit_hrs"] if "time_limit_hrs" in self.keys() else np.inf
        fmaxhard = self["fmaxhard"] if "fmaxhard" in self.keys() else 0.0
        target_site_num = self["target_site_num"] if "target_site_num" in self.keys() else None
        metal = self["metal"] if "metal" in self.keys() else None
        facet = self["facet"] if "facet" in self.keys() else None
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False

        label = self["label"]
        xyz = self['xyz']
        suffix = os.path.split(xyz)[-1].split(".")[-1]

        try:
            if suffix == "xyz":
                sp = read(xyz)
            elif suffix == "traj": #take last point on trajectory
                sp = Trajectory(xyz)[-1]
            else: #assume xyz
                sp = read(xyz)
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                errors.append(e)
                return FWAction(stored_data={"error": errors,"converged": False})

        if socket and os.path.exists(socket_address):
            os.unlink(socket_address)

        sp.calc = SocketIOCalculator(software,log=sys.stdout,unixsocket=unixsocket) if socket else software

        constraints = deepcopy(self["constraints"]) if "constraints" in self.keys() else []

        if not sella:
            assert order == 0
            out_constraints,_ = get_constraints(sp,constraints)
                
            sp.set_constraint(out_constraints)
            opt_kwargs["trajectory"] = label+".traj"

            opt = opt_method(sp,**opt_kwargs)

            try:
                if np.isinf(time_limit_hrs):
                    opt.run(**run_kwargs)
                else:
                    with limit_time(time_limit_hrs*60.0*60.0):
                        opt.run(**run_kwargs)
            except Exception as e:
                if not ignore_errors:
                    raise e
                else:
                    errors.append(e)
                # if socket: #auto debugging example
                #     import logging
                #     logging.error(e)
                #     errors.append(e)
                #     sp.calc.close()
                #     fw = restart_opt_firework(self,fw_spec["_tasks"])
                #     return FWAction(stored_data={"debugged_error": errors},detours=[fw])
                # else:
                #     if not ignore_errors:
                #         raise e
                #     else:
                #         errors.append(e)

        else:
            out_constraints,_ = get_constraints(sp,constraints)

            sp.set_constraint(out_constraints)
            
            opt = Sella(sp,trajectory=label+".traj",order=order)
            try:
                if np.isinf(time_limit_hrs):
                    opt.run(**run_kwargs)
                else:
                    with limit_time(time_limit_hrs*60.0*60.0):
                        opt.run(**run_kwargs)
            except Exception as e:
                if not ignore_errors:
                    raise e
                else:
                    errors.append(e)

        if socket:
            try:
                sp.calc.close()
            except Exception as e:
                if self["software"] == "Espresso":
                    pass #Espresso tends to error even after socket calculations finish correctly
                else:
                    if not ignore_errors:
                        raise e
                    else:
                        errors.append(e)

        try:
            converged = opt.converged()
        except TypeError:
            converged = opt.converged(opt.atoms.get_forces().ravel())

        if not converged: #optimization has converged
            fmax = np.inf
            try:
                fmax = get_fmax(sp)
            except:
                pass
            try:
                tr = Trajectory(label+".traj")
                fmaxmin = np.inf
                minind = len(tr)
                for i,spt in enumerate(tr):
                    if "freeze half slab" in constraints:
                        spt.set_constraint(FixAtoms([
                                        atom.index for atom in spt if atom.position[2] < spt.cell[2, 2] / 2.
                                    ]))
                    fmaxt = get_fmax(spt)
                    if fmaxt < fmaxmin:
                        minind = i
                        fmaxmin = fmaxt

                if fmaxmin < fmax:
                    fmax = fmaxmin
                    sp = tr[minind]
            except:
                pass
            if fmax < fmaxhard:
                converged = True
            else:
                e = ValueError("Did not converge fmax below fmaxhard: {0} > {1}".format(fmax,fmaxhard))
                if not ignore_errors:
                    raise e
                else:
                    errors.append(e)

        #In principle this was a good idea, but occupied site detection at defaults fails more often than the problem this solves occurs
        # if converged and target_site_num: #optimization converged to correct structure, for now just check has correct number of occupied sites
        #     cas = SlabAdsorptionSites(sp,facet,allow_6fold=False,composition_effect=False,
        #                     label_sites=True,
        #                     surrogate_metal=metal)
        #     adcov = SlabAdsorbateCoverage(sp,adsorption_sites=cas)
        #     sites = adcov.get_sites()
        #     occ = [site for site in sites if site["occupied"]]
        #     if target_site_num != len(occ):
        #         converged = False
        #         e = StructureError
        #         if not ignore_errors:
        #             raise e
        #         else:
        #             errors.append(e)

        if converged:
            if self["software"] == "XTB" and "initial_charges" in sp.arrays.keys():
                del sp.arrays["initial_charges"]
            write(label+".xyz", sp)
        else:
            return FWAction(stored_data={"error": errors,"converged": converged})

        return FWAction(stored_data={"error": errors,"converged": converged})

@explicit_serialize
class MolecularOptimizationFailTask(OptimizationTask):
    required_params = ["software","label"]
    optional_params = ["software_kwargs","opt_method",
        "opt_kwargs","run_kwargs"]
    def run_task(self, fw_spec):
        print(fw_spec)
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        
        software = to_ase_software(self["software"],software_kwargs)

        opt_kwargs = deepcopy(self["opt_kwargs"]) if "opt_kwargs" in self.keys() else dict()
        opt_method = name_to_ase_opt(self["opt_method"]) if "opt_method" in self.keys() else BFGS
        run_kwargs = deepcopy(self["run_kwargs"]) if "run_kwargs" in self.keys() else dict()

        label = self["label"]
        xyz = self['xyz']
        sp = read(xyz)

        sp.calc = software
        opt = opt_method(sp,trajectory=label+".traj")
        opt.run(fmax=0.02,steps=2)

        if not opt.converged():
            fw = restart_opt_firework(self,fw_spec["_tasks"])
            return FWAction(detours=[fw])

        write(label+".xyz", sp)

        return FWAction()

def energy_firework(xyz,software,label,software_kwargs={},parents=[],out_path=None,ignore_errors=False):
    d = {"xyz" : xyz, "software" : software, "label" : label}
    if software_kwargs: d["software_kwargs"] = software_kwargs
    d["ignore_errors"] = ignore_errors
    t1 = MolecularEnergyTask(d)
    directory = os.path.dirname(xyz)
    if out_path is None: out_path = os.path.join(directory,label+"_energy.json")
    t2 = FileTransferTask({'files': [{'src': label+'_energy.json', 'dest': out_path}], 'mode': 'copy', 'ignore_errors': ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"energy")

@explicit_serialize
class MolecularEnergyTask(EnergyTask):
    required_params = ["software","label"]
    optional_params = ["software_kwargs","energy_kwargs","ignore_errors"]
    def run_task(self, fw_spec):
        xyz = self['xyz']
        software = to_ase_software(self["software"],software_kwargs)
        label = self["label"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        energy_kwargs = deepcopy(self["energy_kwargs"]) if "energy_kwargs" in self.keys() else dict()
        ignore_errors = deepcopy(self["ignore_errors"]) if "ignore_errors" in self.keys() else False

        try:
            sp = read(xyz)
            sp.calc = software(**software_kwargs)
            en = sp.get_potential_energy(**energy_kwargs)
            with open(label+'_energy.json', 'a') as file:
                wr = json.dump(en,file)
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                return FWAction(stored_data={"error": e}, exit=True)

        return FWAction()

def vibrations_firework(xyz,software,label,software_kwargs={},parents=[],out_path=None,constraints=[],socket=False,ignore_errors=False):
    d = {"xyz" : xyz, "software" : software, "label" : label, "socket": socket}
    if software_kwargs: d["software_kwargs"] = software_kwargs
    if constraints: d["constraints"] = constraints
    d["ignore_errors"] = ignore_errors
    t1 = MolecularVibrationsTask(d)
    directory = os.path.dirname(xyz)
    if out_path is None:
        out_path = directory
    elif "." in os.path.split(out_path)[1]:
        out_path = os.path.split(out_path)[0]
    t2 = FileTransferTask({'files': [{'src': label+'_vib.json', 'dest': os.path.join(out_path,label+'_vib.json')},
        {'src':'vib.0.traj','dest': os.path.join(out_path,"vib.0.traj")},],
        'mode': 'copy', 'ignore_errors': ignore_errors})
    t3 = FileTransferTask({'files': [{'src':'vib','dest':os.path.join(out_path,"vib")}],
        'mode': 'copytree', 'ignore_errors': ignore_errors})
    return Firework([t1,t2,t3],parents=parents,name=label+"vib")

@explicit_serialize
class MolecularVibrationsTask(VibrationTask):
    required_params = ["software","label"]
    optional_params = ["software_kwargs","constraints","ignore_errors","socket"]
    def run_task(self, fw_spec):
        indices = None
        xyz = self['xyz']
        label = self["label"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        software = to_ase_software(self["software"],software_kwargs)
        ignore_errors = deepcopy(self["ignore_errors"]) if "ignore_errors" in self.keys() else False
        socket = self["socket"] if "socket" in self.keys() else False
        if socket:
            unixsocket = "ase_"+self["software"].lower()+"_"+self["label"]+"_"+self["xyz"].replace("/","_").replace(".","_")
            socket_address = os.path.join("/tmp","ipi_"+unixsocket)
            if "command" in software_kwargs.keys() and "{unixsocket}" in software_kwargs["command"]:
                software_kwargs["command"] = software_kwargs["command"].format(unixsocket=unixsocket)

        if socket and os.path.exists(socket_address):
            os.unlink(socket_address)

        try:
            sp = read(xyz)
            sp.calc = SocketIOCalculator(software,log=sys.stdout,unixsocket=unixsocket) if socket else software

            constraints = deepcopy(self["constraints"]) if "constraints" in self.keys() else []
            out_constraints,free_indices = get_constraints(sp,constraints,strict=True)
            if free_indices is not None:
                indices = free_indices
            sp.set_constraint(out_constraints)
            
            vib = Vibrations(sp,indices=indices)
            vib.run()

            if socket:
                try:
                    sp.calc.close()
                except Exception as e:
                    if self["software"] == "Espresso":
                        pass #Espresso tends to error even after socket calculations finish correctly
                    else:
                        if not ignore_errors:
                            raise e
                        else:
                            errors.append(e)

            vib.write_mode(n=0)

            vibdata = vib.get_vibrations()
            vibdict = {"hessian": vibdata.get_hessian_2d().tolist(),
                    "frequencies": [str(x) for x in vibdata.get_frequencies().tolist()]}
            with open(label+"_vib.json","w") as fout:
                json.dump(vibdict,fout)

        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                return FWAction(stored_data={"error": e}, exit=True)

        return FWAction()

def get_task_calculator(software,software_kwargs,socket=False,label="",xyz=""):
    """
    the ASE calculator for a task, as the optimization and vibration tasks set it up: if socket an i-PI
    SocketIOCalculator wrapping the calculator (with a unix socket named from the software, label and xyz, filled into a
    "{unixsocket}" in software_kwargs["command"])
    returns the calculator and a function closing it (which ignores the errors Espresso raises after socket runs
    finish correctly)
    """
    software_kwargs = deepcopy(software_kwargs) if software_kwargs else dict()
    if not socket:
        return to_ase_software(software,software_kwargs),lambda: None
    unixsocket = "ase_"+software.lower()+"_"+label+"_"+xyz.replace("/","_").replace(".","_")
    if "command" in software_kwargs.keys() and "{unixsocket}" in software_kwargs["command"]:
        software_kwargs["command"] = software_kwargs["command"].format(unixsocket=unixsocket)
    socket_address = os.path.join("/tmp","ipi_"+unixsocket)
    if os.path.exists(socket_address):
        os.unlink(socket_address)
    calc = SocketIOCalculator(to_ase_software(software,software_kwargs),log=sys.stdout,unixsocket=unixsocket)
    def close():
        try:
            calc.close()
        except Exception as e:
            if software != "Espresso": #Espresso tends to error even after socket calculations finish correctly
                raise e
    return calc,close

def write_vibrations(atoms,indices,H,out_dir,label,info=None):
    """
    writes vibrations in the files vibrations_firework produces: out_dir/<label>_vib.json (the Hessian of the
    vibrating atoms (3n x 3n, eV/A^2) and the frequencies, plus info) and out_dir/vib.0.traj (the first mode animated)
    """
    vibdata = VibrationsData(atoms,np.asarray(H).reshape(len(indices),3,len(indices),3),indices)
    out = {"hessian": np.asarray(H).tolist(), "frequencies": [str(x) for x in vibdata.get_frequencies().tolist()]}
    out.update(info if info else dict())
    with open(os.path.join(out_dir,label+"_vib.json"),"w") as f:
        json.dump(out,f)
    traj = Trajectory(os.path.join(out_dir,"vib.0.traj"),"w")
    for a in vibdata.iter_animated_mode(0):
        traj.write(a)
    traj.close()

def colored_vibrations_firework(xyz,software,label,software_kwargs={},parents=[],out_path=None,constraints=[],socket=False,
                                ignore_errors=False,cutoff=None,delta=0.01,parallel=False,priority=1):
    """
    firework computing vibrations by colored finite differences, a drop in replacement for vibrations_firework (same
    arguments and the same output files, <label>_vib.json and vib.0.traj in the directory of out_path, default the
    directory of xyz): the vibrating atoms (those left free by constraints, see get_constraints) are grouped so atoms
    whose neighborhoods (within cutoff, Angstrom) do not overlap are displaced together (get_colored_vibration_groups),
    which needs 6 force calculations per group instead of 6 per atom, couplings beyond cutoff are neglected; this saves
    the most when the cell is much larger than cutoff
    cutoff defaults to get_colored_vibration_cutoff of the structure (the middle of the largest gap between its metal
    neighbor shells: the first shell of fcc and hcp metals, the first two of bcc metals)
    if parallel each displaced structure is its own firework (forces_firework) followed by a firework assembling the
    Hessian, children of this firework wait for the assembly, otherwise every force is computed in this firework
    """
    directory = os.path.dirname(xyz)
    if out_path is None:
        out_path = directory
    elif "." in os.path.split(out_path)[1]:
        out_path = os.path.split(out_path)[0]
    t = ColoredVibrationsTask({"xyz": xyz, "software": software, "label": label, "software_kwargs": software_kwargs,
                               "constraints": constraints, "socket": socket, "ignore_errors": ignore_errors, "out_dir": out_path,
                               "cutoff": cutoff, "delta": delta, "parallel": parallel})
    return Firework([t],parents=parents,name=label+"coloredvib",spec={"_priority": priority})

@explicit_serialize
class ColoredVibrationsTask(VibrationTask):
    required_params = ["xyz","software","label","out_dir"]
    optional_params = ["software_kwargs","constraints","socket","ignore_errors","cutoff","delta","parallel"]
    def run_task(self, fw_spec):
        xyz = self["xyz"]
        label = self["label"]
        out_dir = self["out_dir"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        constraints = deepcopy(self["constraints"]) if "constraints" in self.keys() else []
        socket = self["socket"] if "socket" in self.keys() else False
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        cutoff = self["cutoff"] if "cutoff" in self.keys() else None
        delta = self["delta"] if "delta" in self.keys() else 0.01
        parallel = self["parallel"] if "parallel" in self.keys() else False
        try:
            sp = read(xyz)
            out_constraints,indices = get_constraints(sp,constraints,strict=True)
            sp.set_constraint(out_constraints)
            if indices is None:
                indices = list(range(len(sp)))
            if cutoff is None:
                cutoff = get_colored_vibration_cutoff(sp)
            groups,neighbors = get_colored_vibration_groups(sp,indices,cutoff)
            displacements = get_colored_displacements(sp,indices,groups,delta=delta)
            plan = {"xyz": xyz, "indices": [int(i) for i in indices], "groups": groups, "neighbors": neighbors.tolist(), "cutoff": cutoff,
                    "delta": delta, "label": label}
            if parallel:
                work = os.path.join(out_dir,label+"_colored")
                os.makedirs(work,exist_ok=True)
                fws = []
                plan["displacements"] = []
                for (g,d,sign),a in displacements:
                    name = "{}_{}_{}".format(g,"xyz"[d],"p" if sign > 0 else "m")
                    a.set_constraint(out_constraints)
                    write(os.path.join(work,name+".xyz"),a)
                    plan["displacements"].append([g,d,sign,os.path.join(work,name+"_forces.json")])
                    fws.append(forces_firework(os.path.join(work,name+".xyz"),self["software"],name,software_kwargs=software_kwargs,
                                               out_path=os.path.join(work,name+"_forces.json"),socket=socket,ignore_errors=ignore_errors))
                with open(os.path.join(work,"plan.json"),"w") as f:
                    json.dump(plan,f)
                assemble = Firework([ColoredVibrationsAssembleTask({"plan": os.path.join(work,"plan.json"),"out_dir": out_dir,
                                     "ignore_errors": ignore_errors})],parents=fws,name=label+"coloredvib_assemble",
                                     spec={"_allow_fizzled_parents": ignore_errors})
                return FWAction(detours=Workflow(fws+[assemble],name=label+"_coloredvib")) #children wait for the assembly
            calc,close = get_task_calculator(self["software"],software_kwargs,socket=socket,label=label,xyz=xyz)
            forces = dict()
            for key,a in displacements:
                a.set_constraint(out_constraints)
                a.calc = calc
                forces[key] = a.get_forces(apply_constraint=False)
            close()
            H = assemble_colored_hessian(forces,indices,groups,neighbors,delta=delta)
            write_vibrations(sp,indices,H,out_dir,label,info={"method": "colored finite differences", "cutoff": cutoff, "delta": delta,
                             "groups": len(groups), "force_calls": len(displacements)})
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)}, exit=True)
        return FWAction(stored_data={"groups": len(groups), "force_calls": len(displacements), "vibrating_atoms": len(indices)})

@explicit_serialize
class ColoredVibrationsAssembleTask(VibrationTask):
    """assembles the Hessian of a parallel ColoredVibrationsTask from the forces of its displaced structures"""
    required_params = ["plan","out_dir"]
    optional_params = ["ignore_errors"]
    def run_task(self, fw_spec):
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        try:
            with open(self["plan"],"r") as f:
                plan = json.load(f)
            forces = dict()
            for g,d,sign,path in plan["displacements"]:
                with open(path,"r") as f:
                    forces[(g,d,sign)] = np.array(json.load(f)["forces"])
            sp = read(plan["xyz"])
            H = assemble_colored_hessian(forces,plan["indices"],plan["groups"],np.array(plan["neighbors"]),delta=plan["delta"])
            write_vibrations(sp,plan["indices"],H,self["out_dir"],plan["label"],info={"method": "colored finite differences",
                             "cutoff": plan["cutoff"], "delta": plan["delta"], "groups": len(plan["groups"]), "force_calls": len(plan["displacements"])})
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)}, exit=True)
        return FWAction()

def forces_firework(xyz,software,label,software_kwargs={},out_path=None,socket=False,ignore_errors=False,parents=[],priority=1):
    """
    firework computing the energy and the forces on every atom (without constraints applied) of the structure in xyz,
    written as JSON to out_path (default label_forces.json next to xyz)
    """
    if out_path is None: out_path = os.path.join(os.path.dirname(xyz),label+"_forces.json")
    t1 = MolecularForcesTask({"xyz": xyz, "software": software, "label": label, "software_kwargs": software_kwargs, "socket": socket,
                              "ignore_errors": ignore_errors})
    t2 = FileTransferTask({'files': [{'src': label+'_forces.json', 'dest': out_path}], 'mode': 'copy', 'ignore_errors': ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"forces",spec={"_priority": priority})

@explicit_serialize
class MolecularForcesTask(FiretaskBase):
    required_params = ["xyz","software","label"]
    optional_params = ["software_kwargs","socket","ignore_errors"]
    def run_task(self, fw_spec):
        label = self["label"]
        socket = self["socket"] if "socket" in self.keys() else False
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        try:
            sp = read(self["xyz"])
            calc,close = get_task_calculator(self["software"],self["software_kwargs"] if "software_kwargs" in self.keys() else dict(),
                                             socket=socket,label=label,xyz=self["xyz"])
            sp.calc = calc
            out = {"energy": float(sp.get_potential_energy()), "forces": sp.get_forces(apply_constraint=False).tolist()}
            close()
            with open(label+"_forces.json","w") as f:
                json.dump(out,f)
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)}, exit=True)
        return FWAction()

@explicit_serialize
class MolecularAdsorbateEstimate(FiretaskBase):
    required_params = ["mol","mol_name","slab_path","path","metal","facet","sites","site_adjacency","repeats",
                        "single_site_bond_params_lists", "single_sites_lists",
                        "double_site_bond_params_lists","double_sites_lists",
                        "vib_obj_dict","nslab","Eharmtol","Eharmfiltertol","Nharmmin","pbc",
                        "harm_f_software", "harm_f_software_kwargs","opt_software","opt_software_kwargs","opt_constraints","vib_constraints",
                        "fmaxopt","socket"]
    optional_params = ["out_path","spawn_jobs","nprocs","postprocess"]
    def run_task(self, fw_spec):
        spawn_jobs = self["spawn_jobs"] if "spawn_jobs" in self.keys() else False
        nprocs = self["nprocs"] if "nprocs" in self.keys() else 1
        path = self["path"]
        repeats = self["repeats"]
        
        mol = Molecule().from_adjacency_list(self["mol"])
        mol_name = self["mol_name"]
        
        opt_software = self["opt_software"]
        opt_software_kwargs = self["opt_software_kwargs"]
        opt_constraints = self["opt_constraints"]
        vib_constraints = self["vib_constraints"]
        
        single_site_bond_params_lists = self["single_site_bond_params_lists"]
        single_sites_lists = self["single_sites_lists"]
        for q in single_sites_lists:
            for s in q:
                s["position"] = np.array(s["position"])
                s["normal"] = np.array(s["normal"])
        double_site_bond_params_lists = self["double_site_bond_params_lists"]
        double_sites_lists = self["double_sites_lists"]
        for q in double_sites_lists:
            for s in q:
                s["position"] = np.array(s["position"])
                s["normal"] = np.array(s["normal"])
            
        metal = self["metal"]
        facet = self["facet"]
        nslab = self["nslab"]
        pbc = self["pbc"]
        sites = self["sites"]
        for s in sites:
            s["position"] = np.array(s["position"])
            s["normal"] = np.array(s["normal"])
        
        site_adjacency = {int(k):[int(x) for x in v] for k,v in self["site_adjacency"].items()}
        Nharmmin = self["Nharmmin"]
        Eharmtol = self["Eharmtol"]
        Eharmfiltertol = self["Eharmfiltertol"]
        slab_path = self["slab_path"]
        slab = read(slab_path)
        harm_f_software = self["harm_f_software"]
        harm_f_software_kwargs = self["harm_f_software_kwargs"]
        fmaxopt = self["fmaxopt"]
        socket = self["socket"]
        postprocess = self["postprocess"] if "postprocess" in self.keys() else False
        
        xyzs = construct_initial_guess_files(mol,mol_name,path,slab,metal,
                               single_site_bond_params_lists,single_sites_lists,double_site_bond_params_lists,double_sites_lists,
                               Eharmtol,Eharmfiltertol,Nharmmin,sites,site_adjacency,pbc,nslab,harm_f_software,harm_f_software_kwargs,nprocs)
        
        if spawn_jobs:
            optfws = []
            optfws2 = []
            previbxyzs = []
            for xyz in xyzs:
                prefix = os.path.split(os.path.split(xyz)[0])[1]
                previbxyz = os.path.join(os.path.split(xyz)[0],prefix+".xyz")
                previbxyzs.append(previbxyz)
                fwopt = optimize_firework(os.path.join(path,"Adsorbates",mol_name,prefix,prefix+"_init.xyz"),
                    opt_software,"weakopt_"+prefix,socket=socket,
                    opt_method="MDMin",opt_kwargs={'dt': 0.05},software_kwargs=opt_software_kwargs,
                    run_kwargs={"fmax" : 0.5, "steps" : 70},parents=[],constraints=opt_constraints,
                    ignore_errors=True, metal=metal, facet=facet, priority=3.5)
                fwopt2 = optimize_firework(os.path.join(path,"Adsorbates",mol_name,str(prefix),"weakopt_"+prefix+".xyz"),
                    opt_software,prefix,socket=socket,
                    opt_method="QuasiNewton",software_kwargs=opt_software_kwargs,
                    run_kwargs={"fmax" : fmaxopt, "steps" : 70},parents=[fwopt],constraints=opt_constraints,
                    ignore_errors=True, metal=metal, facet=facet, priority=3,
                    allow_fizzled_parents=True)
                optfws.append(fwopt)
                optfws2.append(fwopt2)

                vib_obj_dict = {"software": opt_software, "label": mol_name, "software_kwargs": opt_software_kwargs,
                    "constraints": vib_constraints}

            cfw = collect_firework(previbxyzs,True,["vibrations_firework"],[vib_obj_dict],["vib.json"],[],parents=optfws2,label=mol_name,detour=False,
                                   postprocess=postprocess,metal=metal,facet=facet,sites=self["sites"],site_adjacency=self["site_adjacency"],repeats=self["repeats"],slab_path=slab_path)
            newwf = Workflow(optfws+optfws2+[cfw],name=mol_name+"_optvib")
            return FWAction(detours=newwf)
        else:
            return FWAction()


@explicit_serialize
class MolecularTSEstimate(FiretaskBase):
    required_params = ["rxn","ts_path","slab_path","adsorbates_path","rxns_file","path","metal","facet","sites","site_adjacency","repeats",
                        "name_to_adjlist_dict", "gratom_to_molecule_atom_maps",
                        "gratom_to_molecule_surface_atom_maps","irc_mode",
                        "vib_obj_dict","opt_obj_dict","nslab","Eharmtol","Eharmfiltertol","Nharmmin","max_num_hfsp_opts","surrogate_metal",
                        "harm_f_software", "harm_f_software_kwargs"]
    optional_params = ["out_path","spawn_jobs","nprocs","IRC_obj_dict","postprocess"]
    def run_task(self, fw_spec):
        out_path = self["out_path"] if "out_path" in self.keys() else ts_path
        spawn_jobs = self["spawn_jobs"] if "spawn_jobs" in self.keys() else False
        nprocs = self["nprocs"] if "nprocs" in self.keys() else 1
        IRC_obj_dict = self["IRC_obj_dict"] if "IRC_obj_dict" in self.keys() else None

        ts_path = self["ts_path"]
        rxn = self["rxn"]
        index = rxn["index"]
        metal = self["metal"]
        facet = self["facet"]
        nslab = self["nslab"]
        sites = self["sites"]
        repeats = self["repeats"]
        for s in sites:
            s["position"] = np.array(s["position"])
            s["normal"] = np.array(s["normal"])
        
        site_adjacency = {int(k):[int(x) for x in v] for k,v in self["site_adjacency"].items()}
        Eharmtol = self["Eharmtol"]
        Eharmfiltertol = self["Eharmfiltertol"]
        Nharmmin = self["Nharmmin"]
        max_num_hfsp_opts = self["max_num_hfsp_opts"]
        slab_path = self["slab_path"]
        surrogate_metal = self["surrogate_metal"]
        slab = read(slab_path)
        irc_mode = self["irc_mode"]
        harm_f_software = self["harm_f_software"]
        harm_f_software_kwargs = self["harm_f_software_kwargs"]

        adsorbates_path = self["adsorbates_path"]
        postprocess = self["postprocess"] if "postprocess" in self.keys() else False 

        gratom_to_molecule_atom_maps = dict()
        gratom_to_molecule_surface_atom_maps = dict()
        for ad in os.listdir(adsorbates_path):
            if os.path.isdir(os.path.join(adsorbates_path,ad)):
                with open(os.path.join(adsorbates_path,ad,"info.json"),'r') as f:
                    info = json.load(f)
                    gratom_to_molecule_atom_maps[info["name"]] = {int(k):v for k,v in info["atom_to_molecule_atom_map"].items()}
                    gratom_to_molecule_surface_atom_maps[info["name"]] = {int(k):v for k,v in info["gratom_to_molecule_surface_atom_map"].items()}

        reactants = Molecule().from_adjacency_list(rxn["reactant"])
        reactants.multiplicity = reactants.get_radical_count() + 1
        products = Molecule().from_adjacency_list(rxn["product"])
        products.multiplicity = products.get_radical_count() + 1

        reactant_names = rxn["reactant_names"]
        product_names = rxn["product_names"]
        rxn_name = rxn["reaction"]
        family_name = rxn["reaction_family"]

        mol_dict = {name: Molecule().from_adjacency_list(adj.replace("multiplicity -187","")) for name,adj in self["name_to_adjlist_dict"].items()}

        for sm,mol in mol_dict.items():
            mol.multiplicity = mol.get_radical_count() + 1

        reactant_mols = [mol_dict[name] for name in reactant_names]
        product_mols = [mol_dict[name] for name in product_names]

        adsorbates = get_unique_optimized_adsorbates(rxn,adsorbates_path,mol_dict,gratom_to_molecule_surface_atom_maps,sites,nslab)
        
        if any(len(v) == 0 for v in adsorbates.values()):
            raise ValueError("Missing reactant or product for reaction: {}".format({k:len(v) for k,v in adsorbates.items()}))

        forward,species_names = determine_TS_construction(reactant_names,
                    reactant_mols,product_names,product_mols)

        ordered_adsorbates = [adsorbates[name] for name in species_names]

        ts_dict = {"forward": forward, "name": rxn_name, "reactants": reactants.to_adjacency_list(), "products": products.to_adjacency_list(),
            "species_names": species_names, "nslab": nslab}

        num_surf_sites = [len(mol_dict[name].get_surface_sites()) for name in species_names]
        
        if forward:
            reverse_names = product_names
        else:
            temp = products
            products = reactants
            reactants = temp
            reverse_names = reactant_names

        mols = [mol_dict[name] for name in species_names]
        ts_dict["mols"] = [mol.to_adjacency_list() for mol in mols]
        ts_dict["ads_sizes"] = [ads_size(mol) for mol in mols]
        template_mol_map = get_template_mol_map(reactants,mols)
        ts_dict["template_mol_map"] = template_mol_map
        ts_dict["reverse_names"] = reverse_names
        ts_dict["molecule_to_atom_maps"] = [{value:key for key,value in gratom_to_molecule_atom_maps[name].items()} for name in species_names]
        ts_dict["family_name"] = family_name 
        
        with open(os.path.join(ts_path,"info.json"),'w') as f:
            json.dump(ts_dict,f)

        molecule_to_atom_maps = [{value:key for key,value in gratom_to_molecule_atom_maps[name].items()} for name in species_names]
        template_to_ase = {i:get_ase_index(i,template_mol_map,molecule_to_atom_maps,
                    nslab,[ads_size(mol) for mol in mols]) for i in range(len(reactants.atoms))}
        ase_to_mol_num = {}
        for tind,aind in template_to_ase.items():
            if aind:
                for i,mol_map in enumerate(template_mol_map):
                    if tind in mol_map.keys():
                        ase_to_mol_num[aind] = i
                        break

        tsstructs,tsmols,neighbor_sites,ninds = get_unique_TS_structs(adsorbates,species_names,slab,sites,site_adjacency,nslab,num_surf_sites,mol_dict,
                                 gratom_to_molecule_atom_maps,gratom_to_molecule_surface_atom_maps,
                                 facet,metal)

        print("number of TS guesses pre-empty-sites and multiple mappings:")
        print(len(tsstructs))

        nsites = len([a for a in reactants.atoms if a.is_surface_site() and len(a.bonds) == 0])
        
        unique_tsstructs,unique_tsmols,target_sites,label_site_mappings = get_unique_TS_templates_site_pairings(tsstructs,
                                        tsmols,reactants,products,nsites,slab,neighbor_sites,ninds,sites,nslab)
        
        print("number of unique TS guesses:")
        print(len(unique_tsstructs))
        
        tsstructs_out,constraint_lists,atom_bond_potential_lists,site_bond_potential_lists = generate_constraints_harmonic_parameters(
                                            unique_tsstructs,unique_tsmols,label_site_mappings,adsorbates,slab,reactants,
                                             products,rxn["reaction_family"],template_reversed=(not forward),
                                            ordered_names=species_names,reverse_names=reverse_names,
                                            mol_dict=mol_dict,gratom_to_molecule_atom_maps=gratom_to_molecule_atom_maps,
                                            gratom_to_molecule_surface_atom_maps=gratom_to_molecule_surface_atom_maps,
                                            nslab=nslab,facet=facet,metal=metal,slab_sites=sites,site_adjacency=site_adjacency)

        print("number of TS guesses with empty sites and multiple mappings:")
        print(len(tsstructs_out))

        if max_num_hfsp_opts:
            inds = index_site_bond_potential_lists_by_site_distances(site_bond_potential_lists)[:max_num_hfsp_opts].tolist()
            tsstructs_out = [tsstructs_out[ind] for ind in inds]
            atom_bond_potential_lists = [atom_bond_potential_lists[ind] for ind in inds]
            site_bond_potential_lists = [site_bond_potential_lists[ind] for ind in inds]
            constraint_lists = [constraint_lists[ind] for ind in inds]
            print("number of TS guesses after filtering by max distance between sites")
            print(len(tsstructs_out))

        inputs = [ (tsstructs_out[j],atom_bond_potential_lists[j],site_bond_potential_lists[j],nslab,constraint_lists[j],ts_path,j,molecule_to_atom_maps,ase_to_mol_num,harm_f_software,harm_f_software_kwargs) for j in range(len(tsstructs_out))]
        outputs = Parallel(n_jobs=nprocs)(delayed(map_harmonically_forced)(inp) for inp in inputs)

        xyzs = [output[2] for output in outputs if output[0]]
        Es = [output[1] for output in outputs if output[0]]

        xyzs,Es = filter_nonunique_TS_guess_indices(xyzs,Es) #remove identical guesses (that will just get filtered out later in the collect resulting in less guesses)

        Einds = np.argsort(np.array(Es))
        Emin = np.min(np.array(Es))
        xyzsout = []
        for Eind in Einds:
            if Es[Eind]/Emin < Eharmtol: #include all TSs with energy close to Emin
                xyzsout.append(xyzs[Eind])
            elif Es[Eind]/Emin > Eharmfiltertol: #if the energy is much larger than Emin skip it
                continue
            elif len(xyzsout) < Nharmmin: #if the energy isn't similar, but isn't much larger include the smallest until Nharmmin is reached
                xyzsout.append(xyzs[Eind])

        if spawn_jobs:
            if irc_mode == "relaxed" or irc_mode == "fixed":
                irc_obj_dict_forward = deepcopy(self["IRC_obj_dict"])
                irc_obj_dict_forward["forward"] = True
                irc_obj_dict_reverse = deepcopy(self["IRC_obj_dict"])
                irc_obj_dict_reverse["forward"] = False

                ctask = MolecularCollect({"xyzs":xyzsout,"check_symm":True,"fw_generators": ["optimize_firework",["vibrations_firework","IRC_firework","IRC_firework"]],
                    "fw_generator_dicts": [self["opt_obj_dict"],[self["vib_obj_dict"],irc_obj_dict_forward,irc_obj_dict_reverse]],
                    "out_names": ["opt.xyz",["vib.json","irc_forward.traj","irc_reverse.traj"]],"future_check_symms": [True,False], "label": "TS"+str(index)+"_"+rxn_name,
                    "postprocess": postprocess, "metal": metal, "facet": facet, "sites": self["sites"], "site_adjacency": self["site_adjacency"],
                    "slab_path": slab_path, "repeats": repeats})
                cfw = Firework([ctask],name="TS"+str(index)+"_"+rxn_name+"_collect",spec={"_allow_fizzled_parents": True, "_priority": 5})
                newwf = Workflow([cfw],name='rxn_'+str(index)+str(rxn_name))
                return FWAction(detours=newwf) #using detour allows us to inherit children from the original collect to the subsequent collects
                
            #if irc_mode == "skip":
            else:
                ctask = MolecularCollect({"xyzs":xyzsout,"check_symm":True,"fw_generators": ["optimize_firework",["vibrations_firework"]],
                        "fw_generator_dicts": [self["opt_obj_dict"],[self["vib_obj_dict"]]],
                        "out_names": ["opt.xyz",["vib.json"]],"future_check_symms": [True,False], "label": "TS"+str(index)+"_"+rxn_name, "repeats": repeats})
                cfw = Firework([ctask],name="TS"+str(index)+"_"+rxn_name+"_collect",spec={"_allow_fizzled_parents": True, "_priority": 5})
                newwf = Workflow([cfw],name='rxn_'+str(index)+str(rxn_name))
                return FWAction(detours=newwf) #using detour allows us to inherit children from the original collect to the subsequent collects
        else:
            return FWAction()

def collect_firework(xyzs,check_symm,fw_generators,fw_generator_dicts,out_names,future_check_symms,repeats,parents=[],label="",allow_fizzled_parents=False,
                     detour=True,postprocess=False,metal=None,facet=None,sites=None,site_adjacency=None,slab_path=None,atom_bond_mol=None,
                     postprocess_obj_dict=None):
    task = MolecularCollect({"xyzs": xyzs, "check_symm": check_symm, "fw_generators": fw_generators,
        "fw_generator_dicts": fw_generator_dicts, "out_names": out_names, "future_check_symms": future_check_symms, "label": label, 
        "detour": detour, "postprocess": postprocess, "metal": metal, "facet": facet, "sites": sites, "site_adjacency": site_adjacency,
        "slab_path": slab_path, "repeats": repeats, "atom_bond_mol": atom_bond_mol, "postprocess_obj_dict": postprocess_obj_dict})
    return Firework([task],parents=parents,name=label+"collect",spec={"_allow_fizzled_parents": allow_fizzled_parents,"_priority": 5})

def run_fireworks_in_process(fws,workdir=None):
    """
    runs the tasks of the Fireworks fws in order in this process (fusing them into the firework calling this), each
    firework in its own subdirectory of workdir (default the current directory) as if it were its launch directory, so
    the files they write and copy (ex: the FileTransferTasks of optimize_firework) end up where they would from their own
    fireworks; a firework that raises is logged and skipped like a fizzled firework run with ignore_errors (its outputs
    are missing), returns the FWActions of the fireworks that ran
    """
    workdir = os.getcwd() if workdir is None else workdir
    cwd = os.getcwd()
    actions = []
    for i,fw in enumerate(fws):
        d = os.path.join(workdir,"{}_{}".format(i,fw.name))
        os.makedirs(d,exist_ok=True)
        os.chdir(d)
        try:
            for task in fw.tasks:
                action = task.run_task(fw.spec)
                if action is not None:
                    actions.append(action)
        except Exception as e:
            logging.warning("{} failed: {}".format(fw.name,repr(e)))
        finally:
            os.chdir(cwd)
    return actions

@explicit_serialize
class MolecularCollect(CollectTask):
    required_params = ["xyzs","check_symm","fw_generators","fw_generator_dicts","out_names","future_check_symms","label","repeats"]
    optional_params = ["detour","postprocess","metal","facet","sites","site_adjacency","slab_path","atom_bond_mol","postprocess_obj_dict"]
    def run_task(self, fw_spec):
        xyzs = [xyz for xyz in self["xyzs"] if os.path.exists(xyz)] #if the associated task errored a file may not be present
        #atom_bond_mol: adjacency list of an atom-bond Molecule the structures collected here must match, up to borderline
        #contacts (atoms_match_atom_bond_mol; not passed to later stages)
        if "atom_bond_mol" in self.keys() and self["atom_bond_mol"]:
            target = atom_bond_mol_from_adjacency_list(self["atom_bond_mol"])
            xyzs = [xyz for xyz in xyzs if atoms_match_atom_bond_mol(read(xyz),target)]
        if self["check_symm"]:
            xyzs = get_unique_sym(xyzs) #only unique structures
        if len(xyzs) == 0:
            raise ValueError("No xyzs to collect")

        fw_generators = self["fw_generators"]
        fw_generator_dicts = self["fw_generator_dicts"]
        out_names = self["out_names"]
        future_check_symms = self["future_check_symms"]
        detour = self["detour"] if "detour" in self.keys() else True
        postprocess = self["postprocess"] if "postprocess" in self.keys() else False 
        metal = self["metal"] if "metal" in self.keys() else None 
        facet = self["facet"] if "facet" in self.keys() else None 
        sites = self["sites"] if "sites" in self.keys() else None 
        site_adjacency = self["site_adjacency"] if "site_adjacency" in self.keys() else None 
        slab_path = self["slab_path"] if "slab_path" in self.keys() else None
        repeats = self["repeats"] if "repeats" in self.keys() else None
        #postprocess_obj_dict: parameters of an atom_bond_postprocessing_firework run after the last stage (PyntaConfiguration)
        postprocess_obj_dict = self["postprocess_obj_dict"] if "postprocess_obj_dict" in self.keys() else None
        
        for i in range(len(fw_generators)):
            if not isinstance(fw_generators[i],list):
                fw_generators[i] = [fw_generators[i]]
            if not isinstance(fw_generator_dicts[i],list):
                fw_generator_dicts[i] = [fw_generator_dicts[i]]
            if not isinstance(out_names[i],list):
                out_names[i] = [out_names[i]]


        fws = []
        out_xyzs = []
        for i,fw_generator in enumerate(fw_generators[0]):
            fw_generator = globals()[fw_generator]
            for xyz in xyzs:
                d = deepcopy(fw_generator_dicts[0][i])
                d["xyz"] = xyz
                d["out_path"] = os.path.join(os.path.split(xyz)[0],out_names[0][i])
                d["label"] = out_names[0][i]
                d["ignore_errors"] = True
                out_xyzs.append(d["out_path"])
                fw = fw_generator(**d)
                if not isinstance(fw,list):
                    fw = [fw]
                fws.extend(fw)

        if len(fw_generators) > 1:
            task = MolecularCollect({"xyzs": out_xyzs,"check_symm": future_check_symms[0],
                    "fw_generators": fw_generators[1:],"fw_generator_dicts": fw_generator_dicts[1:],
                    "out_names": out_names[1:],"future_check_symms": future_check_symms[1:],"label": self["label"], 
                    "postprocess": postprocess, "metal": metal, "facet": facet, "sites": sites, "site_adjacency": site_adjacency,
                    "slab_path": slab_path, "repeats": repeats, "postprocess_obj_dict": postprocess_obj_dict})
            cfw = Firework([task],parents=fws,name=self["label"]+"collect",spec={"_allow_fizzled_parents":True,"_priority": 4})
            newwf = Workflow(fws+[cfw],name=self["label"]+"collect"+str(-len(self["fw_generators"])))
            if detour:
                return FWAction(detours=newwf) #using detour allows us to inherit children from the original collect to the subsequent collects
            else:
                return FWAction(additions=newwf)
        else: #last round 
            if postprocess_obj_dict:
                pfw = atom_bond_postprocessing_firework(os.path.split(os.path.split(xyzs[0])[0])[0],parents=fws,label=self["label"],
                                                        **postprocess_obj_dict)
            elif postprocess:
                pfw = postprocessing_firework(os.path.split(os.path.split(xyzs[0])[0])[0],metal,facet,sites,site_adjacency,slab_path,self["label"],repeats,parents=fws,
                    priority=10, allow_fizzled_parents=True)
            else:
                pfw = None
            #a Workflow keeps the links between the new fireworks (ex: IRCs after vibrations), a list would add each on its own
            newwf = Workflow(fws+[pfw] if pfw else fws,name=self["label"]+"collectfinal")
            if detour:
                return FWAction(detours=newwf)
            else:
                return FWAction(additions=newwf)

def postprocessing_firework(path,metal,facet,sites,site_adjacency,slab_path,label,repeats,parents=[],priority=10,allow_fizzled_parents=False):
    """
    generates firework that marks the species/TS corresponding to path as complete and then postprocesses everything marked as complete 
    in the Pynta run
    """
    d = {"path" : path, "metal": metal, "facet": facet, "sites": sites, "site_adjacency": site_adjacency, "slab_path": slab_path, "repeats": repeats}
    
    t1 = PostprocessingTask(d)
    return Firework([t1],parents=parents,name=label+"_postprocessing",spec={"_allow_fizzled_parents": allow_fizzled_parents,"_priority": priority})

@explicit_serialize
class PostprocessingTask(FiretaskBase):
    """
    firework that marks the species/TS corresponding to path as complete and then postprocesses everything marked as complete 
    in the Pynta run
    """
    required_params = ["path","metal","facet","sites","site_adjacency","slab_path","repeats"]
    optional_params = []
    def run_task(self, fw_spec):
        path = self["path"]
        metal = self["metal"]
        facet = self["facet"]
        sites = self["sites"]
        repeats = self["repeats"]
        for s in sites:
            s["position"] = np.array(s["position"])
            s["normal"] = np.array(s["normal"])
        
        site_adjacency = {int(k):[int(x) for x in v] for k,v in self["site_adjacency"].items()}
        slab_path = self["slab_path"]
        
        is_TS = os.path.split(path)[1][:2] == "TS"
        
        open(os.path.join(path,"complete.sgnl"),'a').close()
        
        time.sleep(1) #wait one second, in case of any synchronization issues
        
        if is_TS:
            pynta_path = os.path.split(path)[0]
        else:
            pynta_path = os.path.split(os.path.split(path)[0])[0]
            
        spc_dict,ts_dict,spc_dict_thermo = postprocess(pynta_path,metal,facet,sites,site_adjacency,slab_path=slab_path,repeats=repeats,check_finished=True)
        
        write_rmg_libraries(pynta_path,spc_dict,spc_dict_thermo,ts_dict,metal,facet)
    
def TSnudge_firework(xyz,label,forward_path=None,reverse_path=None,spawn_jobs=False,software=None,opt_method=None,sella=False,
        socket=False,software_kwargs={},opt_kwargs={},run_kwargs={},constraints=[],parents=[],out_path=None,ignore_errors=False):
        """
        xyz is really the vibrational output data file
        out_path is a dud variable here
        """
        task = MolecularTSNudge(vib_traj=xyz,label=label,forward_path=forward_path,reverse_path=reverse_path,spawn_jobs=spawn_jobs,software=software,
            opt_method=opt_method,sella=sella,socket=socket,software_kwargs=software_kwargs,opt_kwargs=opt_kwargs,run_kwargs=run_kwargs,
            constraints=constraints,ignore_errors=ignore_errors)
        fw = Firework([task],parents=[],name=label+"TSnudge")
        return fw

@explicit_serialize
class MolecularTSNudge(FiretaskBase):
    required_params = ["vib_traj","label"]
    optional_params = ["forward_path","reverse_path","spawn_jobs","software","opt_method","sella","socket",
            "software_kwargs", "opt_kwargs", "run_kwargs", "constraints", "ignore_errors"]
    def run_task(self, fw_spec):
        forward_path = self["forward_path"] if "forward_path" in self.keys() and self["forward_path"] else os.path.join(os.path.split(self["vib_traj"])[0],self["label"]+"_forward")
        reverse_path = self["reverse_path"] if "reverse_path" in self.keys() and self["reverse_path"] else os.path.join(os.path.split(self["vib_traj"])[0],self["label"]+"_reverse")
        spawn_jobs = self["spawn_jobs"] if "spawn_jobs" in self.keys() else False
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False

        AfterTS.get_forward_and_reverse(
            self["vib_traj"],
            forward_path,
            reverse_path)

        if spawn_jobs:
            fwf = optimize_firework(forward_path+".xyz",self["software"],self["label"],opt_method=self["opt_method"],sella=self["sella"],
                socket=self["socket"],order=0,software_kwargs=self["software_kwargs"],opt_kwargs=self["opt_kwargs"],
                                  run_kwargs=self["run_kwargs"],constraints=self["constraints"],parents=[],
                                  out_path=os.path.join(os.path.split(forward_path)[0],self["label"]+"_forward_optimized.xyz"),
                                  ignore_errors=ignore_errors)
            fwr = optimize_firework(reverse_path+".xyz",self["software"],self["label"],opt_method=self["opt_method"],sella=self["sella"],
                socket=self["socket"],order=0,software_kwargs=self["software_kwargs"],opt_kwargs=self["opt_kwargs"],
                                  run_kwargs=self["run_kwargs"],constraints=self["constraints"],parents=[],
                                  out_path=os.path.join(os.path.split(reverse_path)[0], self["label"]+"_reverse_optimized.xyz"),
                                  ignore_errors=ignore_errors)
            return FWAction(additions=[fwf,fwr])
        else:
            return FWAction()

def IRC_firework(xyz,label,out_path=None,spawn_jobs=False,software=None,
        socket=False,software_kwargs={},opt_kwargs={},run_kwargs={},constraints=[],parents=[],ignore_errors=False,forward=True):
        if out_path is None: out_path = os.path.join(directory,label+"_irc.traj")
        t1 = MolecularIRC(xyz=xyz,label=label,software=software,
            socket=socket,software_kwargs=software_kwargs,opt_kwargs=opt_kwargs,run_kwargs=run_kwargs,
            constraints=constraints,ignore_errors=ignore_errors,forward=forward)
        t2 = FileTransferTask({'files': [{'src': label+'_irc.traj', 'dest': out_path}], 'mode': 'copy', 'ignore_errors' : ignore_errors})
        fw = Firework([t1,t2],parents=[],name=label+"_IRC",spec={"_priority": 0.5})
        return fw

@explicit_serialize
class MolecularIRC(FiretaskBase):
    required_params = ["xyz","label"]
    optional_params = ["software","socket",
            "software_kwargs", "opt_kwargs", "run_kwargs", "constraints", "ignore_errors", "forward"]
    def run_task(self, fw_spec):
        errors = []
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        socket = self["socket"] if "socket" in self.keys() else False
        if socket:
            unixsocket = "ase_"+self["software"].lower()+"_"+self["label"]+"_"+self["xyz"].replace("/","_").replace(".","_")
            socket_address = os.path.join("/tmp","ipi_"+unixsocket)
            if "command" in software_kwargs.keys() and "{unixsocket}" in software_kwargs["command"]:
                software_kwargs["command"] = software_kwargs["command"].format(unixsocket=unixsocket)

        software = to_ase_software(self["software"],software_kwargs)

        opt_kwargs = deepcopy(self["opt_kwargs"]) if "opt_kwargs" in self.keys() else dict()
        run_kwargs = deepcopy(self["run_kwargs"]) if "run_kwargs" in self.keys() else dict()
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        forward = self["forward"] if "forward" in self.keys() else False

        label = self["label"]
        xyz = self['xyz']
        suffix = os.path.split(xyz)[-1].split(".")[-1]

        try:
            if suffix == "xyz":
                sp = read(xyz)
            elif suffix == "traj": #take last point on trajectory
                sp = Trajectory(xyz)[-1]
            else: #assume xyz
                sp = read(xyz)
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                errors.append(e)

        if socket and os.path.exists(socket_address):
            os.unlink(socket_address)

        sp.calc = SocketIOCalculator(software,log=sys.stdout,unixsocket=unixsocket) if socket else software

        constraints = deepcopy(self["constraints"]) if "constraints" in self.keys() else []
        
        out_constraints = []
        for c in constraints:
            if c == "freeze half slab":
                out_constraints.append(FixAtoms([
                    atom.index for atom in sp if atom.position[2] < sp.cell[2, 2] / 2.
                ]))
            elif c.split()[0] == "freeze" and c.split()[1] == "all": #ex: "freeze all Cu"
                sym = c.split()[2]
                out_constraints.append(FixAtoms(
                    indices=[atom.index for atom in sp if atom.symbol == sym]
                    ))
            elif c.split()[0] == "freeze" and c.split()[1] == "up" and c.split()[2] == "to":
                n = int(c.split()[3])
                out_constraints.append(FixAtoms(
                    indices=list(range(n))
                    ))
            else:
                raise ValueError("Could not interpret constraint: {}".format(c))
            
        sp.set_constraint(out_constraints)
        
        opt = IRC(sp,trajectory=label+"_irc.traj",dx=0.1,eta=1e-4,gamma=0.4)
        try:
            if forward:
                run_kwargs["direction"] = "forward"
                opt.run(**run_kwargs)
            else:
                run_kwargs["direction"] = "reverse"
                opt.run(**run_kwargs)
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                errors.append(e)

        if socket:
            try:
                sp.calc.close()
            except Exception as e:
                if self["software"] == "Espresso":
                    pass #Espresso tends to error even after socket calculations finish correctly
                else:
                    if not ignore_errors:
                        raise e
                    else:
                        errors.append(e)

        if not opt.converged():
            e = ValueError
            if not ignore_errors:
                raise e
            else:
                errors.append(e)

        if len(errors) == 0:
            pass
        else:
            return FWAction(stored_data={"error": errors})

        return FWAction()

def HFSP_firework(xyz,atom_bond_potentials,site_bond_potentials,nslab,constraints,molecule_to_atom_maps,ase_to_mol_num,
                      out_path=None,label="",parents=[],ignore_errors=False):
    d = {"xyz": xyz, "atom_bond_potentials": atom_bond_potentials, "site_bond_potentials": site_bond_potentials, 
         "nslab": nslab, "constraints": constraints, "molecule_to_atom_maps": molecule_to_atom_maps, "ase_to_mol_num": ase_to_mol_num,
        "label": label, "ignore_errors": ignore_errors}
    t1 = MolecularHFSP(d)
    directory = os.path.dirname(xyz)
    if out_path is None: out_path = os.path.join(directory,label+".xyz")
    t2 = FileTransferTask({'files': [{'src': label+'.xyz', 'dest': out_path}, {'src': "xtbharm.traj", 'dest': os.path.join(directory,label+".traj")}],
            'mode': 'copy', 'ignore_errors' : ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"HFSP")

@explicit_serialize
class MolecularHFSP(OptimizationTask):
    required_params = ["xyz","atom_bond_potentials","site_bond_potentials","nslab","constraints","molecule_to_atom_maps","ase_to_mol_num"]
    optional_params = ["label","ignore_errors","method"]

    def run_task(self, fw_spec):
        label = self["label"] if "label" in self.keys() else "xtb"
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        method = self["method"] if "method" in self.keys() else "GFN1-xTB"
        
        atom_bond_potentials = self["atom_bond_potentials"]
        site_bond_potentials = self["site_bond_potentials"]
        nslab = self["nslab"]
        molecule_to_atom_maps = [{int(k):v for k,v in x.items()} for x in self["molecule_to_atom_maps"]]
        ase_to_mol_num = {int(k):v for k,v in self["ase_to_mol_num"].items()}
        constraints = self["constraints"]
        xyz = self['xyz']
        
        errors = []
        
        suffix = os.path.split(xyz)[-1].split(".")[-1]
        
        try:
            if suffix == "xyz":
                sp = read(xyz)
            elif suffix == "traj": #take last point on trajectory
                sp = Trajectory(xyz)[-1]
            else: #assume xyz
                sp = read(xyz)
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                errors.append(e)

        spout,Eharm,Fharm = run_harmonically_forced(sp,atom_bond_potentials,site_bond_potentials,nslab,
                    molecule_to_atom_maps=molecule_to_atom_maps,ase_to_mol_num=ase_to_mol_num,
                    method="GFN1-xTB",constraints=constraints)
        if spout:
            if "initial_charges" in sp.arrays.keys(): #avoid bug in ase
                del sp.arrays["initial_charges"]
            write(label+".xyz", spout)
            converged = True 
        else:
            converged = False
        
        return FWAction(stored_data={"error": errors,"converged": converged})

def calculate_configruation_energies_firework(admol_name,tree_file,path,coadname,coad_stable_sites,Nocc_isolated,
                                              coadmol_E_dict,concern_energy_tol=None,out_path=None,parents=[],iter=0,ignore_errors=False):
    d = {"admol_name": admol_name,"tree_file": tree_file,"path": path,"coadname": coadname,
         "coad_stable_sites": coad_stable_sites,"Nocc_isolated": Nocc_isolated,"coadmol_E_dict": coadmol_E_dict, 
         "concern_energy_tol": concern_energy_tol}
    t1 = CalculateConfigurationEnergiesTask(d)
    if out_path is None: 
        out_path_energy = os.path.join(os.path.split(tree_file)[0],"Ncoad_energy_"+admol_name+"_"+coadname+".json")
        out_path_config = os.path.join(os.path.split(tree_file)[0],"Ncoad_config_"+admol_name+"_"+coadname+".json")
        out_path_concern = os.path.join(os.path.split(tree_file)[0],"configs_of_concern_"+admol_name+"_"+coadname+".json")
    else:
        out_path_energy = os.path.join(out_path,"Ncoad_energy_"+admol_name+"_"+coadname+".json")
        out_path_config = os.path.join(out_path,"Ncoad_config_"+admol_name+"_"+coadname+".json")
        out_path_concern = os.path.join(out_path,"configs_of_concern_"+admol_name+"_"+coadname+".json")
    t2 = FileTransferTask({'files': [{'src': "Ncoad_energy_"+admol_name+"_"+coadname+".json", 'dest': out_path_energy},
                                     {'src': "Ncoad_config_"+admol_name+"_"+coadname+".json", 'dest': out_path_config},
                                     {'src': "configs_of_concern_"+admol_name+"_"+coadname+".json", 'dest': out_path_concern}], 'mode': 'copy', 'ignore_errors': ignore_errors})
    return Firework([t1,t2],parents=parents,name=admol_name+"_"+coadname+"_energies"+str(iter))

@explicit_serialize
class CalculateConfigurationEnergiesTask(FiretaskBase):
    required_params = ["admol_name","tree_file","path","coad_stable_sites","Nocc_isolated","coadmol_E_dict","coadname"]
    optional_params = ["concern_energy_tol","ignore_errors"]
    def run_task(self, fw_spec):
        admol_name = self['admol_name']
        tree_file = self["tree_file"]
        path= self["path"]
        coad_stable_sites = self["coad_stable_sites"]
        Nocc_isolated = self["Nocc_isolated"]
        coadname = self["coadname"]
        coadmol_E_dict = {Molecule().from_adjacency_list(k):v for k,v in self["coadmol_E_dict"].items()}
        concern_energy_tol = self["concern_energy_tol"] if "concern_energy_tol" in self.keys() else None
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        
        try:
            nodes = read_nodes(tree_file)
            tree = MultiEvalSubgraphIsomorphicDecisionTreeRegressor([adsorbate_interaction_decomposition],
                                                        nodes=nodes)
            
            with open(os.path.join(path,"Configurations",admol_name+"_"+coadname+".json"),'r') as f:
                configs = [Molecule().from_adjacency_list(m,check_consistency=False) for m in json.load(f)]
            
            Ncoad_energy_dict,Ncoad_config_dict,configs_of_concern_admol = get_cov_energies_configs_concern_tree(tree, configs, coad_stable_sites, Nocc_isolated, concern_energy_tol, 
                                                coadmol_E_dict=coadmol_E_dict)
            with open("Ncoad_energy_"+admol_name+"_"+coadname+".json",'w') as f:
                json.dump(Ncoad_energy_dict,f)
            with open("Ncoad_config_"+admol_name+"_"+coadname+".json",'w') as f:
                json.dump(Ncoad_config_dict,f)
            with open("configs_of_concern_"+admol_name+"_"+coadname+".json",'w') as f:
                json.dump([tuple([v[0].to_adjacency_list(),v[1],v[2],v[3]]) for v in configs_of_concern_admol.values()],f)
                
        except Exception as e:
            if not ignore_errors:
                raise e
            else:
                return FWAction(stored_data={"error": e}, exit=True)

        return FWAction()

def train_covdep_model_firework(path,admol_name_path_dict,admol_name_structure_dict,sites,site_adjacency,
                                pynta_dir, metal, facet, slab_path, calculation_directories, coadnames,
                                coad_stable_sites, software, software_kwargs, software_kwargs_TS, freeze_ind, fmaxopt,  parents=[],Ncalc_per_iter=6,iter=0,max_iters=6,concern_energy_tol=None,ignore_errors=False):
    d = {"path": path, "admol_name_path_dict": admol_name_path_dict, "admol_name_structure_dict": {k : v.to_adjacency_list() for k,v in admol_name_structure_dict.items()},
         "sites": sites, "site_adjacency": {str(k):v for k,v in site_adjacency.items()}, "pynta_dir": pynta_dir, "metal": metal, "facet": facet, "slab_path": slab_path,
         "calculation_directories": calculation_directories, "coadnames": coadnames, "coad_stable_sites": coad_stable_sites, 
        "Ncalc_per_iter": Ncalc_per_iter, "iter": iter, "max_iters": max_iters, "software": software, "software_kwargs": software_kwargs, "software_kwargs_TS": software_kwargs_TS, "freeze_ind": freeze_ind, 
        "fmaxopt": fmaxopt, "concern_energy_tol": concern_energy_tol, "ignore_errors": ignore_errors}
    t1 = TrainCovdepModelTask(d)
    return Firework([t1],parents=parents,name="Training Model "+str(iter),spec={"_allow_fizzled_parents":True, "_priority": 4})

@explicit_serialize
class TrainCovdepModelTask(FiretaskBase):
    required_params = ["path","admol_name_path_dict","admol_name_structure_dict","sites","site_adjacency", "pynta_dir", "metal", "facet",
                       "slab_path", "calculation_directories", "coadnames", "coad_stable_sites", "Ncalc_per_iter", "iter", "max_iters", "software", 
                       "software_kwargs", "software_kwargs_TS", "freeze_ind", "fmaxopt"]
    optional_params = ["concern_energy_tol","ignore_errors"]
    def run_task(self, fw_spec):
        path = self["path"]
        admol_name_path_dict = self["admol_name_path_dict"]
        admol_name_structure_dict = {k: Molecule().from_adjacency_list(v,check_consistency=False) for k,v in self["admol_name_structure_dict"].items()}
        sites = []
        for site in self["sites"]:
            site["normal"] = np.array(site["normal"])
            site["position"] = np.array(site["position"])
            site["indices"] = tuple(site["indices"])
            sites.append(site)
        site_adjacency = {int(k):[int(x) for x in v] for k,v in self["site_adjacency"].items()}
        pynta_dir = self["pynta_dir"]
        metal = self["metal"]
        facet = self["facet"]
        slab_path = self["slab_path"]
        calculation_directories = self["calculation_directories"]
        coadnames  = self["coadnames"]
        Ncalc_per_iter = self["Ncalc_per_iter"]
        iter = self["iter"]
        coad_stable_sites = self["coad_stable_sites"]
        concern_energy_tol = self["concern_energy_tol"] if "concern_energy_tol" in self.keys() else None
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        software_kwargs = self["software_kwargs"]
        software = self["software"]
        freeze_ind = self["freeze_ind"]
        software_kwargs_TS = self["software_kwargs_TS"]
        fmaxopt = self["fmaxopt"]
        max_iters = self["max_iters"]
        
        coads = [admol_name_structure_dict[coadname] for coadname in coadnames]
        coad_simples = {coadname: remove_slab(coads[i]) for i,coadname in enumerate(coadnames)}
        
        coad_paths = {coadname: os.path.join(pynta_dir,"Adsorbates",coadname) for coadname in coadnames}
        slab = read(slab_path)
        nslab = len(slab)
        allowed_structure_site_structures = generate_allowed_structure_site_structures(os.path.join(pynta_dir,"Adsorbates"),sites,site_adjacency,nslab,max_dist=np.inf)
        
        
        nodes_file = os.path.join(os.path.split(pynta.models.__file__)[0],"finetuned_to_dft_delta_model.json")
        nodes_isolated = read_nodes(nodes_file)
        def bond_decomposition_adsorbate(mol):
            pairs = []
            bonds = mol.get_all_edges()
            for bond in bonds:
                if not (bond.atom1.is_surface_site() and bond.atom2.is_surface_site()):
                    pairs.append((mol.atoms.index(bond.atom1), mol.atoms.index(bond.atom2)))

            structs = []
            for pair in pairs:
                m = mol.copy(deep=True)
                for ind in pair:
                    m.atoms[ind].label = "*"
                structs.append(m)

            return structs
            
        sidt_finetuned_to_dft = MultiEvalSubgraphIsomorphicDecisionTreeRegressor(
                    bond_decomposition_adsorbate,
                    nodes=nodes_isolated,
                    root_group = Group().from_adjacency_list("""1 * R u0 px cx {2,[vdW,R,S,D,T,Q]}
                    2 * Rx u0 px cx {1,[vdW,R,S,D,T,Q]}"""),
                    r=[ATOMTYPES[x] for x in ["C", "O", "H", "N", "X"]],
                    r_bonds=[0, 0.05, 1, 2, 3, 4],
                    r_un=[0],
                    r_site=["","fcc","hcp","ontop","bridge"],
                    fract_nodes_expand_per_iter=0.1,
        )
        
        from pynta.coveragedependence import adsorbate_interaction_decomposition
        nodes_file = os.path.join(os.path.split(pynta.models.__file__)[0],"finetuned_to_dft_delta_model.json")
        nodes_covdep = read_nodes(nodes_file)
        r_site = ["","ontop","bridge","hcp","fcc"]
    
        r_atoms = ["C","O","N","H","X"]
        sidt_finetuned_to_covdep = MultiEvalSubgraphIsomorphicDecisionTreeRegressor([adsorbate_interaction_decomposition],
                                                        nodes=nodes_covdep,
                                                        r=[ATOMTYPES[x] for x in r_atoms],
                                                        r_bonds=[1,2,3,4,0.05],
                                                        r_un=[0],
                                                        r_site=r_site,
                                                        max_structures_to_generate_extensions=100,
                                                        fract_nodes_expand_per_iter=0.025,
                                                        iter_max=2,
                                                        iter_item_cap=100,
                                                        weigh_node_selection_by_occurrence=True,
                                                        )

        ad_energy_dict = get_lowest_adsorbate_energies(os.path.join(pynta_dir,"Adsorbates"),sidt_finetuned_to_dft=sidt_finetuned_to_dft)
        coad_Es = {coadname: get_adsorbate_energies(coad_paths[coadname],sidt_finetuned_to_dft=sidt_finetuned_to_dft)[0] for coadname in coadnames}

        coadmol_E_dicts = dict()
        coadmol_stability_dicts = dict()
        for coadname in coadnames:
            coad_path = coad_paths[coadname]
            coadmol_E_dict = dict()
            coadmol_stability_dict = dict()
            for p in os.listdir(coad_path):
                if p == "info.json" or (p not in coad_Es[coadname].keys()):
                    continue
                admol_init,neighbor_sites_init,ninds_init = generate_adsorbate_2D(read(os.path.join(coad_path,p,p+"_init.xyz")),sites,site_adjacency,nslab,max_dist=np.inf,allowed_structure_site_structures=allowed_structure_site_structures)
                admol,neighbor_sites,ninds = generate_adsorbate_2D(read(os.path.join(coad_path,p,p+".xyz")),sites,site_adjacency,nslab,max_dist=np.inf,allowed_structure_site_structures=allowed_structure_site_structures)
                out_struct = split_adsorbed_structures(admol,clear_site_info=False)[0]
                out_struct_init = split_adsorbed_structures(admol_init,clear_site_info=False)[0]
                coadmol_E_dict[out_struct] = coad_Es[coadname][p]
                if admol_init.is_isomorphic(admol,save_order=True):
                    coadmol_stability_dict[out_struct_init] = True
                else:
                    coadmol_stability_dict[out_struct_init] = False
            coadmol_E_dicts[coadname] = coadmol_E_dict
            coadmol_stability_dicts[coadname] = coadmol_stability_dict

        if not os.path.exists(os.path.join(path,"Configurations")):
            info_paths = {adname: os.path.join(os.path.split(os.path.split(p)[0])[0],"info.json") for adname,p in admol_name_path_dict.items()}
            imag_freq_paths = {adname: os.path.join(os.path.split(p)[0],"vib.json_vib.json") for adname,p in admol_name_path_dict.items()}
            unstable_pairs = get_unstable_pairs(os.path.join(path,'pairs'),
                                os.path.join(pynta_dir,"Adsorbates"),
                                sites,site_adjacency,nslab,max_dist=np.inf,show=False, infopath_dict=info_paths, imag_freq_path_dict=imag_freq_paths)
            
            os.makedirs(os.path.join(path,"Configurations"))
            for coadname in coadnames:
                for admol_name,admol in admol_name_structure_dict.items():
                    configs = get_configurations(admol, coad_simples[coadname], coad_stable_sites[coadname],  coadmol_stability_dict=coadmol_stability_dicts[coadname], unstable_groups=unstable_pairs,
                        coadmol_E_dict=coadmol_E_dicts[coadname])
                    
                    with open(os.path.join(path,"Configurations",admol_name+"_"+coadname+".json"),'w') as f:
                        json.dump([x.to_adjacency_list() for x in configs],f)
        
        if iter > 1:
            with open(os.path.join(path,"pairs_datums.json"),'r') as f:
                pairs_datums = [Datum(mol=Molecule().from_adjacency_list(d["mol"],check_consistency=False), value=d["value"]) for d in json.load(f)]
            with open(os.path.join(path,"Iterations",str(iter-1),"cumulative_sample_datums.json"),'r') as f:
                old_sample_datums = [Datum(mol=Molecule().from_adjacency_list(d["mol"],check_consistency=False), value=d["value"]) for d in json.load(f)]
        elif iter == 1:
            with open(os.path.join(path,"pairs_datums.json"),'r') as f:
                pairs_datums = [Datum(mol=Molecule().from_adjacency_list(d["mol"],check_consistency=False), value=d["value"]) for d in json.load(f)]
            old_sample_datums = [] 
        
        if iter == 0:
            computed_configs = []
        else:
            with open(os.path.join(path,"Iterations",str(iter-1),"computed_configurations.json"),'r') as f:
                computed_configs = [Molecule().from_adjacency_list(x,check_consistency=False) for x in json.load(f)]
        
        new_datums_E = []
        new_computed_configs = []
        for d in calculation_directories:
            with open(os.path.join(d,"info.json"),'r') as f:
                info = json.load(f)
            adjlist = info['adjlist']
            coadname = info["coadname"]
            init_config = Molecule().from_adjacency_list(adjlist,check_consistency=False)
            new_computed_configs.append(init_config)
            datum_E,datums_stability = process_calculation(d,ad_energy_dict,slab,metal,facet,sites,site_adjacency,pynta_dir,coadmol_E_dicts[coadname],max_dist=3.0,rxn_alignment_min=0.7,
                coad_disruption_tol=1.1,out_file_name="out",init_file_name="init",vib_file_name="vib_vib",is_ad=None,sidt_finetuned_to_dft=sidt_finetuned_to_dft,sidt_finetuned_to_covdep=sidt_finetuned_to_covdep)
            if datum_E:
                new_datums_E.append(datum_E)
            if datum_E and not datum_E.mol.is_isomorphic(init_config,save_order=True):
                new_computed_configs.append(datum_E.mol)
        
        if not os.path.exists(os.path.join(path,"Iterations",str(iter))):
            os.makedirs(os.path.join(path,"Iterations",str(iter)))
        
        with open(os.path.join(path,"Iterations",str(iter),"computed_configurations.json"),'w') as f:
            json.dump([x.to_adjacency_list() for x in computed_configs+new_computed_configs],f)
        
        if iter == 0:
            pairs_datums = new_datums_E
            with open(os.path.join(path,"pairs_datums.json"),'w') as f:
                json.dump([{"mol": d.mol.to_adjacency_list(),"value": d.value} for d in pairs_datums],f)
            sampling_datums = []
        else:
            sampling_datums = old_sample_datums + new_datums_E
            with open(os.path.join(path,"Iterations",str(iter),"cumulative_sample_datums.json"),'w') as f:
                json.dump([{"mol": d.mol.to_adjacency_list(),"value": d.value}for d in sampling_datums],f)
            
        Nconfigs = len(admol_name_structure_dict)
        Ncoads = 1
        tree = train_sidt_cov_dep_regressor(pairs_datums,sampling_datums,r_site=None,
                            r_atoms=None,node_fract_training=0.7)
        
        tree_file = os.path.join(path,"Iterations",str(iter),"regressor.json")
        write_nodes(tree,tree_file)
        
        config_E_fws = []
        for coadname in coadnames:
            for admol_name in admol_name_path_dict.keys():
                st = admol_name_structure_dict[admol_name]
                Nocc_isolated = len([a for a in st.atoms if a.is_surface_site() and any(not a2.is_surface_site() for a2 in a.bonds.keys())])
                fw = calculate_configruation_energies_firework(admol_name,tree_file,path,coadname,coad_stable_sites[coadname],Nocc_isolated,
                                                {k.to_adjacency_list(): v for k,v in coadmol_E_dicts[coadname].items()},concern_energy_tol=concern_energy_tol,parents=[],iter=iter,ignore_errors=ignore_errors)
                config_E_fws.append(fw)
        
        scfw = select_calculations_firework(path,admol_name_path_dict,admol_name_structure_dict,sites,site_adjacency,
                            pynta_dir, metal, facet, slab_path, calculation_directories, coadnames,
                            coad_stable_sites, software, software_kwargs, software_kwargs_TS, freeze_ind, fmaxopt, parents=config_E_fws,Ncalc_per_iter=Ncalc_per_iter,iter=iter,
                            max_iters=max_iters,concern_energy_tol=concern_energy_tol,ignore_errors=ignore_errors)
        
        newwf = Workflow(config_E_fws+[scfw],name="Select Calculations "+str(iter))
        
        return FWAction(detours=newwf)

def select_calculations_firework(path,admol_name_path_dict,admol_name_structure_dict,sites,site_adjacency,
                                pynta_dir, metal, facet, slab_path, calculation_directories, coadnames,
                                coad_stable_sites, software, software_kwargs, software_kwargs_TS, freeze_ind, fmaxopt, parents=[],Ncalc_per_iter=6,iter=0,max_iters=6,concern_energy_tol=None,ignore_errors=False):
    d = {"path": path,"admol_name_path_dict": admol_name_path_dict,"admol_name_structure_dict": {k:v.to_adjacency_list() for k,v in admol_name_structure_dict.items()},
         "sites": sites, "site_adjacency": {str(k): v for k,v in site_adjacency.items()}, "pynta_dir": pynta_dir, "metal": metal, "facet": facet, "slab_path": slab_path,
         "calculation_directories": calculation_directories, "coadnames": coadnames, "coad_stable_sites": coad_stable_sites, 
         "Ncalc_per_iter": Ncalc_per_iter, "software": software, "iter": iter, "max_iters": max_iters,
                       "software_kwargs": software_kwargs, "software_kwargs_TS": software_kwargs_TS, "freeze_ind": freeze_ind, 
                       "fmaxopt": fmaxopt, "concern_energy_tol": concern_energy_tol, "ignore_errors": ignore_errors}
    t1 = SelectCalculationsTask(d)
    return Firework([t1],parents=parents,name="Selecting Calculations "+str(iter),spec={"_priority": 4})

@explicit_serialize
class SelectCalculationsTask(FiretaskBase):
    required_params = ["path","admol_name_path_dict","admol_name_structure_dict","sites","site_adjacency", "pynta_dir", "metal", "facet",
                       "slab_path", "calculation_directories", "coadnames", "coad_stable_sites", "iter", "software", "max_iters",
                       "software_kwargs", "software_kwargs_TS", "freeze_ind", "fmaxopt"]
    optional_params = ["concern_energy_tol","ignore_errors"]
    def run_task(self, fw_spec):
        path = self["path"]
        admol_name_path_dict = self["admol_name_path_dict"]
        admol_name_structure_dict = {k: Molecule().from_adjacency_list(v,check_consistency=False) for k,v in self["admol_name_structure_dict"].items()}
        sites = []
        sites = []
        for site in self["sites"]:
            site["normal"] = np.array(site["normal"])
            site["position"] = np.array(site["position"])
            site["indices"] = tuple(site["indices"])
            sites.append(site)
        site_adjacency = {int(k):[int(x) for x in v] for k,v in self["site_adjacency"].items()}
        pynta_dir = self["pynta_dir"]
        metal = self["metal"]
        facet = self["facet"]
        slab_path = self["slab_path"]
        calculation_directories = self["calculation_directories"]
        coadnames  = self["coadnames"]
        Ncalc_per_iter = self["Ncalc_per_iter"]
        iter = self["iter"]
        coad_stable_sites = self["coad_stable_sites"]
        concern_energy_tol = self["concern_energy_tol"] if "concern_energy_tol" in self.keys() else None
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False
        software_kwargs = self["software_kwargs"]
        software = self["software"]
        freeze_ind = self["freeze_ind"]
        software_kwargs_TS = self["software_kwargs_TS"]
        fmaxopt = self["fmaxopt"]
        max_iters = self["max_iters"]
        
        if iter == max_iters: #terminate
            return FWAction()
        
        coads = {coadname: admol_name_structure_dict[coadname] for coadname in coadnames}
        
        coad_paths = {coadname: os.path.join(pynta_dir,"Adsorbates",coadname) for coadname in coadnames}
        
        slab = read(slab_path)
        nslab = len(slab)
        
        allowed_structure_site_structures = generate_allowed_structure_site_structures(os.path.join(pynta_dir,"Adsorbates"),sites,site_adjacency,nslab,max_dist=np.inf)
        
        ad_energy_dict = get_lowest_adsorbate_energies(os.path.join(pynta_dir,"Adsorbates"))
        coad_Es = {coadname: get_adsorbate_energies(coad_paths[coadname])[0] for coadname in coadnames}
        coadmol_E_dicts = dict()
        coadmol_stability_dicts = dict()
        for coadname in coadnames:
            coadmol_E_dict = dict()
            coadmol_stability_dict = dict()
            for p in os.listdir(coad_paths[coadname]):
                if p == "info.json" or (p not in coad_Es[coadname].keys()):
                    continue
                admol_init,neighbor_sites_init,ninds_init = generate_adsorbate_2D(read(os.path.join(coad_paths[coadname],p,p+"_init.xyz")),sites,site_adjacency,nslab,max_dist=np.inf)
                admol,neighbor_sites,ninds = generate_adsorbate_2D(read(os.path.join(coad_paths[coadname],p,p+".xyz")),sites,site_adjacency,nslab,max_dist=np.inf)
                out_struct = split_adsorbed_structures(admol,clear_site_info=False)[0]
                out_struct_init = split_adsorbed_structures(admol_init,clear_site_info=False)[0]
                coadmol_E_dict[out_struct] = coad_Es[coadname][p] 
                if admol_init.is_isomorphic(admol,save_order=True):
                    coadmol_stability_dict[out_struct_init] = True
                else:
                    coadmol_stability_dict[out_struct_init] = False
            
            coadmol_E_dicts[coadname] = coadmol_E_dict
            coadmol_stability_dicts[coadname] = coadmol_stability_dict
        
        #load configurations and Ncoad_energies
        configs_of_concern_by_coad_admol = dict()
        Ncoad_energy_by_coad_admol = dict()
        for coadname in coadnames:
            configs_of_concern_by_coad_admol[coadname] = dict()
            Ncoad_energy_by_coad_admol[coadname] = dict()
            for admol_name,st in admol_name_structure_dict.items():
                config_path = os.path.join(path,"Iterations",str(iter),"configs_of_concern_"+admol_name+"_"+coadname+".json")
                with open(config_path,'r') as f:
                    configs_of_concern_by_coad_admol[coadname][admol_name] = [(Molecule().from_adjacency_list(k[0],check_consistency=False),k[1],k[2],k[3]) for k in json.load(f)]
                Ncoad_energy_path = os.path.join(path,"Iterations",str(iter),"Ncoad_energy_"+admol_name+"_"+coadname+".json")
                with open(Ncoad_energy_path,'r') as f:
                    Ncoad_energy_by_coad_admol[coadname][admol_name] = {int(k):v for k,v in json.load(f).items()}
                
        #load tree
        nodes = read_nodes(os.path.join(path,"Iterations",str(iter),"regressor.json"))
        tree = MultiEvalSubgraphIsomorphicDecisionTreeRegressor([adsorbate_interaction_decomposition],
                                            nodes=nodes)
        
        #load computed configs
        with open(os.path.join(path,"Iterations",str(iter),"computed_configurations.json"),'r') as f:
            computed_configs = [Molecule().from_adjacency_list(x,check_consistency=False) for x in json.load(f)]
        
        
        configs_for_calculation,coad_admol_to_config_for_calculation = get_configs_for_calculation(configs_of_concern_by_coad_admol,Ncoad_energy_by_coad_admol,admol_name_structure_dict,coadnames,computed_configs,tree,Ncalc_per_iter)

        os.makedirs(os.path.join(path,"Iterations",str(iter),"Samples"))
        assert len(configs_for_calculation) > 0, configs_for_calculation
        sample_fws = []
        calculation_directories = []
        for i,config in enumerate(configs_for_calculation):
            adname = None
            coadname = None
            breaking = False
            for cname in coad_admol_to_config_for_calculation.keys():
                for admol_name,config_list in coad_admol_to_config_for_calculation[cname].items():
                    if any(x is config for x in config_list):
                        adname = admol_name
                        coadname = cname
                        breaking = True
                        break
                if breaking:
                    break
            else:
                logging.error(config.to_adjacency_list())
                logging.error(coad_admol_to_config_for_calculation.keys())
                logging.error([[admol_name for admol_name,config_list in coad_admol_to_config_for_calculation[cname].items()] for cname in coad_admol_to_config_for_calculation.keys()])
                raise ValueError
            
            partial_admol = admol_name_structure_dict[adname]
            admol_path = admol_name_path_dict[adname]
            partial_atoms = read(admol_path)
            init_atoms = mol_to_atoms(config,slab,sites,metal,partial_atoms=partial_atoms,partial_admol=partial_admol)
            os.makedirs(os.path.join(path,"Iterations",str(iter),"Samples",str(i)))
            init_path = os.path.join(path,"Iterations",str(iter),"Samples",str(i),"init.xyz")
            write(init_path,init_atoms)
            calculation_directories.append(os.path.split(init_path)[0])
            json_out = {"adjlist": config.to_adjacency_list(), "xyz": admol_path, "coadname": coadname}
            with open(os.path.join(os.path.split(init_path)[0],'info.json'),'w') as f:
                json.dump(json_out,f)
            
            if not any(bd.get_order_str() == 'R' for bd in config.get_all_edges()):
                fwopt = optimize_firework(init_path,
                        software,"weakopt",
                        opt_method="MDMin",opt_kwargs={'dt': 0.05,"trajectory": "weakopt.traj"},software_kwargs=software_kwargs,order=0,
                        run_kwargs={"fmax" : 0.5, "steps" : 30},parents=[],
                            constraints=["freeze up to {}".format(freeze_ind)],
                        ignore_errors=True, metal=metal, facet=facet, priority=3)
                fwopt2 = optimize_firework(os.path.join(os.path.split(init_path)[0],"weakopt.xyz"),
                                software,"out",
                                opt_method="QuasiNewton",opt_kwargs={"trajectory": "out.traj"},software_kwargs=software_kwargs,order=0,
                                run_kwargs={"fmax" : fmaxopt, "steps" : 70},parents=[fwopt],
                                constraints=["freeze up to {}".format(freeze_ind)],
                                ignore_errors=True, metal=metal, facet=facet, priority=2)
            
                fwvib = vibrations_firework(os.path.join(os.path.split(init_path)[0],"out.xyz"),
                                            software,"vib",software_kwargs=software_kwargs,parents=[fwopt2],
                                            constraints=["freeze up to "+str(nslab)])
                sample_fws.extend([fwopt,fwopt2,fwvib])
            else:
                fwopt = optimize_firework(init_path,
                        software,"out", sella=True, 
                        opt_kwargs={"trajectory": "out.traj"},software_kwargs=software_kwargs_TS,
                        order=1,
                        run_kwargs={"fmax" : fmaxopt, "steps" : 70},parents=[],
                            constraints=["freeze up to {}".format(freeze_ind)],
                        ignore_errors=True, metal=metal, facet=facet, priority=3)
        
                fwvib = vibrations_firework(os.path.join(os.path.split(init_path)[0],"out.xyz"),
                                            software,"vib",software_kwargs=software_kwargs,parents=[fwopt],
                                            constraints=["freeze up to "+str(nslab)])
                sample_fws.extend([fwopt,fwvib])
            
        tfw = train_covdep_model_firework(path,admol_name_path_dict,admol_name_structure_dict,sites,site_adjacency,
                            pynta_dir, metal, facet, slab_path, calculation_directories, coadnames,
                            coad_stable_sites, software, software_kwargs, software_kwargs_TS, freeze_ind, fmaxopt, parents=sample_fws,
                            Ncalc_per_iter=Ncalc_per_iter,iter=iter+1,max_iters=max_iters,concern_energy_tol=concern_energy_tol,ignore_errors=ignore_errors)
        newwf = Workflow(sample_fws+[tfw],name="Train Iteration "+str(iter+1))
        
        return FWAction(detours=newwf)
        

#------------------------------------------------------------------------------------------------------------------------
#tasks for PyntaConfiguration workflows on the site-less atom-bond representation (every metal atom explicit, see
#atoms_to_atom_bond_mol in geometricanalysis.py and the atom-bond transition state functions in transitionstate.py)

def atom_bond_spring_firework(xyz,software,label,software_kwargs={},potentials_path=None,guard_rails=True,opt_method="BFGS",
                              fmax=0.05,steps=500,parents=[],out_path=None,ignore_errors=False,priority=1,allow_fizzled_parents=False):
    """
    firework optimizing the structure in xyz with software plus the spring potentials in potentials_path (default
    potentials.json next to xyz, from get_atom_bond_3D_initial_guess or get_atom_bond_ts_guess), see
    optimize_atom_bond_3D_initial_guess for guard_rails, the result is copied to out_path (default label.xyz next to xyz)
    and the trajectory to label.traj next to xyz
    """
    d = {"xyz": xyz, "software": software, "label": label, "software_kwargs": software_kwargs, "potentials_path": potentials_path,
         "guard_rails": guard_rails, "opt_method": opt_method, "fmax": fmax, "steps": steps, "ignore_errors": ignore_errors}
    t1 = AtomBondSpringOptimizationTask(d)
    directory = os.path.dirname(xyz)
    if out_path is None: out_path = os.path.join(directory,label+".xyz")
    t2 = FileTransferTask({'files': [{'src': label+'.xyz', 'dest': out_path}, {'src': label+'.traj', 'dest': os.path.join(directory,label+".traj")}],
            'mode': 'copy', 'ignore_errors' : ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"spring",spec={"_allow_fizzled_parents": allow_fizzled_parents,"_priority": priority})

@explicit_serialize
class AtomBondSpringOptimizationTask(OptimizationTask):
    required_params = ["xyz","software","label"]
    optional_params = ["software_kwargs","potentials_path","guard_rails","opt_method","fmax","steps","ignore_errors"]
    def run_task(self, fw_spec):
        xyz = self["xyz"]
        label = self["label"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        potentials_path = self["potentials_path"] if "potentials_path" in self.keys() and self["potentials_path"] else os.path.join(os.path.dirname(xyz),"potentials.json")
        guard_rails = self["guard_rails"] if "guard_rails" in self.keys() else True
        opt_method = self["opt_method"] if "opt_method" in self.keys() else "BFGS"
        fmax = self["fmax"] if "fmax" in self.keys() else 0.05
        steps = self["steps"] if "steps" in self.keys() else 500
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False

        try:
            atoms = read(xyz)
            with open(potentials_path,"r") as f:
                potentials = json.load(f)
            sp,Espring = optimize_atom_bond_3D_initial_guess(atoms,potentials,software=self["software"],software_kwargs=software_kwargs,
                                                             opt_method=opt_method,fmax=fmax,steps=steps,trajectory=label+".traj",
                                                             guard_rails=guard_rails)
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)})

        write(label+".xyz",sp.copy()) #the copy drops the spring calculator, whose energy and forces include the springs
        return FWAction(stored_data={"spring_energy": float(Espring)})

def atom_bond_irc_output_files(label):
    """files written by AtomBondIRCTask with label"""
    return [label+"_forward.traj",label+"_reverse.traj",label+"_forward_end.xyz",label+"_reverse_end.xyz",label+"_validation.json"]

def atom_bond_irc_firework(xyz,software,label,software_kwargs={},ts_guess_path=None,dx_scales=[1.0],irc_kwargs={},
                           hessian_path=None,parents=[],out_path=None,ignore_errors=False,priority=0.5,found_reaction_obj_dict=None,
                           neb_obj_dict=None,constraints=["freeze fixed"]):
    """
    firework running forward and reverse IRCs from the transition state in xyz and checking that their relaxed endpoints
    are the reactant and product in ts_guess_path (default ts_guess.json next to xyz, written by AtomBondTSEstimate),
    see run_and_validate_atom_bond_ts_ircs (irc_kwargs are passed to it), the IRC trajectories, relaxed endpoints and
    validation are copied to label_forward.traj, label_reverse.traj, label_forward_end.xyz, label_reverse_end.xyz and
    label_validation.json in the directory of out_path (default the directory of xyz)
    the IRCs and the relaxations of their endpoints use constraints (get_constraints, as for the configuration and
    transition state optimizations)
    if hessian_path (vibrations of xyz, see get_atom_bond_vib_hessian) exists when the IRCs run they start from its
    Hessian, otherwise Sella estimates it, the firework runs even if its parents fizzled (ex: the vibrations)
    if found_reaction_obj_dict ("run_path" of the PyntaConfiguration run, "vib_obj_dict", "vib_generator" and
    "postprocess_obj_dict" of its configurations) is given and the IRCs do not give the target reaction but the
    transition state has an imaginary frequency (in hessian_path) and its IRC endpoints differ
    (check_atom_bond_found_reaction), the reaction between the endpoints is added to the run
    (register_atom_bond_found_reaction) and fireworks computing the vibrations of its new structures are added
    (atom_bond_found_reaction_fireworks)
    if neb_obj_dict (atom_bond_neb_firework's arguments other than ts_path and guess_index) is given and the IRCs do not
    validate a guess that is not from a nudged elastic band, a band between its reactant and product is detoured as a new
    guess (AtomBondNEBTask)
    """
    directory = os.path.dirname(out_path) if out_path else os.path.dirname(xyz)
    d = {"xyz": xyz, "software": software, "label": label, "software_kwargs": software_kwargs, "ts_guess_path": ts_guess_path,
         "dx_scales": dx_scales, "irc_kwargs": irc_kwargs, "hessian_path": hessian_path, "ignore_errors": ignore_errors,
         "found_reaction_obj_dict": found_reaction_obj_dict, "out_dir": directory, "neb_obj_dict": neb_obj_dict,
         "constraints": constraints}
    t1 = AtomBondIRCTask(d)
    t2 = FileTransferTask({'files': [{'src': f, 'dest': os.path.join(directory,f)} for f in atom_bond_irc_output_files(label)],
                           'mode': 'copy', 'ignore_errors': ignore_errors})
    return Firework([t1,t2],parents=parents,name=label+"_IRC",spec={"_priority": priority,"_allow_fizzled_parents": True})

def atom_bond_vib_irc_fireworks(xyz,label,vib_obj_dict,irc_obj_dict,vib_generator="vibrations_firework",vib_label="vib.json",
                                parents=[],out_path=None,ignore_errors=False):
    """
    fireworks computing the vibrations of the transition state in xyz (the firework generator named vib_generator with
    vib_obj_dict, written as vib_label_vib.json) and then its IRCs started from their Hessian (atom_bond_irc_firework
    with irc_obj_dict and label), both in the directory of out_path (default the directory of xyz)
    """
    directory = os.path.dirname(out_path) if out_path else os.path.dirname(xyz)
    fwvib = globals()[vib_generator](**dict(vib_obj_dict,xyz=xyz,label=vib_label,out_path=os.path.join(directory,vib_label),
                                            parents=parents,ignore_errors=ignore_errors))
    fwirc = atom_bond_irc_firework(**dict(irc_obj_dict,xyz=xyz,label=label,out_path=out_path,parents=[fwvib],ignore_errors=ignore_errors,
                                          hessian_path=os.path.join(directory,vib_label+"_vib.json")))
    return [fwvib,fwirc]

@explicit_serialize
class AtomBondIRCTask(FiretaskBase):
    required_params = ["xyz","software","label"]
    optional_params = ["software_kwargs","ts_guess_path","dx_scales","irc_kwargs","hessian_path","ignore_errors","found_reaction_obj_dict","out_dir",
                       "neb_obj_dict","constraints"]
    def run_task(self, fw_spec):
        xyz = self["xyz"]
        label = self["label"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        ts_guess_path = self["ts_guess_path"] if "ts_guess_path" in self.keys() and self["ts_guess_path"] else os.path.join(os.path.dirname(xyz),"ts_guess.json")
        dx_scales = self["dx_scales"] if "dx_scales" in self.keys() else [1.0]
        irc_kwargs = deepcopy(self["irc_kwargs"]) if "irc_kwargs" in self.keys() else dict()
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else False

        constraints = self["constraints"] if "constraints" in self.keys() else ["freeze fixed"]

        try:
            ts = read(xyz)
            ts.set_constraint(get_constraints(ts,constraints)[0])
            with open(ts_guess_path,"r") as f:
                guess = json.load(f)
            reactant = read(guess["reactant_xyz"])
            product = read(guess["product_xyz"])
            product_to_reactant_map = {int(k):v for k,v in guess["product_to_reactant_map"].items()}
            hessian_path = self["hessian_path"] if "hessian_path" in self.keys() else None
            if hessian_path and os.path.exists(hessian_path):
                try:
                    irc_kwargs["hessian"] = get_atom_bond_vib_hessian(ts,hessian_path)
                except Exception as e:
                    logging.warning("Could not start the IRCs from the vibrations in {}: {}".format(hessian_path,e))
            forward,reverse,validation = run_and_validate_atom_bond_ts_ircs(ts,reactant,product,software=self["software"],
                    software_kwargs=software_kwargs,product_to_reactant_map=product_to_reactant_map,dx_scales=dx_scales,
                    trajectory_prefix="ts",**irc_kwargs)
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)})

        validation["vib_hessian"] = "hessian" in irc_kwargs
        for direction,end in [("forward",forward),("reverse",reverse)]:
            if os.path.exists("ts_irc_"+direction+".traj"):
                os.rename("ts_irc_"+direction+".traj",label+"_"+direction+".traj")
            write(label+"_"+direction+"_end.xyz",end)

        #a saddle point whose IRCs connect two other minima: its reaction is added to the run (found_reaction_obj_dict)
        fws = []
        found_obj_dict = self["found_reaction_obj_dict"] if "found_reaction_obj_dict" in self.keys() else None
        hessian_path = self["hessian_path"] if "hessian_path" in self.keys() else None
        if not validation["valid"] and found_obj_dict and hessian_path and os.path.exists(hessian_path):
            try:
                with open(hessian_path,"r") as f:
                    frequencies = json.load(f)["frequencies"]
                check = check_atom_bond_found_reaction(ts,forward,reverse,frequencies)
                validation["found_reaction"] = check
                if check["found"]:
                    ts_dir = os.path.dirname(xyz)
                    files = {"opt.xyz": xyz, "vib.json_vib.json": hessian_path, "vib.0.traj": os.path.join(ts_dir,"vib.0.traj")}
                    for name in ["forward.traj","reverse.traj","forward_end.xyz","reverse_end.xyz"]:
                        files["irc_"+name] = os.path.abspath(label+"_"+name)
                    registration = register_atom_bond_found_reaction(found_obj_dict["run_path"],ts_dir,guess,forward,reverse,files,check=check)
                    validation["found_reaction"].update({k: registration[k] for k in ["reaction","guess","new_reaction","new_configurations"]})
                    fws = atom_bond_found_reaction_fireworks(registration,found_obj_dict["vib_obj_dict"],
                            vib_generator=found_obj_dict.get("vib_generator","vibrations_firework"),
                            postprocess_obj_dict=found_obj_dict.get("postprocess_obj_dict"))
            except Exception as e:
                logging.warning("Could not add the reaction between the IRC endpoints of {}: {}".format(xyz,e))
                validation["found_reaction_error"] = repr(e)

        #IRC endpoints that are better relaxations of the target reactant or product become structures of that configuration
        if found_obj_dict and any(end.info.get("lower_variant") for end in (forward,reverse)):
            try:
                registration = register_atom_bond_lower_variants(found_obj_dict["run_path"],os.path.dirname(xyz),
                                                                 [("forward",forward),("reverse",reverse)])
                validation["lower_variant_structures"] = [d for _,d in registration["new_structures"]]
                fws += atom_bond_found_reaction_fireworks(registration,found_obj_dict["vib_obj_dict"],
                        vib_generator=found_obj_dict.get("vib_generator","vibrations_firework"),
                        postprocess_obj_dict=found_obj_dict.get("postprocess_obj_dict"))
            except Exception as e:
                logging.warning("Could not add the lower energy IRC endpoints of {}: {}".format(xyz,e))
                validation["lower_variant_error"] = repr(e)

        #a guess that does not validate gets a new guess from a nudged elastic band between its reactant and product
        #(neb_obj_dict, see atom_bond_neb_firework), unless it came from one; children of this firework wait for it
        detours = []
        neb_obj_dict = self["neb_obj_dict"] if "neb_obj_dict" in self.keys() else None
        if not validation["valid"] and neb_obj_dict and guess.get("source") != "neb":
            ts_dir = os.path.dirname(xyz)
            detours = [atom_bond_neb_firework(os.path.dirname(ts_dir),int(os.path.basename(ts_dir)),**neb_obj_dict)]
            validation["neb_fallback"] = True

        with open(label+"_validation.json","w") as f:
            json.dump(validation,f)
        #FireWorks skips the remaining tasks of a firework (the copy of these outputs) when a task adds fireworks
        if (fws or detours) and "out_dir" in self.keys() and self["out_dir"]:
            for name in atom_bond_irc_output_files(label):
                if os.path.exists(name):
                    shutil.copy(name,os.path.join(self["out_dir"],name))
        return FWAction(additions=fws,detours=detours,stored_data={"valid": validation["valid"],"validation": validation})

def atom_bond_neb_firework(ts_path,guess_index,software,opt_obj_dict,vib_obj_dict,irc_obj_dict,software_kwargs={},neb_kwargs={},
                           vib_generator="vibrations_firework",parents=[],ignore_errors=True,priority=0.5):
    """
    firework adding a transition state guess for the reaction in ts_path (AtomBondTSEstimate) from a nudged elastic band
    between the reactant and aligned product of its guess guess_index (whose IRCs did not validate), see AtomBondNEBTask
    """
    d = {"ts_path": ts_path, "guess_index": guess_index, "software": software, "software_kwargs": software_kwargs,
         "neb_kwargs": neb_kwargs, "opt_obj_dict": opt_obj_dict, "vib_obj_dict": vib_obj_dict, "irc_obj_dict": irc_obj_dict,
         "vib_generator": vib_generator, "ignore_errors": ignore_errors}
    return Firework([AtomBondNEBTask(d)],parents=parents,name=os.path.basename(os.path.normpath(ts_path))+"_neb"+str(guess_index),
                    spec={"_priority": priority})

@explicit_serialize
class AtomBondNEBTask(FiretaskBase):
    """
    a new transition state guess for a reaction whose guess guess_index (in ts_path/<guess_index>) did not validate: the
    highest image of a climbing image nudged elastic band between the guess's reactant and aligned product with software
    (the harmonic level of theory, get_atom_bond_neb_ts_guess with neb_kwargs) becomes guess m = the next index in
    ts_path/<m> (neb.xyz, neb.traj, product.xyz, ts_guess.json with "source" "neb", "neb_from" and the band's "neb"
    results, and an entry in ts_path/info.json), which is optimized to a saddle point like the spring based guesses
    (optimize_firework with opt_obj_dict, run in this firework) and then gets vibrations and then IRCs started from their
    Hessian (atom_bond_vib_irc_fireworks with vib_obj_dict and irc_obj_dict), detoured so children of this firework wait
    on them
    """
    required_params = ["ts_path","guess_index","software","opt_obj_dict","vib_obj_dict","irc_obj_dict"]
    optional_params = ["software_kwargs","neb_kwargs","vib_generator","ignore_errors"]
    def run_task(self, fw_spec):
        import fcntl
        ts_path = self["ts_path"]
        software_kwargs = deepcopy(self["software_kwargs"]) if "software_kwargs" in self.keys() else dict()
        neb_kwargs = self["neb_kwargs"] if "neb_kwargs" in self.keys() and self["neb_kwargs"] else dict()
        ignore_errors = self["ignore_errors"] if "ignore_errors" in self.keys() else True
        with open(os.path.join(ts_path,str(self["guess_index"]),"ts_guess.json"),"r") as f:
            source = json.load(f)
        try:
            reactant = read(source["reactant_xyz"])
            aligned = read(source["product_xyz"])
            product = reactant.copy()
            for p,r in source["product_to_reactant_map"].items():
                product.positions[r] = aligned.positions[int(p)]
            ts,neb = get_atom_bond_neb_ts_guess(reactant,product,software=self["software"],software_kwargs=software_kwargs,
                                                trajectory="neb.traj",**neb_kwargs)
        except Exception as e:
            if not ignore_errors:
                raise e
            return FWAction(stored_data={"error": repr(e)})
        write("neb.xyz",ts)

        #guesses of a reaction can fail and add their bands at the same time
        with open(os.path.join(ts_path,".guesses.lock"),"w") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            with open(os.path.join(ts_path,"info.json"),"r") as f:
                info = json.load(f)
            m = max(int(g["index"]) for g in info["guesses"])+1
            d = os.path.join(ts_path,str(m))
            os.makedirs(d)
            shutil.copy("neb.xyz",os.path.join(d,"neb.xyz"))
            shutil.copy("neb.traj",os.path.join(d,"neb.traj"))
            write(os.path.join(d,"product.xyz"),product)
            guess = dict(source,index=m,product_xyz=os.path.join(d,"product.xyz"),
                         product_to_reactant_map={str(i): i for i in range(len(product))},
                         source="neb",neb_from=self["guess_index"],neb=neb)
            with open(os.path.join(d,"ts_guess.json"),"w") as f:
                json.dump(guess,f)
            info["guesses"].append(guess)
            write_json_atomic(os.path.join(ts_path,"info.json"),info)

        opt = os.path.join(d,"opt.xyz")
        run_fireworks_in_process([optimize_firework(**dict(self["opt_obj_dict"],xyz=os.path.join(d,"neb.xyz"),out_path=opt,
                                                           label="opt.xyz",ignore_errors=True))])
        if not os.path.exists(opt):
            return FWAction(stored_data={"guess": m,"neb": neb,"error": "the saddle point optimization failed"})
        vib_generator = self["vib_generator"] if "vib_generator" in self.keys() and self["vib_generator"] else "vibrations_firework"
        fws = atom_bond_vib_irc_fireworks(opt,"irc",self["vib_obj_dict"],self["irc_obj_dict"],vib_generator=vib_generator)
        return FWAction(detours=[Workflow(fws,name=os.path.basename(os.path.normpath(ts_path))+"_neb"+str(m))],
                        stored_data={"guess": m,"neb": neb})

def same_atom_bond_bonding(atoms1,atoms2):
    """whether two structures with the same atoms in the same order have the same bonds"""
    return get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms1,bond_orders=False)) == \
        get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms2,bond_orders=False))

def write_json_atomic(path,data):
    """writes data to path through a temporary file, so readers never see a partly written file"""
    tmp = path+".tmp"
    with open(tmp,"w") as f:
        json.dump(data,f)
    os.replace(tmp,path)

def add_atom_bond_configuration_structure(run_path,name,atoms,start_xyz,found_from,mol_to_atoms_map):
    """
    adds atoms (relaxed with the run's calculator, ex: an IRC endpoint) as a new optimized structure of configuration
    name of the PyntaConfiguration run in run_path, in Configurations/<name>/<k>/ (<k>.xyz, <k>_init.xyz and guess.json
    with start_xyz, "found_from" and mol_to_atoms_map, the configuration's Molecule onto atoms), whose vibrations still
    have to be computed; the caller holds the run's lock (run_path/.found_reactions.lock)
    returns the structure folder
    """
    cdir = os.path.join(run_path,"Configurations",name)
    used = [int(p) for p in os.listdir(cdir) if p.isdigit()]
    prefix = str(max(used)+1 if used else 0)
    d = os.path.join(cdir,prefix)
    os.makedirs(d,exist_ok=True)
    write(os.path.join(d,prefix+"_init.xyz"),atoms)
    write(os.path.join(d,prefix+".xyz"),atoms)
    write_json_atomic(os.path.join(d,"guess.json"),{"prefix": prefix, "init_xyz": os.path.join(d,prefix+"_init.xyz"),
        "start_xyz": start_xyz, "start_rank": None, "found_from": found_from,
        "mol_to_atoms_map": {str(m): int(a) for m,a in mol_to_atoms_map.items()}})
    return d

def register_atom_bond_lower_variants(run_path,ts_dir,ends):
    """
    adds the IRC endpoints of the transition state guess in ts_dir = run_path/TS<i>/<j> that are better relaxations of
    its target reactant or product configuration (run_atom_bond_ts_ircs info["lower_variant"], info["configuration"] 0
    for the reactant and 1 for the product; ends: list of (direction, endpoint)) as new optimized structures of that
    configuration (add_atom_bond_configuration_structure), so the configuration's lowest energy structure is used in
    postprocessing
    returns a registration for atom_bond_found_reaction_fireworks with "reaction" (TS<i>) and "new_structures"
    (configuration name and structure folder of each structure whose vibrations are needed)
    """
    import fcntl
    src_ts,src_guess = os.path.basename(os.path.dirname(os.path.normpath(ts_dir))),os.path.basename(os.path.normpath(ts_dir))
    new_structures = []
    with open(os.path.join(run_path,".found_reactions.lock"),"w") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with open(os.path.join(run_path,"configurations.json"),"r") as f:
            configurations = {c["name"]: c for c in json.load(f)}
        with open(os.path.join(run_path,"reactions.json"),"r") as f:
            source = [r for r in json.load(f) if "TS"+str(r["index"]) == src_ts][0]
        for direction,end in ends:
            if not end.info.get("lower_variant") or end.info.get("configuration") not in (0,1):
                continue
            name = source["reactant_configuration" if end.info["configuration"] == 0 else "product_configuration"]
            mol_to_atoms_map = get_atom_bond_mol_map(atom_bond_mol_from_adjacency_list(configurations[name]["adjlist"]),
                                                     atoms_to_atom_bond_mol(end))
            d = add_atom_bond_configuration_structure(run_path,name,end,os.path.join(ts_dir,"opt.xyz"),
                                                      src_ts+"/"+src_guess+" "+direction+" lower variant",mol_to_atoms_map)
            new_structures.append((name,d))
    return {"reaction": src_ts, "new_structures": new_structures}

def register_atom_bond_found_reaction(run_path,ts_dir,guess,forward,reverse,files,check=None):
    """
    adds the reaction between the IRC endpoints (forward, reverse: relaxed, with energies, in the transition state's atom
    order) of a transition state guess (in ts_dir = run_path/TS<i>/<j>, guess: its ts_guess.json) whose IRCs do not
    give its target reaction to the PyntaConfiguration run in run_path, so its barrier and rate coefficients are
    computed in postprocessing like those of the run's reactions:
    - an endpoint with the bonding of the guess's reactant or product structure (exactly, in the same atom order) uses
      that structure; any other endpoint becomes a new optimized structure (the endpoint itself, already relaxed with
      the run's calculator) of the configuration it is isomorphic to, or of a new configuration (config<n>, with the
      reference slabs and reference coefficients of the target reaction's reactant, which has the same atoms) added to
      configurations.json, in Configurations/<config>/<k>/ (<k>.xyz, <k>_init.xyz and guess.json with "found_from"),
      whose vibrations still have to be computed
    - the reaction goes from the endpoint that is the target reactant (or the endpoint that is not the target product);
      if a reaction found earlier connects the same configurations by an equivalent reaction (atom_bond_reactions_equivalent)
      this transition state becomes another guess of it, otherwise a new reaction (TS<n>, "found_TS<i>_<j>", with
      "found_from") is added to reactions.json
    - the guess folder TS<n>/<m> gets the files (files: dictionary of file name -> source path, ex: opt.xyz,
      vib.json_vib.json, vib.0.traj, irc_forward.traj, irc_reverse.traj, irc_forward_end.xyz, irc_reverse_end.xyz), an
      irc_validation.json validating the IRC endpoints against the found reaction (with "found_from" and the found
      reaction check, check) and an entry in TS<n>/info.json like those of AtomBondTSEstimate
    the run's files are updated under a lock (run_path/.found_reactions.lock), since IRCs finish in parallel
    returns a dictionary with "reaction" (TS<n>), "guess" (m), "new_reaction", "new_configurations" and
    "new_structures" (configuration name and structure folder of each structure whose vibrations are needed)
    """
    import fcntl
    src_ts,src_guess = os.path.basename(os.path.dirname(os.path.normpath(ts_dir))),os.path.basename(os.path.normpath(ts_dir))
    found_from = src_ts+"/"+src_guess
    identity = {i: i for i in range(len(forward))}
    with open(os.path.join(run_path,".found_reactions.lock"),"w") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with open(os.path.join(run_path,"configurations.json"),"r") as f:
            configurations = json.load(f)
        with open(os.path.join(run_path,"reactions.json"),"r") as f:
            reactions = json.load(f)
        source = [r for r in reactions if "TS"+str(r["index"]) == src_ts][0]
        target_r,target_p = read(guess["reactant_xyz"]),read(guess["product_xyz"])
        ends = [("forward",forward),("reverse",reverse)]
        if same_atom_bond_bonding(reverse,target_r) or same_atom_bond_bonding(forward,target_p):
            ends = ends[::-1]
        sides = []
        new_configurations,new_structures = [],[]
        for direction,end in ends:
            if same_atom_bond_bonding(end,target_r):
                sides.append({"configuration": source["reactant_configuration"], "xyz": guess["reactant_xyz"], "thermo_xyz": guess["reactant_xyz"]})
                continue
            if same_atom_bond_bonding(end,target_p):
                sides.append({"configuration": source["product_configuration"], "xyz": guess["product_xyz"], "thermo_xyz": guess["product_source_xyz"]})
                continue
            mol = atoms_to_atom_bond_mol(end)
            config = [c for c in configurations if atoms_match_atom_bond_mol(end,atom_bond_mol_from_adjacency_list(c["adjlist"]))]
            mol_to_atoms_map = {i:i for i in identity} #a new configuration's Molecule is this endpoint's, in its atom order
            if config:
                config = config[0]
                #an existing configuration's Molecule is in its own atom order: map it onto this endpoint's atoms
                mol_to_atoms_map = get_atom_bond_mol_map(atom_bond_mol_from_adjacency_list(config["adjlist"]),mol)
            else:
                for a in mol.atoms:
                    a.label = ""
                base = [c for c in configurations if c["name"] == source["reactant_configuration"]][0]
                config = {"name": "config"+str(len(configurations)), "adjlist": mol.to_adjacency_list(), "reactant_of": [], "product_of": [],
                          "reference_slabs": source["reference_slabs"], "found_from": found_from}
                for key in ["reference_coefficients","gas_reference_composition"]:
                    if key in base.keys():
                        config[key] = base[key]
                configurations.append(config)
                new_configurations.append(config["name"])
                os.makedirs(os.path.join(run_path,"Configurations",config["name"]),exist_ok=True)
                write_json_atomic(os.path.join(run_path,"Configurations",config["name"],"info.json"),config)
            d = add_atom_bond_configuration_structure(run_path,config["name"],end,os.path.join(ts_dir,"opt.xyz"),
                                                      found_from+" "+direction,mol_to_atoms_map)
            xyz = os.path.join(d,os.path.basename(d)+".xyz")
            new_structures.append((config["name"],d))
            sides.append({"configuration": config["name"], "xyz": xyz, "thermo_xyz": xyz})

        #another guess of an equivalent reaction found earlier between the same configurations, in its direction when the
        #structures allow it (a reactant must be in the transition state's atom order: its thermochemistry and validation
        #use the same structure)
        (_,R),(_,P) = ends
        existing = None
        for r in reactions:
            if "found_from" not in r.keys() or {r["reactant_configuration"],r["product_configuration"]} != {s["configuration"] for s in sides}:
                continue
            with open(os.path.join(run_path,"TS"+str(r["index"]),"info.json"),"r") as f:
                g0 = json.load(f)["guesses"][0]
            Re,Pe = read(g0["reactant_xyz"]),read(g0["product_xyz"])
            if r["reactant_configuration"] == sides[0]["configuration"] and atom_bond_reactions_equivalent(R,P,Re,Pe):
                existing = r
            elif r["reactant_configuration"] == sides[1]["configuration"] and sides[1]["xyz"] == sides[1]["thermo_xyz"] and \
                    atom_bond_reactions_equivalent(P,R,Re,Pe):
                existing = r
                sides,R,P = sides[::-1],P,R
            if existing is not None:
                break
        rmol,pmol = atoms_to_atom_bond_mol(R),atoms_to_atom_bond_mol(P)
        ts_mol = get_atom_bond_ts_mol(rmol,pmol,identity)
        if existing is None:
            index = max(r["index"] for r in reactions)+1
            lrmol,lpmol = label_atom_bond_reaction(rmol,pmol,identity)
            existing = {"index": index, "reaction": "found_"+src_ts+"_"+src_guess, "reactant": lrmol.to_adjacency_list(),
                        "product": lpmol.to_adjacency_list(), "reactant_configuration": sides[0]["configuration"],
                        "product_configuration": sides[1]["configuration"], "reference_slabs": source["reference_slabs"],
                        "found_from": found_from}
            reactions.append(existing)
            for c in configurations:
                if c["name"] == sides[0]["configuration"]:
                    c["reactant_of"] = c.get("reactant_of",[])+[index]
                if c["name"] == sides[1]["configuration"]:
                    c["product_of"] = c.get("product_of",[])+[index]
            new_reaction = True
            info = {"name": existing["reaction"], "index": index, "reactant": existing["reactant"], "product": existing["product"],
                    "reactant_configuration": sides[0]["configuration"], "product_configuration": sides[1]["configuration"],
                    "stretch_model": None, "found_from": found_from, "guesses": []}
        else:
            new_reaction = False
            with open(os.path.join(run_path,"TS"+str(existing["index"]),"info.json"),"r") as f:
                info = json.load(f)
        tdir = os.path.join(run_path,"TS"+str(existing["index"]))
        m = len(info["guesses"])
        gdir = os.path.join(tdir,str(m))
        os.makedirs(gdir,exist_ok=True)
        for name,src in files.items():
            if src and os.path.exists(src):
                shutil.copy(src,os.path.join(gdir,name))
        #the reaction's labeled Molecules onto these structures (R and P share the transition state's atom order): its own
        #Molecules are these structures', an equivalent reaction found earlier is matched through the transition state
        #Molecules, whose reaction bonds pin the reacting atoms
        er,ep = atom_bond_mol_from_adjacency_list(existing["reactant"]),atom_bond_mol_from_adjacency_list(existing["product"])
        lmap = get_atom_bond_label_maps(er,ep)[0]
        if new_reaction:
            reactant_map = {i:i for i in identity}
        else:
            ets,tsk = get_atom_bond_reaction_skeleton(get_atom_bond_ts_mol(er,ep,lmap)),get_atom_bond_reaction_skeleton(ts_mol)
            isos = ets.find_isomorphism(tsk,save_order=True)
            ei,ti = {a:i for i,a in enumerate(ets.atoms)},{a:i for i,a in enumerate(tsk.atoms)}
            reactant_map = {ei[a]:ti[b] for a,b in isos[0].items()} if isos else None
            if reactant_map is None:
                logging.warning("Could not map the reaction {} onto the structures of found guess {}".format(existing["reaction"],found_from))
        product_map = {pm:reactant_map[rm] for pm,rm in lmap.items()} if reactant_map is not None else None
        validation = validate_atom_bond_ts(forward,reverse,read(sides[0]["xyz"]),read(sides[1]["xyz"]))
        validation.update({"found_from": found_from, "found_reaction_check": check,
                           "irc_steps": {"forward": forward.info.get("irc_steps"), "reverse": reverse.info.get("irc_steps")}})
        write_json_atomic(os.path.join(gdir,"irc_validation.json"),validation)
        info["guesses"].append({"index": m, "reactant_xyz": sides[0]["xyz"], "product_xyz": sides[1]["xyz"],
                                "product_source_xyz": sides[1]["thermo_xyz"], "product_to_reactant_map": {str(i): i for i in identity},
                                "reactant_mol_to_atoms_map": {str(m): int(a) for m,a in reactant_map.items()} if reactant_map else None,
                                "product_mol_to_atoms_map": {str(m): int(a) for m,a in product_map.items()} if product_map else None,
                                "alignment": "irc",
                                "transition_state": ts_mol.to_adjacency_list(), "found_from": found_from})
        write_json_atomic(os.path.join(tdir,"info.json"),info)
        write_json_atomic(os.path.join(run_path,"configurations.json"),configurations)
        write_json_atomic(os.path.join(run_path,"reactions.json"),reactions)
    return {"reaction": "TS"+str(existing["index"]), "guess": m, "new_reaction": new_reaction, "new_configurations": new_configurations,
            "new_structures": new_structures}

def atom_bond_found_reaction_fireworks(registration,vib_obj_dict,vib_generator="vibrations_firework",postprocess_obj_dict=None):
    """
    fireworks completing a reaction found from IRC endpoints (register_atom_bond_found_reaction): the vibrations of each
    new structure (vib_generator with vib_obj_dict) and, if postprocess_obj_dict, postprocessing fireworks marking the
    structures' configurations and the found reaction complete once they are done
    """
    fws = []
    for name,d in registration["new_structures"]:
        prefix = os.path.basename(d)
        fws.append(globals()[vib_generator](**dict(vib_obj_dict,xyz=os.path.join(d,prefix+".xyz"),label="vib.json",
                                                   out_path=os.path.join(d,"vib.json"))))
    if postprocess_obj_dict:
        run_path = postprocess_obj_dict["run_path"]
        vibs = list(fws)
        for name in sorted({name for name,d in registration["new_structures"]}):
            fws.append(atom_bond_postprocessing_firework(os.path.join(run_path,"Configurations",name),parents=vibs,label=name,
                                                         **postprocess_obj_dict))
        fws.append(atom_bond_postprocessing_firework(os.path.join(run_path,registration["reaction"]),parents=vibs,
                                                     label=registration["reaction"],**postprocess_obj_dict))
    return fws

def get_mapping_timeouts(path):
    """the starting points whose mapping onto the configuration in path took longer than the time limit (path/mapping_timeouts.json)"""
    p = os.path.join(path,"mapping_timeouts.json")
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return []
    with open(p,"r") as f:
        return json.load(f)

def run_configuration_guess_search(path,name,kwargs,time_limit=None):
    """
    find_atom_bond_configuration_guesses(**kwargs) for configuration name in path, skipping the starting points recorded
    in path/mapping_timeouts.json, in its own process limited to time_limit seconds if given (graph matching can take
    effectively forever for some structures and runs in compiled code that signals cannot interrupt); on a timeout the
    start being mapped is added to path/mapping_timeouts.json, so later estimates and retries try the other starts, and
    CallTimeLimitError is raised
    """
    os.makedirs(path,exist_ok=True)
    kwargs = dict(kwargs,exclude=sorted(set(kwargs.get("exclude",())) | set(get_mapping_timeouts(path))))
    if not time_limit:
        return find_atom_bond_configuration_guesses(**kwargs)
    progress = os.path.join(path,"mapping_progress.txt")
    if os.path.exists(progress):
        os.remove(progress)
    try:
        out = call_with_time_limit(find_atom_bond_configuration_guesses,kwargs=dict(kwargs,progress_file=progress),time_limit=time_limit)
        if os.path.exists(progress):
            os.remove(progress)
        return out
    except CallTimeLimitError:
        start = open(progress).read().strip() if os.path.exists(progress) else None
        if start:
            timeouts = sorted(set(get_mapping_timeouts(path)) | {start}) #read before opening the file for writing, which empties it
            with open(os.path.join(path,"mapping_timeouts.json"),"w") as f:
                json.dump(timeouts,f)
        raise CallTimeLimitError("Mapping configuration {} onto starting point {} took longer than {} s, it is skipped from now on".format(
                                 name,start,time_limit))

@explicit_serialize
class AtomBondConfigurationEstimate(FiretaskBase):
    """
    generates 3D initial guesses for a configuration given as a 2D atom-bond Molecule (mol, an adjacency list) from the
    best starting points (rank_atom_bond_starting_points) among the structures in starting_points (xyz files, reference
    slab folders, configuration folders, Configurations folders or run folders, see get_atom_bond_starting_points,
    ex: the input slabs and the run's own Configurations folder), up to max_num_starting_points of them, with
    get_atom_bond_3D_initial_guess (guess_kwargs are passed to it), and if spawn_jobs optimizes each guess in this
    firework with its spring potentials (atom_bond_spring_firework, with guard rails, spring_obj_dict) and then freely
    (optimize_firework, opt_obj_dict), and keeps the symmetry unique optimized structures with the bonding of mol
    (failing if there are none), adding fireworks computing their vibrations (vibrations_firework, vib_obj_dict)
    nothing is generated if path already has an optimized structure with the bonding of mol
    guess k is in path/<k>: <k>_init.xyz, potentials.json, guess.json (starting point and its rank), spring_<k>.xyz,
    <k>.xyz (optimized) and vib.json_vib.json
    the structures keep the FixAtoms constraints of their starting points, opt_obj_dict and vib_obj_dict should use the
    "freeze fixed" constraint to keep them
    if reference_slabs (reference slab folders) are given, starting points whose guess does not have the frozen atoms
    and surface cell of one of the reference slabs (get_atom_bond_reference_problems) are skipped, so every optimized
    structure can be referenced in postprocessing
    the starting point search runs in its own process limited to mapping_time_limit seconds (see
    run_configuration_guess_search), a start it stops at is skipped by later attempts
    if retry (an AtomBondConfigurationRetry round) the starts already tried for this configuration are skipped and only a
    start ranking strictly better than the best one tried (on the composition difference, atoms added, fixed atoms
    changing bonds, atoms below the slab mid-plane changing bonds and number of bond changes) is used, without one the
    estimate finishes without guesses
    """
    required_params = ["mol","name","path","starting_points","spring_obj_dict","opt_obj_dict","vib_obj_dict"]
    optional_params = ["guess_kwargs","max_num_starting_points","spawn_jobs","postprocess_obj_dict","reference_slabs","vib_generator",
                       "mapping_time_limit","retry"]
    def run_task(self, fw_spec):
        name = self["name"]
        path = self["path"]
        mapping_time_limit = self["mapping_time_limit"] if "mapping_time_limit" in self.keys() else None
        guess_kwargs = self["guess_kwargs"] if "guess_kwargs" in self.keys() and self["guess_kwargs"] else dict()
        max_num_starting_points = self["max_num_starting_points"] if "max_num_starting_points" in self.keys() else 1
        spawn_jobs = self["spawn_jobs"] if "spawn_jobs" in self.keys() else False
        mol = atom_bond_mol_from_adjacency_list(self["mol"])

        os.makedirs(path,exist_ok=True)
        if len(get_atom_bond_configurations(path,mol)) > 0:
            logging.info("Configuration {} is already optimized".format(name))
            if "postprocess_obj_dict" in self.keys() and self["postprocess_obj_dict"]: #mark it complete and include it in the postprocessing
                return FWAction(additions=atom_bond_postprocessing_firework(path,label=name,**self["postprocess_obj_dict"]))
            return FWAction()

        reference_slab_dirs = self["reference_slabs"] if "reference_slabs" in self.keys() and self["reference_slabs"] else None
        retry = self["retry"] if "retry" in self.keys() else False
        search = {"mol_adjlist": self["mol"], "starting_points": self["starting_points"], "reference_slab_dirs": reference_slab_dirs,
                  "guess_kwargs": guess_kwargs, "max_num": max_num_starting_points}
        if retry: #only untried starts better than the best one tried
            tried = []
            for p in os.listdir(path):
                if os.path.exists(os.path.join(path,p,"guess.json")):
                    with open(os.path.join(path,p,"guess.json"),"r") as f:
                        tried.append(json.load(f))
            search["exclude"] = sorted({g["start_xyz"] for g in tried})
            search["max_rank"] = min([tuple(g["start_rank"][:5]) for g in tried if g.get("start_rank")],default=None) #not IRC endpoints
        found,skipped = run_configuration_guess_search(path,name,search,mapping_time_limit)
        for start_xyz,problem in skipped:
            logging.warning("Skipping starting point {} for configuration {}: {}".format(start_xyz,name,problem))
        used = [int(p) for p in os.listdir(path) if p.isdigit()]
        k = max(used)+1 if used else 0
        guesses = []
        for rank,start_xyz,atoms,potentials,mol_to_atoms_map in found:
            prefix = str(k)
            d = os.path.join(path,prefix)
            os.makedirs(d,exist_ok=True)
            xyz = os.path.join(d,prefix+"_init.xyz")
            write(xyz,atoms)
            with open(os.path.join(d,"potentials.json"),"w") as f:
                json.dump(potentials,f)
            missing,extra = get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map)
            guess = {"prefix": prefix, "init_xyz": xyz, "start_xyz": start_xyz, "start_rank": [float(x) for x in rank],
                     "initial_guess_mismatches": len(missing)+len(extra), "mol_to_atoms_map": {str(m):int(a) for m,a in mol_to_atoms_map.items()}}
            with open(os.path.join(d,"guess.json"),"w") as f:
                json.dump(guess,f)
            guesses.append(guess)
            k += 1
        if len(guesses) == 0:
            if retry:
                logging.info("No starting point better than those already tried for configuration {}".format(name))
                return FWAction(stored_data={"retry": "no starting point better than those already tried"})
            raise ValueError("Could not generate an initial guess for configuration {} from any starting point{}".format(name,
                             " with the frozen atoms of its reference slabs" if reference_slab_dirs else ""))

        if spawn_jobs:
            #the spring and free optimizations run in this firework (run_fireworks_in_process), one guess after another
            xyzs = []
            for g in guesses:
                prefix = g["prefix"]
                d = os.path.dirname(g["init_xyz"])
                fwspring = atom_bond_spring_firework(g["init_xyz"],label="spring_"+prefix,guard_rails=True,ignore_errors=True,
                                                     **self["spring_obj_dict"])
                fwopt = optimize_firework(os.path.join(d,"spring_"+prefix+".xyz"),label=prefix,ignore_errors=True,**self["opt_obj_dict"])
                run_fireworks_in_process([fwspring,fwopt])
                xyzs.append(os.path.join(d,prefix+".xyz"))
            #the collect keeping the symmetry unique optimized structures with the bonding of mol (raising if there are none)
            #runs here too, its vibrations are added rather than detoured so children of this firework do not wait on them
            vib_generator = self["vib_generator"] if "vib_generator" in self.keys() and self["vib_generator"] else "vibrations_firework"
            ctask = MolecularCollect({"xyzs": xyzs, "check_symm": True, "fw_generators": [vib_generator],
                "fw_generator_dicts": [self["vib_obj_dict"]], "out_names": ["vib.json"], "future_check_symms": [], "label": name,
                "repeats": None, "detour": False, "atom_bond_mol": self["mol"],
                "postprocess_obj_dict": self["postprocess_obj_dict"] if "postprocess_obj_dict" in self.keys() else None})
            return ctask.run_task(fw_spec)
        else:
            return FWAction()

@explicit_serialize
class AtomBondTSEstimate(FiretaskBase):
    """
    generates transition state guesses for an atom-bond reaction (rxn: labeled "reactant" and "product" adjacency lists,
    "index", "reaction" name) between the optimized structures of its reactant and product configurations (in
    reactant_path and product_path): for each pair the product structure is moved onto the reactant structure's frame
    by a symmetry operation of the slab, at the place the reaction's labels put it relative to the reactant
    (get_atom_bond_aligned_product), so the aligned product is in reactant atom order, and a harmonically forced guess is
    built with get_atom_bond_ts_guess (ts_guess_kwargs are passed to it) using the bond stretch factor SIDT
    (stretch_model "sidt", stretch_tree_file, min_stretch_factor, see SIDTBondStretch) or HeuristicBondStretch
    ("heuristic"), pairs are used in order of increasing total displacement up to max_num_ts_guesses
    if spawn_jobs runs in this firework the spring optimization of each guess (atom_bond_spring_firework,
    spring_obj_dict) and the saddle point optimization of each symmetry unique result (optimize_firework, opt_obj_dict),
    and then spawns vibrations (vibrations_firework, vib_obj_dict) and then validated IRCs started from their Hessian
    (atom_bond_vib_irc_fireworks, irc_obj_dict) on each symmetry unique saddle point (failing if there are none)
    if defer_missing and the reactant or product configuration has no optimized structure, the estimate finishes without
    doing anything (rather than fizzling) so an AtomBondConfigurationRetry can add it again after retrying the configuration
    guess j is in ts_path/<j>: init.xyz, potentials.json, product.xyz (the aligned product), ts_guess.json (reactant and
    product structures, mapping, reacting bonds and 2D transition state), spring.xyz, opt.xyz, vib.json_vib.json,
    irc_forward.traj, irc_reverse.traj, irc_forward_end.xyz, irc_reverse_end.xyz and irc_validation.json,
    ts_path/info.json describes the reaction and guesses
    """
    required_params = ["rxn","ts_path","reactant_path","product_path","spring_obj_dict","opt_obj_dict","vib_obj_dict","irc_obj_dict"]
    optional_params = ["stretch_model","stretch_tree_file","min_stretch_factor","ts_guess_kwargs","max_num_ts_guesses","spawn_jobs",
                       "defer_missing","postprocess_obj_dict","vib_generator"]
    def run_task(self, fw_spec):
        rxn = self["rxn"]
        ts_path = self["ts_path"]
        defer_missing = self["defer_missing"] if "defer_missing" in self.keys() else False
        stretch_model = self["stretch_model"] if "stretch_model" in self.keys() else "sidt"
        stretch_tree_file = self["stretch_tree_file"] if "stretch_tree_file" in self.keys() else None
        min_stretch_factor = self["min_stretch_factor"] if "min_stretch_factor" in self.keys() else 0.9
        ts_guess_kwargs = self["ts_guess_kwargs"] if "ts_guess_kwargs" in self.keys() and self["ts_guess_kwargs"] else dict()
        max_num_ts_guesses = self["max_num_ts_guesses"] if "max_num_ts_guesses" in self.keys() else None
        spawn_jobs = self["spawn_jobs"] if "spawn_jobs" in self.keys() else False
        label = "TS"+str(rxn["index"])+"_"+str(rxn["reaction"])

        reactant_mol = atom_bond_mol_from_adjacency_list(rxn["reactant"])
        product_mol = atom_bond_mol_from_adjacency_list(rxn["product"])
        #each side's optimized structures with the tracked mapping of the reaction Molecule's atoms onto them: the reaction
        #Molecule -> its configuration's Molecule (from generate_configurations) -> the structure (from the configuration guess)
        reactants,products = [get_atom_bond_reaction_configuration_structures(self[side+"_path"],mol,rxn.get(side+"_configuration_map"))
                              for side,mol in (("reactant",reactant_mol),("product",product_mol))]
        if len(reactants) == 0 or len(products) == 0:
            msg = "Missing optimized reactant or product configurations for reaction {}: {} reactant, {} product".format(
                label,len(reactants),len(products))
            if defer_missing: #an AtomBondConfigurationRetry adds this estimate again if the missing configuration is retried
                logging.warning(msg+", deferring")
                return FWAction(stored_data={"deferred": True,"reason": msg})
            raise ValueError(msg)

        if stretch_model == "heuristic":
            model = HeuristicBondStretch()
        elif stretch_model == "sidt":
            model = SIDTBondStretch(load_atom_bond_stretch_sidt(stretch_tree_file),min_factor=min_stretch_factor)
        else:
            raise ValueError("Unknown stretch model: {}".format(stretch_model))

        pairs = []
        for rprefix,(rxyz,reactant,rmap) in reactants.items():
            for pprefix,(pxyz,product,pmap) in products.items():
                #the product placed through the tracked mappings; only if they are missing or give no slab symmetry operation
                #is a correspondence searched for (get_atom_bond_aligned_product), which is recorded
                try:
                    tracked = get_atom_bond_tracked_aligned_product(reactant,product,reactant_mol,product_mol,rmap,pmap) \
                        if rmap is not None and pmap is not None else None
                    if tracked is not None:
                        (aligned,product_map),reactant_map,alignment = tracked,rmap,"tracked"
                    else:
                        searched = get_atom_bond_aligned_product(reactant,product,reactant_mol,product_mol,return_maps=True)
                        aligned,reactant_map,product_map = searched if searched is not None else (None,None,None)
                        alignment = "searched"
                        if aligned is not None:
                            logging.warning("Product {} placed on reactant {} for reaction {} by a searched correspondence: the tracked "
                                            "mappings {}".format(pxyz,rxyz,label,"are missing" if rmap is None or pmap is None else
                                            "give no slab symmetry operation"))
                except Exception as e:
                    logging.warning("Could not align product {} onto reactant {} for reaction {}: {}".format(pxyz,rxyz,label,e))
                    continue
                if aligned is None:
                    logging.warning("No symmetry operation moves product {} onto reactant {} for reaction {}".format(pxyz,rxyz,label))
                    continue
                displacement = float(np.linalg.norm(get_mic_vectors(reactant,np.zeros(3),aligned.positions-reactant.positions),axis=1).sum())
                pairs.append((displacement,rxyz,pxyz,reactant,aligned,reactant_map,product_map,alignment))
        pairs.sort(key=lambda x: x[0])
        if max_num_ts_guesses:
            pairs = pairs[:max_num_ts_guesses]
        if len(pairs) == 0:
            raise ValueError("No optimized product could be aligned with an optimized reactant for reaction {}".format(label))

        guesses = []
        xyzs = []
        for j,(displacement,rxyz,pxyz,reactant,product,reactant_map,product_map,alignment) in enumerate(pairs):
            product_to_reactant_map = {i:i for i in range(len(product))} #aligned products are in reactant atom order
            atoms,potentials,ts_mol,reacting_bonds = get_atom_bond_ts_guess(reactant,product,product_to_reactant_map,
                                                                            stretch_model=model,**ts_guess_kwargs)
            d = os.path.join(ts_path,str(j))
            os.makedirs(d,exist_ok=True)
            xyz = os.path.join(d,"init.xyz")
            write(xyz,atoms)
            write(os.path.join(d,"product.xyz"),product)
            with open(os.path.join(d,"potentials.json"),"w") as f:
                json.dump(potentials,f)
            guess = {"index": j, "reactant_xyz": rxyz, "product_xyz": os.path.join(d,"product.xyz"), "product_source_xyz": pxyz,
                     "product_to_reactant_map": {str(p):int(r) for p,r in product_to_reactant_map.items()},
                     "reactant_mol_to_atoms_map": {str(m):int(a) for m,a in reactant_map.items()},
                     "product_mol_to_atoms_map": {str(m):int(a) for m,a in product_map.items()},"alignment": alignment,
                     "displacement": displacement, "reacting_bonds": reacting_bonds, "transition_state": ts_mol.to_adjacency_list()}
            with open(os.path.join(d,"ts_guess.json"),"w") as f:
                json.dump(guess,f)
            guesses.append(guess)
            xyzs.append(xyz)

        with open(os.path.join(ts_path,"info.json"),"w") as f:
            json.dump({"name": rxn["reaction"], "index": rxn["index"], "reactant": rxn["reactant"], "product": rxn["product"],
                       "reactant_configuration": os.path.basename(os.path.normpath(self["reactant_path"])),
                       "product_configuration": os.path.basename(os.path.normpath(self["product_path"])),
                       "stretch_model": stretch_model, "guesses": guesses},f)

        if spawn_jobs:
            #the spring optimizations and, on the symmetry unique results, the saddle point optimizations run in this firework
            #(run_fireworks_in_process)
            spring_xyzs = [os.path.join(os.path.dirname(xyz),"spring.xyz") for xyz in xyzs]
            run_fireworks_in_process([atom_bond_spring_firework(**dict(self["spring_obj_dict"],xyz=xyz,out_path=out,label="spring.xyz",
                                      ignore_errors=True)) for xyz,out in zip(xyzs,spring_xyzs)])
            spring_xyzs = [xyz for xyz in spring_xyzs if os.path.exists(xyz)]
            if len(spring_xyzs) == 0:
                raise ValueError("No spring optimized transition state guesses for reaction {}".format(label))
            opt_xyzs = [os.path.join(os.path.dirname(xyz),"opt.xyz") for xyz in get_unique_sym(spring_xyzs)]
            run_fireworks_in_process([optimize_firework(**dict(self["opt_obj_dict"],xyz=os.path.join(os.path.dirname(out),"spring.xyz"),
                                      out_path=out,label="opt.xyz",ignore_errors=True)) for out in opt_xyzs])
            #the collect keeping the symmetry unique saddle points (raising if there are none) runs here too, the vibrations and
            #then IRCs (started from the vibrational Hessian) of each are detoured so children of this firework wait on them
            vib_generator = self["vib_generator"] if "vib_generator" in self.keys() and self["vib_generator"] else "vibrations_firework"
            ctask = MolecularCollect({"xyzs": opt_xyzs, "check_symm": True, "fw_generators": [["atom_bond_vib_irc_fireworks"]],
                "fw_generator_dicts": [[{"vib_obj_dict": self["vib_obj_dict"], "irc_obj_dict": self["irc_obj_dict"],
                                         "vib_generator": vib_generator}]], "out_names": [["irc"]],
                "future_check_symms": [], "label": label, "repeats": None,
                "postprocess_obj_dict": self["postprocess_obj_dict"] if "postprocess_obj_dict" in self.keys() else None})
            return ctask.run_task(fw_spec)
        else:
            return FWAction()


def atom_bond_postprocessing_firework(path,run_path,metal="",facet="",parents=[],label="",priority=10):
    """
    firework marking the configuration, transition state or reference in path as complete (complete.sgnl) and then
    postprocessing everything marked complete in the PyntaConfiguration run in run_path (postprocess_configurations),
    writing its thermochemistry and kinetics libraries and postprocessing.json
    """
    t1 = AtomBondPostprocessingTask({"path": path, "run_path": run_path, "metal": metal, "facet": facet})
    return Firework([t1],parents=parents,name=label+"_postprocessing",spec={"_allow_fizzled_parents": True,"_priority": priority})

@explicit_serialize
class AtomBondPostprocessingTask(FiretaskBase):
    required_params = ["path","run_path"]
    optional_params = ["metal","facet"]
    def run_task(self, fw_spec):
        metal = self["metal"] if "metal" in self.keys() else ""
        facet = self["facet"] if "facet" in self.keys() else ""
        open(os.path.join(self["path"],"complete.sgnl"),'a').close()
        time.sleep(1) #wait one second, in case of any synchronization issues
        spc_dict,ts_dict,spc_dict_thermo,summary = postprocess_configurations(self["run_path"],check_finished=True,metal=metal,facet=facet)
        write_atom_bond_postprocessing(self["run_path"],spc_dict,spc_dict_thermo,ts_dict,summary,metal=metal,facet=facet)
        return FWAction(stored_data={"configurations": list(spc_dict.keys()), "reactions": list(ts_dict.keys())})

def atom_bond_reference_slab_fireworks(slab_dir,software,software_kwargs,opt_method="BFGS",fmaxopt=0.05,opt_steps=500,fmaxhard=0.0,socket=False,
                                       postprocess_obj_dict=None,vib_generator="vibrations_firework",vib_kwargs=None):
    """
    fireworks completing a reference slab folder (slab_dir) for a PyntaConfiguration run: the slab (slab.xyz, or
    slab_init.xyz if slab.xyz has no energy yet) is optimized to slab.xyz if needed and its vibrations are computed
    for every free atom ("freeze fixed") to vib.json_vib.json if needed, followed by a postprocessing firework
    (postprocess_obj_dict) if given; steps whose outputs already exist are skipped
    the vibrations use the firework generator named vib_generator (vibrations_firework or colored_vibrations_firework,
    with vib_kwargs, ex: its cutoff), which should be the configurations' so the vibrations are consistent
    slab_dir/info.json records the software, software_kwargs and vibration method, a warning is logged if they differ
    from earlier ones
    returns the list of fireworks (empty if nothing is needed, then the folder is marked complete) and the optimization
    firework (None if the slab is already optimized), which the configuration guesses wait for
    """
    vib_kwargs = vib_kwargs if vib_kwargs else dict()
    settings = {"software": software, "software_kwargs": software_kwargs, "vibrations": dict(vib_kwargs,generator=vib_generator)}
    info_path = os.path.join(slab_dir,"info.json")
    if os.path.exists(info_path):
        with open(info_path,"r") as f:
            info = json.load(f)
        for key,val in settings.items():
            if key in info.keys() and info[key] != val:
                logging.warning("the reference slab in {} was computed with {} {}, not {}".format(slab_dir,key,info[key],val))
    else:
        with open(info_path,"w") as f:
            json.dump(settings,f)
    slab_path = os.path.join(slab_dir,"slab.xyz")
    optimized = False
    if os.path.exists(slab_path):
        try:
            read(slab_path).get_potential_energy()
            optimized = True
        except Exception:
            pass
    fws = []
    fwopt = None
    if not optimized:
        init_path = os.path.join(slab_dir,"slab_init.xyz")
        if not os.path.exists(init_path):
            shutil.copy(slab_path,init_path)
        fwopt = optimize_firework(init_path,software,"slab",opt_method=opt_method,socket=socket,software_kwargs=software_kwargs,
                                  run_kwargs={"fmax": fmaxopt, "steps": opt_steps},constraints=["freeze fixed"],out_path=slab_path,priority=20,
                                  fmaxhard=fmaxhard)
        fws.append(fwopt)
    if not optimized or not os.path.exists(os.path.join(slab_dir,"vib.json_vib.json")):
        fw = globals()[vib_generator](slab_path,software,"vib.json",software_kwargs=software_kwargs,parents=fws[:1],
                                      constraints=["freeze fixed"],socket=socket,**vib_kwargs)
        fw.spec["_priority"] = 20
        fws.append(fw)
    if len(fws) == 0:
        open(os.path.join(slab_dir,"complete.sgnl"),'a').close()
    elif postprocess_obj_dict:
        fws.append(atom_bond_postprocessing_firework(slab_dir,parents=[fws[-1]],label=os.path.basename(os.path.normpath(slab_dir)),
                                                     **postprocess_obj_dict))
    return fws,fwopt

def atom_bond_gas_reference_fireworks(gas_path,elements,software,software_kwargs,pbc=(True,True,True),opt_method="BFGS",fmaxopt=0.05,fmaxhard=0.0,
                                      opt_steps=500,socket=False,postprocess_obj_dict=None):
    """
    fireworks computing the gas phase reference species (CH4, H2O, H2 and NH3) for the elements in elements (H2 is
    included whenever any are needed, every reference involves it) in Pynta's species folder layout gas_path/<name>/0 (see
    get_reference_energies): the molecule from ase.build.molecule centered in 10 A of vacuum (periodic in pbc) is
    optimized to 0.xyz and its vibrations computed to vib.json_vib.json, followed by a postprocessing firework
    (postprocess_obj_dict) if given; species already computed are skipped and marked complete
    """
    fws = []
    for e in sorted(set(elements) | {"H"} if elements else set()):
        name = atom_bond_gas_reference_names[e]
        d = os.path.join(gas_path,name,"0")
        os.makedirs(d,exist_ok=True)
        if os.path.exists(os.path.join(d,"0.xyz")) and os.path.exists(os.path.join(d,"vib.json_vib.json")):
            open(os.path.join(gas_path,name,"complete.sgnl"),'a').close()
            continue
        init_path = os.path.join(d,"0_init.xyz")
        if not os.path.exists(init_path):
            atoms = ase.build.molecule(atom_bond_gas_reference_molecules[e])
            atoms.center(vacuum=10.0)
            atoms.pbc = pbc
            write(init_path,atoms)
        fwopt = optimize_firework(init_path,software,"0",opt_method=opt_method,socket=socket,software_kwargs=software_kwargs,
                                  run_kwargs={"fmax": fmaxopt, "steps": opt_steps},priority=20,fmaxhard=fmaxhard)
        fwvib = vibrations_firework(os.path.join(d,"0.xyz"),software,"vib.json",software_kwargs=software_kwargs,parents=[fwopt],socket=socket)
        fwvib.spec["_priority"] = 20
        fws.extend([fwopt,fwvib])
        if postprocess_obj_dict:
            fws.append(atom_bond_postprocessing_firework(os.path.join(gas_path,name),parents=[fwvib],label=name,**postprocess_obj_dict))
    return fws

@explicit_serialize
class AtomBondConfigurationRetry(FiretaskBase):
    """
    retries configurations that failed (no optimized structure with their bonding) once every configuration
    optimization has finished, in case a better starting point than any already tried is now available (ex: another
    configuration that optimized)
    Each failed configuration in configurations (dictionaries with the "name", "adjlist" and optionally "reference_slabs"
    of each configuration, in configurations_path/<name>) gets an AtomBondConfigurationEstimate in retry mode
    (estimate_obj_dict: its other parameters, starting_points: where it looks for starting points, ex: the input slabs and
    the run's Configurations folder), which searches for an untried starting point ranking strictly better than the best
    one tried, with the mapping time limit, and finishes without guesses if there is none; the searches run in parallel in
    their own fireworks. The transition state estimates in ts_estimates (dictionaries with the "reactant_configuration",
    "product_configuration" and AtomBondTSEstimate parameters "task") of reactions involving a failed configuration are
    added again after them and another retry follows them, up to max_retry_rounds rounds (retry_round is this round)
    """
    required_params = ["configurations","configurations_path","starting_points","estimate_obj_dict","ts_estimates","max_retry_rounds"]
    optional_params = ["retry_round"]
    def run_task(self, fw_spec):
        configurations_path = self["configurations_path"]
        retry_round = self["retry_round"] if "retry_round" in self.keys() else 0
        failed = []
        for c in self["configurations"]:
            mol = atom_bond_mol_from_adjacency_list(c["adjlist"])
            if len(get_atom_bond_configurations(os.path.join(configurations_path,c["name"]),mol)) == 0:
                failed.append((c,mol))
        if len(failed) == 0 or retry_round >= self["max_retry_rounds"]:
            return FWAction(stored_data={"failed": [c["name"] for c,mol in failed]})

        #each failed configuration gets an estimate in retry mode, which does its own time limited search for a starting point
        #better than those already tried, so the searches run in parallel in their own fireworks
        estimate_fws = dict()
        for c,mol in failed:
            d = dict(self["estimate_obj_dict"],mol=c["adjlist"],name=c["name"],path=os.path.join(configurations_path,c["name"]),
                     starting_points=self["starting_points"],max_num_starting_points=1,spawn_jobs=True,reference_slabs=c.get("reference_slabs"),
                     retry=True)
            estimate_fws[c["name"]] = Firework([AtomBondConfigurationEstimate(d)],name="Configretry"+c["name"]+"_"+str(retry_round),
                                               spec={"_priority": 10})
        retried = sorted(estimate_fws.keys())

        fws = list(estimate_fws.values())
        for ts in self["ts_estimates"]:
            parents = [estimate_fws[n] for n in {ts["reactant_configuration"],ts["product_configuration"]} if n in estimate_fws]
            if parents:
                fws.append(Firework([AtomBondTSEstimate(ts["task"])],parents=parents,
                                    name="TS"+str(ts["task"]["rxn"]["index"])+"est_retry"+str(retry_round),
                                    spec={"_allow_fizzled_parents": True,"_priority": 10}))
        task = AtomBondConfigurationRetry({key: self[key] for key in self.required_params})
        task["retry_round"] = retry_round+1
        fws.append(Firework([task],parents=list(estimate_fws.values()),name="Configretry"+str(retry_round+1),
                            spec={"_allow_fizzled_parents": True,"_priority": 10}))
        return FWAction(additions=Workflow(fws,name="Configretry"+str(retry_round)),
                        stored_data={"failed": [c["name"] for c,mol in failed], "retried": retried})


class StructureError(Exception): pass
class TimeLimitError(Exception): pass

@contextmanager
def limit_time(t): #seconds
    def signal_handler(signum, frame):
        raise TimeLimitError
    signal.signal(signal.SIGALRM, signal_handler)
    signal.alarm(int(t))
    try:
        yield
    finally:
        signal.alarm(0)

def index_site_bond_potential_lists_by_site_distances(site_bond_potential_lists):
    if len(site_bond_potential_lists[0]) == 1: #if only one site can't do this analysis
        return np.array(list(range(len(site_bond_potential_lists))))

    max_dists = np.array([get_max_site_dist(L) for L in site_bond_potential_lists])
    return np.argsort(max_dists)

def get_max_site_dist(site_bond_potential):
    vecs = [np.array(d["site_pos"]) for d in site_bond_potential]
    max_dist = 0
    for i in range(len(vecs)):
        for j in range(i):
            if i == j:
                continue
            else:
                v = np.linalg.norm(vecs[i]-vecs[j])
                if v > max_dist:
                    max_dist = v
    return max_dist

def get_task_index(task_dict,task_list):
    """
    get the index of a task in the task list
    """
    for i,d in enumerate(task_list):
        if d['_fw_name'] == task_dict['_fw_name']:
            return i
    else:
        raise IndexError

def restart_opt_firework(task,task_list):
    """
    generate a firework to restart an optimization firework from the trajectory
    file based on the optimization task and the full task list
    """
    traj_file = task["label"]+".traj"
    shutil.copy(traj_file,os.path.join(os.path.split(task["xyz"])[0],traj_file))
    d = deepcopy(task.as_dict())
    d["xyz"] = os.path.join(os.path.split(task["xyz"])[0],traj_file)
    new_task = reconstruct_task(d,orig_task=task)
    return reconstruct_firework(new_task,task,task_list,full=True)

def reconstruct_task(task_dict,orig_task=None):
    """
    regenerate a task based on the task_dict
    """
    name = task_dict["_fw_name"]
    if orig_task:
        fcn = orig_task.__class__
    else:
        fcn = globals()[name]
    d = copy.deepcopy(task_dict)
    return fcn(d)

def reconstruct_firework(new_task,old_task,task_list,full=True):
    """
    reconstruct a firework replacing an old_task with new_task based on the task list
    full indicates whether all of the tasks should be included or just those starting
    from the replaced task
    """
    task_index = get_task_index(old_task.as_dict(),task_list)
    tasks = []
    for i,d in enumerate(task_list):
        if i == task_index:
            tasks.append(new_task)
        elif full or i > task_index:
            tasks.append(reconstruct_task(d))
    return Firework(tasks)

def get_fizzled_fws(lpad):
    return [lpad.get_fw_by_id(i) for i in lpad.get_fw_ids_in_wfs() if lpad.get_fw_by_id(i).state == "FIZZLED"]

def get_completed_fws(lpad):
    return [lpad.get_fw_by_id(i) for i in lpad.get_fw_ids_in_wfs() if lpad.get_fw_by_id(i).state == "COMPLETED"]

def get_fw_traceback_task(fizzfw):
    """
    get the traceback and task errored on for the fizzled firework
    """
    trace = fizzfw.to_dict()["launches"][0]["action"]["stored_data"]["_exception"]["_stacktrace"]
    task_dict = fizzfw.to_dict()["launches"][0]["action"]["stored_data"]["_task"]
    task_list = fizzfw.to_dict()["spec"]["_tasks"]
    task_index = get_task_index(task_dict,task_list)
    task = fizzfw.tasks[task_index]
    return trace,task

def debug_fizzled(fw,trace,task):
    """
    generate a new firework to replace the fizzled firework
    """
    launch_dir = fw.as_dict()["launches"][0]["launch_dir"]
    if issubclass(type(task),OptimizationTask):
        if "ValueError" in trace:
            path = os.path.split(task["xyz"])[0]
            shutil.copy(os.path.join(launch_dir, task["label"]+".traj"),path)
            task_dict = task.as_dict()
            task_dict["xyz"] = os.path.join(path, task["label"]+".traj")
            new_task = reconstruct_task(task_dict,orig_task=task)
            return reconstruct_firework(new_task,task,fw.as_dict()["spec"]["_tasks"])
    else:
        raise ValueError

def restart_wf(lpad,queue):
    """
    lpad is a LaunchPad object
    queue is a boolean indicating if running in a queue or not
    """
    if queue:
        fworker = FWorker.from_file(fireworks.fw_config.FWORKER_LOC)
        qadapter = load_object_from_file(fireworks.fw_config.QUEUEADAPTER_LOC)

    fw_ids = lpad.get_fw_ids()

    wf = lpad.get_wf_by_fw_id(fw_ids[0]) #assumes only one workflow...should fix

    fizzmap = dict()
    fws = [lpad.get_fw_by_id(i) for i in fw_ids]

    for fw in fws:
        fw.parents = []

    for i,fw in enumerate(fws):
        for fw2 in fws:
            if fw2.fw_id in wf.links[fw.fw_id]:
                fw2.parents.append(fw)

    completed_fws = [lpad.get_fw_by_id(idnum) for idnum in fw_ids if lpad.get_fw_by_id(idnum).state == "COMPLETED"]
    complete_inds = [i for i,idnum in enumerate(fw_ids) if lpad.get_fw_by_id(idnum).state == "COMPLETED"]

    fizzfws = [lpad.get_fw_by_id(idnum) for idnum in fw_ids if lpad.get_fw_by_id(idnum).state == "FIZZLED"]

    for fizzfw in fizzfws:
        fw_id = fizzfw.fw_id
        trace,task = get_fw_traceback_task(fizzfw)
        new_fw = debug_fizzled(fizzfw,trace,task)
        fizzmap[fw_ids.index(fw_id)] = new_fw

    for i in fizzmap.keys():
        fw_old = fws[i]
        fw_new = fizzmap[i]
        for fw in fws:
            if fw_old in fw.parents:
                fw.parents.remove(fw_old)
                fw.parents.append(fw_new)
        fws[i] = fw_new

    for ind in sorted(complete_inds)[::-1]:
        fws.pop(ind)

    wf = Workflow(fws, name="restart")
    lpad.reset('', require_password=False)
    lpad.add_wf(wf)

    if queue:
        rapidfirequeue(lpad,fworker,qadapter)
    else:
        rapidfire(lpad)
