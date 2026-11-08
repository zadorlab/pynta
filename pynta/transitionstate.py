from molecule.molecule import Molecule, Bond
import yaml
import json
from ase.io import read, write
from ase import Atoms, units
import numpy as np
import os
from pynta.utils import get_unique_sym, get_unique_sym_structs, sites_match
from pynta.geometricanalysis import *
import itertools
from pynta.mol import *
from copy import deepcopy
from pysidt.sidt import *
import pynta.models
import logging

def get_unique_optimized_adsorbates(rxn,adsorbates_path,mol_dict,gratom_to_molecule_surface_atom_maps,sites,nslab):
    """
    load the adsorbates associated with the reaction and find the unique optimized
    adsorbate structures for each species
    returns a dictionary mapping each adsorbate name to a list of ase.Atoms objects
    """
    adsorbates = dict()

    for name in rxn["reactant_names"]+rxn["product_names"]:
        prefixes = os.listdir(os.path.join(adsorbates_path,name))
        ase_to_mol_surface_atom_map = gratom_to_molecule_surface_atom_maps[name]
        geoms = []
        for prefix in prefixes:
            path = os.path.join(adsorbates_path,name,prefix,prefix+".xyz")
            if os.path.exists(path):
                geoms.append(path)
        xyzs = get_unique_sym(geoms)
        adsorbates[name] = []
        for xyz in xyzs:
            geo = read(xyz)
            occ = get_occupied_sites(geo,sites,nslab)
            required_surface_inds = set([ind+nslab for ind in ase_to_mol_surface_atom_map.keys()])
            found_surface_inds = set([site["bonding_index"] for site in occ])
            if len(occ) >= len(mol_dict[name].get_adatoms()) and required_surface_inds.issubset(found_surface_inds):
                adsorbates[name].append(geo)

    return adsorbates

def determine_TS_construction(reactant_names,reactant_mols,product_names,product_mols):
    """
    determine the direction to generate the TS guess in and the order in which the
    reactants will be placed on the surface
    returns forward a boolean indicating if the reaction should be estimated in the forward (True)
    or reverse (False) direction and ordered_reacting_species which is a list of species in the order
    they should be placed on the surface
    """
    forward = None
    rnum_surf_sites = [len(mol.get_surface_sites()) for i,mol in enumerate(reactant_mols)]
    pnum_surf_sites = [len(mol.get_surface_sites()) for i,mol in enumerate(product_mols)]

    rnum_vdW_species = len([i for i,mol in enumerate(reactant_mols) if any(bd.is_van_der_waals() for bd in mol.get_all_edges())])
    pnum_vdW_species = len([i for i,mol in enumerate(product_mols) if any(bd.is_van_der_waals() for bd in mol.get_all_edges())])
    
    rnummultidentate = len([i for i in rnum_surf_sites if i>1])
    pnummultidentate = len([i for i in pnum_surf_sites if i>1])

    rnumgas = len([i for i in rnum_surf_sites if i==0])
    pnumgas = len([i for i in pnum_surf_sites if i==0])

    #avoid directions starting with multiple multidentate species
    if rnummultidentate >= 2 and pnummultidentate >= 2:
        raise ValueError("Cannot handle multiple bidentates on both sides of reaction")
    elif rnummultidentate >= 2:
        forward = False
    elif pnummultidentate >= 2:
        forward = True

    #prefer directions with fewer species with vdW bonds
    if forward is None:
        if rnum_vdW_species > pnum_vdW_species:
            forward = False
        elif pnum_vdW_species > rnum_vdW_species:
            forward = True
    
    #prefer directions with multidentate species, this reduces the time and cost of finding TS guesses
    if forward is None:
        if rnummultidentate == 1 and pnummultidentate == 0:
            forward = True
        elif pnummultidentate == 1 and rnummultidentate == 0:
            forward = False

    #prefer directions with fewer gas phase species
    if forward is None:
        if rnumgas > pnumgas:
            forward = False
        elif pnumgas > rnumgas:
            forward = True

    #prefer directions with fewer species
    if forward is None:
        if len(reactant_mols) > len(product_mols):
            forward = False
        elif len(reactant_mols) < len(product_mols):
            forward = True

    if forward is None:
        forward = True

    ordered_reacting_species = []
    if forward:
        inds_to_order = list(range(len(reactant_names)))
        while len(ordered_reacting_species) < len(reactant_names):
            bidentateinds = [ind for ind in inds_to_order if rnum_surf_sites[ind] > 1]
            if len(bidentateinds) > 0:
                indout = bidentateinds[0] #should only be one if any
                ordered_reacting_species.append(reactant_names[indout])
                inds_to_order.remove(indout)
                continue

            monodentateinds = [ind for ind in inds_to_order if rnum_surf_sites[ind] == 1]
            if len(monodentateinds) > 0:
                #biggest monodentate first
                sorted_inds = sorted(monodentateinds,key=lambda ind: len(reactant_mols[ind].atoms))
                indout = sorted_inds[-1]
                ordered_reacting_species.append(reactant_names[indout])
                inds_to_order.remove(indout)
                continue

            #gas phase biggest first
            sorted_inds = sorted(inds_to_order,key=lambda ind: len(reactant_mols[ind].atoms))
            indout = sorted_inds[-1]
            ordered_reacting_species.append(reactant_names[indout])
            inds_to_order.remove(indout)
            continue
    else:
        inds_to_order = list(range(len(product_names)))
        while len(ordered_reacting_species) < len(product_names):
            bidentateinds = [ind for ind in inds_to_order if pnum_surf_sites[ind] > 1]
            if len(bidentateinds) > 0:
                indout = bidentateinds[0] #should only be one if any
                ordered_reacting_species.append(product_names[indout])
                inds_to_order.remove(indout)
                continue

            monodentateinds = [ind for ind in inds_to_order if pnum_surf_sites[ind] == 1]

            if len(monodentateinds) > 0:
                #biggest monodentate first
                sorted_inds = sorted(monodentateinds,key=lambda ind: len(product_mols[ind].atoms))
                indout = sorted_inds[-1]
                ordered_reacting_species.append(product_names[indout])
                inds_to_order.remove(indout)
                continue

            #gas phase biggest first
            sorted_inds = sorted(inds_to_order,key=lambda ind: len(product_mols[ind].atoms))
            indout = sorted_inds[-1]
            ordered_reacting_species.append(product_names[indout])
            inds_to_order.remove(indout)
            continue

    return forward,ordered_reacting_species


def get_unique_TS_structs(adsorbates,species_names,slab,slab_sites,site_adjacency,nslab,num_surf_sites,mol_dict,
                          gratom_to_molecule_atom_maps,gratom_to_molecule_surface_atom_maps,
                          facet,metal,gas_height=5.0):
    """
    Generate unique initial structures for TS guess generation
    """
    tsstructs = []
    tsmols = []
    ordered_adsorbates = [adsorbates[name] for name in species_names]
    for adss in itertools.product(*ordered_adsorbates):
        if num_surf_sites[0] > 0:
            adslab = adss[0].copy()
            try:
                adslabmol,neighbor_sites,ninds = generate_adsorbate_2D(adslab, slab_sites, site_adjacency, nslab, max_dist=np.inf, cut_off_num=None, allowed_structure_site_structures=None,
                          keep_binding_vdW_bonds=True, keep_vdW_surface_bonds=any(bd.is_van_der_waals() for bd in mol_dict[species_names[0]].get_all_edges()))
            except (SiteOccupationException,FailedFixBondsException,TooManyElectronsException) as e:
                logging.warning("a configuration for {} was not convertable to 2D and has been skipped".format(species_names[0]))
                continue
        else:
            adslab = slab.copy()
            adslabmol,neighbor_sites,ninds = generate_adsorbate_2D(adslab, slab_sites, site_adjacency, nslab, max_dist=np.inf, cut_off_num=None, allowed_structure_site_structures=None,
                          keep_binding_vdW_bonds=True, keep_vdW_surface_bonds=False)
            site = slab_sites[0]
            add_adsorbate_to_site(adslab,adsorbate=adslab,surf_ind=0,site=site,height=gas_height)
            adslabmol = adslabmol.merge(mol_dict[species_names[0]])
            adslabmol.update_multiplicity()
            adslabmol.update_atomtypes()
            adslabmol.update_connectivity_values()
            adslabmol.identify_ring_membership()
        if len(adss) == 1:
            tsstructs.append(adslab)
            tsmols.append(adslabmol)
        else:
            if num_surf_sites[1] == 1:
                name = species_names[1]
                ad = adss[1][nslab:]
                bondlengths1,sites1,site_lengths1 = get_bond_lengths_sites(mol_dict[name],adss[1],gratom_to_molecule_atom_maps[name],
                                                                        gratom_to_molecule_surface_atom_maps[name],nslab,
                                                                        slab_sites,site_adjacency,facet=facet,metal=metal)
                sitetype1 = list(sites1.values())[0]
                height1 = list(site_lengths1.values())[0]
                surf_ind1 = list(gratom_to_molecule_surface_atom_maps[name].keys())[0]
                occ = get_occupied_sites(adslab,slab_sites,nslab)
                for site in slab_sites:
                    adslab2 = adslab.copy()
                    adslabmol2 = adslabmol.copy(deep=True)
                    if not any(sites_match(site,osite,slab) for osite in occ) and site["site"] == sitetype1:
                        add_adsorbate_to_site(adslab2,adsorbate=ad,surf_ind=surf_ind1,site=site,height=height1)
                        adslabmol_ind2 = [i for i,s in enumerate(neighbor_sites) if sites_match(s,site,slab)][0]
                        adslabmol2 = add_coadsorbate_2D(adslabmol2,site,mol_dict[species_names[1]],slab,neighbor_sites,[adslabmol_ind2])
                        if len(adss) == 2:
                            tsstructs.append(adslab2)
                            tsmols.append(adslabmol2)
                        else:
                            if num_surf_sites[2] == 1:
                                name2 = species_names[2]
                                ad2 = adss[2][nslab:]
                                bondlengths2,sites2,site_lengths2 = get_bond_lengths_sites(mol_dict[name2],adss[2],gratom_to_molecule_atom_maps[name2],
                                                                        gratom_to_molecule_surface_atom_maps[name2],nslab,
                                                                        slab_sites,site_adjacency,facet=facet,metal=metal)
                                sitetype2 = list(sites2.values())[0]
                                height2 = list(site_lengths2.values())[0]
                                surf_ind2 = list(gratom_to_molecule_surface_atom_maps[name2].keys())[0]
                                occ2 = get_occupied_sites(adslab2,slab_sites,nslab)
                                for site2 in slab_sites:
                                    adslab3 = adslab2.copy()
                                    adslabmol3 = adslabmol2.copy(deep=True)
                                    if not any(sites_match(site2,osite,slab) for osite in occ2) and site2["site"] == sitetype2:
                                        add_adsorbate_to_site(adslab3,adsorbate=ad2,surf_ind=surf_ind2,site=site2,height=height2)
                                        adslabmol_ind3 = [i for i,s in enumerate(neighbor_sites) if sites_match(s,site2,slab)][0]
                                        adslabmol3 = add_coadsorbate_2D(adslabmol3,site2,mol_dict[species_names[2]],slab,neighbor_sites,[adslabmol_ind3])
                                        if len(adss) == 3:
                                            tsstructs.append(adslab3)
                                            tsmols.append(adslabmol3)
                                        else:
                                            raise ValueError("Cannot handle more than three reactants")
                            else:
                                occl2 = get_occupied_sites(adslab2,slab_sites,nslab)
                                c = 0
                                sitel2 = slab_sites[c]
                                while any(sites_match(sitel2,osite,slab) for osite in occl2): #while occupied
                                    c += 1
                                    sitel2 = slab_sites[c]
                                add_adsorbate_to_site(adslab2,adsorbate=adss[2],surf_ind=0,site=sitel2,height=gas_height)
                                adslabmol3 = adslabmol2.merge(mol_dict[species_names[2]])
                                adslabmol3.update_multiplicity()
                                adslabmol3.update_atomtypes()
                                adslabmol3.update_connectivity_values()
                                adslabmol3.identify_ring_membership()
                                if len(adss) == 3:
                                    tsstructs.append(adslab2)
                                    tsmols.append(adslabmol3)
                                else:
                                    raise ValueError("Cannot handle more than three reactants")
            elif num_surf_sites[1] == 0:
                occl1 = get_occupied_sites(adslab,slab_sites,nslab)
                c = 0
                sitel1 = slab_sites[c]
                while any(sites_match(sitel1,osite,slab) for osite in occl1): #while occupied
                    c += 1
                    sitel1 = slab_sites[c]

                add_adsorbate_to_site(adslab,adsorbate=adss[1],surf_ind=0,site=sitel1,height=gas_height)
                adslabmol2 = adslabmol.merge(mol_dict[species_names[1]])
                adslabmol2.update_multiplicity()
                adslabmol2.update_atomtypes()
                adslabmol2.update_connectivity_values()
                adslabmol2.identify_ring_membership()
                if len(adss) == 2:
                    tsstructs.append(adslab)
                    tsmols.append(adslabmol2)
                else:
                    c = 0
                    site2 = slab_sites[c]
                    while any(sites_match(site2,osite,slab) for osite in occl1) and site2 != sitel1:
                        c += 1
                        site2 = slab_sites[c]
                    add_adsorbate_to_site(adslab,adsorbate=adss[2],surf_ind=0,site=site2,height=gas_height)
                    adslabmol3 = adslabmol2.merge(mol_dict[species_names[2]])
                    adslabmol3.update_multiplicity()
                    adslabmol3.update_atomtypes()
                    adslabmol3.update_connectivity_values()
                    adslabmol3.identify_ring_membership()
                    if len(adss) == 3:
                        tsstructs.append(adslab)
                        tsmols.append(adslabmol3)
                    else:
                        raise ValueError("Cannot handle more than three reactants")

    unique_tsstructs = []
    unique_tsmols = []
    for i,m1 in enumerate(tsmols):
        for j,m2 in enumerate(unique_tsmols):
            if m1.is_isomorphic(m2,save_order=True):
                break 
        else:
            unique_tsmols.append(m1)
            unique_tsstructs.append(tsstructs[i])
    
    return unique_tsstructs,unique_tsmols,neighbor_sites,ninds

def get_unique_TS_templates_site_pairings(tsstructs,tsmols,forward_template,reverse_template,nsites,slab,neighbor_sites,ninds,slab_sites,nslab):
    broken_bonds,formed_bonds = get_broken_formed_bonds(forward_template,reverse_template)
    template = forward_template.copy(deep=True)
    for i,a in enumerate(template.atoms): #unlabel atoms that do not participate in reactions
        if a.label != "":
            for bd in list(broken_bonds)+list(formed_bonds):
                label1,label2 = list(bd)
                if label1 == a.label or label2 == a.label:
                    break
            else:
                a.label = ""
    
    empty_site_labels = [a.label for a in template.atoms if a.is_surface_site() and all(a2.is_surface_site() for a2 in a.bonds.keys())]
    
    unique_tsstructs = []
    unique_tsmols = []
    for i,tsmol in enumerate(tsmols):
        try:
            labeled_tsmols = get_labeled_full_TS_mol(template,tsmol)
        except IndexError:
            logging.warning("could not label a TS structure, usually means a reactant/product structure is bad")
            continue
        for labeled_tsmol in labeled_tsmols:
            unique_tsstructs.append(tsstructs[i].copy())
            unique_tsmols.append(labeled_tsmol)
    
    out_tsstructs = []
    out_tsmols = [] 
    out_target_sites = [] 
    label_site_mappings = []
    for i,tsstruct in enumerate(unique_tsstructs):
        occ = get_occupied_sites(tsstruct,neighbor_sites,nslab)
        unocc = [site for site in neighbor_sites if not any(sites_match(site,osite,slab) for osite in occ)]
        pd = [unocc for i in range(nsites)]
        for sites in itertools.product(*pd):
            unique_sites = []
            for site in sites:
                for site2 in unique_sites:
                    if site == site2:
                        break
                else:
                    unique_sites.append(site)
            if len(unique_sites) < len(sites): #no duplicate sites
                continue
            label_site_mapping = dict()
            tsmol = unique_tsmols[i].copy(deep=True)
            for j,s in enumerate(sites):
                ind = [i for i,x in enumerate(neighbor_sites) if sites_match(s,x,slab)][0]
                label = empty_site_labels[j]
                tsmol.atoms[ind].label = label
                label_site_mapping[label] = s
            
            for bd in list(broken_bonds)+list(formed_bonds): #create reaction bonds in tsmol
                label1,label2 = list(bd)
                if label1 == "" or label2 == "":
                    continue 
                else:
                    a1 = tsmol.get_labeled_atoms(label1)[0]
                    a2 = tsmol.get_labeled_atoms(label2)[0]
                    if tsmol.has_bond(a1,a2):
                        bdts = tsmol.get_bond(a1,a2)
                        bdts.set_order_str("R")
                    else:
                        tsmol.add_bond(Bond(a1,a2,order="R"))
            
            for bd in tsmol.get_all_edges(): #Our TS representation isn't entirely unique, but the representation fix_bond_orders generates is consistent and what we train the SIDT on
                if bd.is_reaction_bond() or (bd.atom1.is_surface_site() and bd.atom2.is_surface_site()):
                    continue 
                elif bd.atom1.is_surface_site() or bd.atom2.is_surface_site(): #surface to adsorbate bond
                    bd.set_order_str("vdW")
                else:
                    bd.set_order_str("S")
                
            fix_bond_orders(tsmol,allow_failure=True,keep_binding_vdW_bonds=True,keep_vdW_surface_bonds=True)
            tsmol.update_multiplicity()
            tsmol.update_atomtypes()
            tsmol.update_connectivity_values()
            tsmol.identify_ring_membership()
            out_tsstructs.append(tsstruct.copy())
            out_tsmols.append(tsmol)
            out_target_sites.append(sites)
            label_site_mappings.append(label_site_mapping)
    
    unique_out_tsstructs = []
    unique_out_tsmols = [] 
    unique_out_target_sites = [] 
    unique_label_site_mappings = []
    for i,m in enumerate(out_tsmols):
        for j,m2 in enumerate(unique_out_tsmols):
            if m.is_isomorphic(m2,save_order=True):
                break 
        else:
            unique_out_tsstructs.append(out_tsstructs[i])
            unique_out_tsmols.append(out_tsmols[i])
            unique_out_target_sites.append(out_target_sites[i])
            unique_label_site_mappings.append(label_site_mappings[i])
    
    return unique_out_tsstructs,unique_out_tsmols,unique_out_target_sites,unique_label_site_mappings
                
        
    
def generate_constraints_harmonic_parameters(tsstructs,tsmols,label_site_mappings,adsorbates,slab,forward_template,
                                             reverse_template,template_name,template_reversed,
                                            ordered_names,reverse_names,mol_dict,gratom_to_molecule_atom_maps,
                                            gratom_to_molecule_surface_atom_maps,nslab,facet,metal,slab_sites,site_adjacency):
    """
    Generate constraints and harmonic parameters for the harmonically forced optimization
    """
    constraint_lists = []
    atom_bond_potential_lists = []
    site_bond_potential_lists = []
    out_structs = []
    
    nodes_file = os.path.join(os.path.split(pynta.models.__file__)[0],"TS_tree_nodes.json")
    nodes = read_nodes(nodes_file)
    sidt = SubgraphIsomorphicDecisionTree(nodes=nodes)
    
    mols = [mol_dict[name] for name in ordered_names]
    rev_mols = [mol_dict[name] for name in reverse_names]
    ads_sizes = [ads_size(mol) for mol in mols]
    mols_rev = [mol_dict[name] for name in reverse_names]
    template_mol_map = get_template_mol_map(forward_template,mols)
    reverse_template_mol_map = get_template_mol_map(reverse_template,rev_mols)
    molecule_to_gratom_maps = [{value:key for key,value in gratom_to_molecule_atom_maps[name].items()} for name in ordered_names]
    broken_bonds,formed_bonds = get_broken_formed_bonds(forward_template,reverse_template)

    mols_info = []
    for name in ordered_names:
        bdlength_list = []
        sites_list = []
        site_lengths_list = []
        for ads in adsorbates[name]:
            bondlengths,sites,site_lengths = get_bond_lengths_sites(mol_dict[name],ads,
                                                                gratom_to_molecule_atom_maps[name],
                                                                gratom_to_molecule_surface_atom_maps[name],
                                                                nslab,slab_sites,site_adjacency,facet=facet,metal=metal)
            bdlength_list.append(bondlengths)
            sites_list.append(sites)
            site_lengths_list.append(site_lengths)

        ave_bdlength = sum(bdlength_list)/len(bdlength_list)
        site_dict = dict()
        for i,sites in enumerate(sites_list):
            for key,site in sites.items():
                if (key,site) in site_dict.keys():
                    site_dict[(key,site)].append(site_lengths_list[i][key])
                else:
                    site_dict[(key,site)] = [site_lengths_list[i][key]]

        site_dict = {key: np.mean(value) for key,value in site_dict.items()}
        mols_info.append({"bondlengths":ave_bdlength,"site_dict":site_dict})

    rev_mols_info = []
    for name in reverse_names:
        bdlength_list = []
        sites_list = []
        site_lengths_list = []
        for ads in adsorbates[name]:
            bondlengths,sites,site_lengths = get_bond_lengths_sites(mol_dict[name],ads,
                                                                gratom_to_molecule_atom_maps[name],
                                                                gratom_to_molecule_surface_atom_maps[name],
                                                                nslab,slab_sites,site_adjacency,facet=facet,metal=metal)
            bdlength_list.append(bondlengths)
            sites_list.append(sites)
            site_lengths_list.append(site_lengths)

        ave_bdlength = sum(bdlength_list)/len(bdlength_list)
        site_dict = dict()
        for i,sites in enumerate(sites_list):
            for key,site in sites.items():
                if (key,site) in site_dict.keys():
                    site_dict[(key,site)].append(site_lengths_list[i][key])
                else:
                    site_dict[(key,site)] = [site_lengths_list[i][key]]

        site_dict = {key: np.mean(value) for key,value in site_dict.items()}
        rev_mols_info.append({"bondlengths":ave_bdlength,"site_dict":site_dict})

    for i,tsstruct in enumerate(tsstructs):
        tsstruct_valid = True
        atom_bond_potentials = []
        site_bond_potentials = []
        fixed_bond_pairs = []
        tsmol = tsmols[i]
        label_site_mapping = label_site_mappings[i]
        
        occ = get_occupied_sites(tsstruct,slab_sites,nslab)
        occ_atom_inds = [site["bonding_index"] for site in occ]
        
        #if we don't identify all the template sites in the occupied site list skip this structure
        if not ({get_ase_index(forward_template.atoms.index(a),template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes) for a in forward_template.get_adatoms()} <= set(occ_atom_inds)): 
            print("occupied sites and forward_template sites do not match")
            print("occ={0}".format(len(occ)))
            print("forward_template_occs={0}".format(len(forward_template.get_adatoms())))
            continue
        
        occ_bd_lengths = {site["bonding_index"]:site['bond_length'] for site in occ}
        occ_site_types = {site["bonding_index"]:site['site'] for site in occ}
        occ_site_pos = {site["bonding_index"]:site['position'] for site in occ}

        for edge in forward_template.get_all_edges():
            ind1 = forward_template.atoms.index(edge.atom1)
            ind2 = forward_template.atoms.index(edge.atom2)
            label1 = edge.atom1.label
            label2 = edge.atom2.label
            ase_ind1 = get_ase_index(ind1,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
            ase_ind2 = get_ase_index(ind2,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
            if ((ase_ind1 is None) and (ase_ind2 is None)):
                print(ind1)
                print(ind2)
                print(nslab)
                print(ads_sizes)
                raise ValueError
            labels = set([label1,label2])
            if labels in broken_bonds: #bonds that break
                if ase_ind1 and ase_ind2:
                    dwell = tsstruct.get_distance(ase_ind1,ase_ind2,mic=True)
                    sitetype = None
                    pos = None
                elif ase_ind1 is None:
                    assert edge.atom1.is_surface_site()
                    if ase_ind2 not in occ_bd_lengths.keys():
                        print("acat occupational detection has failed for a TS guess structure...may be skipping important TS guesses")
                        tsstruct_valid = False
                        break
                    dwell = occ_bd_lengths[ase_ind2]
                    sitetype = occ_site_types[ase_ind2]
                    pos = deepcopy(occ_site_pos[ase_ind2])
                    pos[2] += dwell
                    ind = ase_ind2
                else:
                    assert edge.atom2.is_surface_site()
                    if ase_ind1 not in occ_bd_lengths.keys():
                        print("acat occupational detection has failed for a TS guess structure...may be skipping important TS guesses")
                        tsstruct_valid = False
                        break
                    dwell = occ_bd_lengths[ase_ind1]
                    sitetype = occ_site_types[ase_ind1]
                    pos = deepcopy(occ_site_pos[ase_ind1])
                    pos[2] += dwell
                    ind = ase_ind1
                deq,k = estimate_deq_k(sidt,labels,dwell,tsmol)
                if pos is not None:
                    d = {"ind":ind,"site_pos":pos,"k":k,"deq":deq}
                    site_bond_potentials.append(d)
                else:
                    d = {"ind1":ase_ind1,"ind2":ase_ind2,"k":k,"deq":deq}
                    atom_bond_potentials.append(d)
            else: #bond that doesn't break
                if ase_ind1 and ase_ind2:
                    fixed_bond_pairs.append([ase_ind1,ase_ind2])
                elif ase_ind1 is None: #surface bonds that don't break
                    dwell = occ_bd_lengths[ase_ind2]
                    sitetype = occ_site_types[ase_ind2]
                    pos = deepcopy(occ_site_pos[ase_ind2])
                    pos[2] += dwell #shift position up to atom position
                    ind = ase_ind2
                    deq,k = estimate_deq_k_fixed_surf_bond(labels,dwell,tsmol)
                    d = {"ind":ind,"site_pos":pos,"k":k,"deq":deq}
                    site_bond_potentials.append(d)
                else:
                    dwell = occ_bd_lengths[ase_ind1]
                    sitetype = occ_site_types[ase_ind1]
                    pos = deepcopy(occ_site_pos[ase_ind1])
                    pos[2] += dwell #shift position up to atom position
                    ind = ase_ind1
                    deq,k = estimate_deq_k_fixed_surf_bond(labels,dwell,tsmol)
                    d = {"ind":ind,"site_pos":pos,"k":k,"deq":deq}
                    site_bond_potentials.append(d)

        for labels in formed_bonds: #bonds that form
            atmsf = []
            for label in labels:
                atmsf.extend(forward_template.get_labeled_atoms(label))
            indsf = [forward_template.atoms.index(atm) for atm in atmsf]
            ind1f = indsf[0]
            ind2f = indsf[1]
            ase_ind1 = get_ase_index(ind1f,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
            ase_ind2 = get_ase_index(ind2f,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
            atmsr = []
            for label in labels:
                atmsr.extend(reverse_template.get_labeled_atoms(label))
            indsr = [reverse_template.atoms.index(atm) for atm in atmsr]
            ind1r = indsr[0]
            ind2r = indsr[1]
            ind1_mol_r,ind1r_mol = get_mol_index(ind1r,reverse_template_mol_map)
            ind2_mol_r,ind2r_mol = get_mol_index(ind2r,reverse_template_mol_map)
            assert ind1_mol_r == ind2_mol_r

            if ase_ind1 and ase_ind2: #bond between atoms
                dwell = rev_mols_info[ind1_mol_r]["bondlengths"][ind1r_mol,ind2r_mol]
                sitetype = None
                deq,k = estimate_deq_k(sidt,labels,dwell,tsmol)
                d = {"ind1":ase_ind1,"ind2":ase_ind2,"k":k,"deq":deq}
                atom_bond_potentials.append(d)
            elif ase_ind1 is None: #surface bond to ase_ind2
                site_dict = rev_mols_info[ind1_mol_r]["site_dict"]
                reusing_site = False

                #check if site reused
                if len(forward_template.atoms[ind1f].bonds) > 0:
                    reusing_site = True
                    atm = forward_template.atoms[ind1f]
                    bd = list(forward_template.atoms[ind1f].bonds.values())[0]
                    if bd.atom1 == atm:
                        bonded_atom = bd.atom2
                    else:
                        bonded_atom = bd.atom1
                    template_bonded_index = forward_template.atoms.index(bonded_atom)
                    ase_bonded_index = get_ase_index(template_bonded_index,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
                    reused_site_type = occ_site_types[ase_bonded_index]
                    reused_site_pos = occ_site_pos[ase_bonded_index]

                if reusing_site and (reused_site_type not in [x[1] for x in site_dict.keys()]): #the site one of the reactants is attached to is not stable in the products
                    print("{reused_site} not in list of sites {site_list}".format(reused_site=reused_site_type,site_list=[x[1] for x in site_dict.keys()]))
                    tsstruct_valid = False
                    break                
                
                site = label_site_mapping[[x for x in labels if tsmol.get_labeled_atoms(x)[0].is_surface_site()][0]]
                for (mol_ind,sitetype) in site_dict.keys():
                    if mol_ind == ind1r_mol and site["site"] == sitetype:
                        dwell = site_dict[(mol_ind,sitetype)]
                        deq,k = estimate_deq_k(sidt,labels,dwell,tsmol)
                        if reusing_site: #attaching to a site that was bonded to another atom
                            if reused_site_type == sitetype:
                                pos = deepcopy(reused_site_pos)
                                pos[2] += dwell
                                d = {"ind":ase_ind2,"site_pos":pos,"k":k,"deq":deq}
                                site_bond_potentials.append(d)
                        else: #attaching to a new empty site
                            pos = deepcopy(site["position"])
                            pos[2] += dwell
                            d = {"ind":ase_ind2,"site_pos":pos,"k":k,"deq":deq}
                            site_bond_potentials.append(d)
                        break
                else:
                    tsstruct_valid = False 
                    break

            else:
                site_dict = rev_mols_info[ind2_mol_r]["site_dict"]
                reusing_site = False

                #check if site reused
                if len(forward_template.atoms[ind2f].bonds) > 0:
                    reusing_site = True
                    atm = forward_template.atoms[ind2f]
                    bd = list(forward_template.atoms[ind2f].bonds.values())[0]
                    if bd.atom1 == atm:
                        bonded_atom = bd.atom2
                    else:
                        bonded_atom = bd.atom1
                    template_bonded_index = forward_template.atoms.index(bonded_atom)
                    ase_bonded_index = get_ase_index(template_bonded_index,template_mol_map,molecule_to_gratom_maps,nslab,ads_sizes)
                    reused_site_type = occ_site_types[ase_bonded_index]
                    reused_site_pos = occ_site_pos[ase_bonded_index]

                if reusing_site and (reused_site_type not in [x[1] for x in site_dict.keys()]): #the site one of the reactants is attached to is not stable in the products
                    print("{reused_site} not in list of sites {site_list}".format(reused_site=reused_site_type,site_list=[x[1] for x in site_dict.keys()]))
                    tsstruct_valid = False
                    break
                
                site = label_site_mapping[[x for x in labels if tsmol.get_labeled_atoms(x)[0].is_surface_site()][0]]
                for (mol_ind,sitetype) in site_dict.keys():
                    if mol_ind == ind2r_mol and site["site"] == sitetype:
                        dwell = site_dict[(mol_ind,sitetype)]
                        deq,k = estimate_deq_k(sidt,labels,dwell,tsmol)
                        if reusing_site: #attaching to a site that was bonded to another atom
                            if reused_site_type == sitetype:
                                pos = deepcopy(reused_site_pos)
                                pos[2] += dwell
                                d = {"ind":ase_ind1,"site_pos":pos,"k":k,"deq":deq}
                                site_bond_potentials.append(d)
                        else:
                            pos = deepcopy(site["position"])
                            pos[2] += dwell
                            d = {"ind":ase_ind1,"site_pos":pos,"k":k,"deq":deq}
                            site_bond_potentials.append(d)
                        break
                else:
                    tsstruct_valid = False 
                    break

        if tsstruct_valid:
            if fixed_bond_pairs:
                constraint_list = [{"type": "FixBondLength", "a1": pair[0], "a2": pair[1]} for pair in fixed_bond_pairs]+["freeze slab"]
                constraint_lists.append(constraint_list)
            else:
                constraint_lists.append(["freeze slab"])
            atom_bond_potential_lists.append(atom_bond_potentials)
            site_bond_potential_lists.append(site_bond_potentials)
            out_structs.append(tsstruct)

    return out_structs,constraint_lists,atom_bond_potential_lists,site_bond_potential_lists

def estimate_deq_k(sidt,labels,dwell,tsmol):
    """
    Estimate the equilibrium bond length and force constant for broken/forming bonds
    0--(1--2)--3
    """
    mol = tsmol.copy(deep=True)
    
    surface_bond = False
    for a in mol.atoms:
        if a.label == "":
            continue 
        elif a.label in labels:
            a.label = "*"
            if a.is_surface_site():
                surface_bond = True
        else:
            a.label = ""
    
    logv,tr = sidt.evaluate(mol,trace=True)
    
    if tr == "Root":
        logging.warning("Bond factor estimation used Root group in SIDT")
    
    v = np.exp(logv)
    
    if surface_bond:
        v = max(v,1.0) #don't allow surface bond stretches to be smaller than 1.0
        return dwell*(v-1.0),100.0
    else:
        v = max(v,1.1) #require covalent bond stretches to be at least 1.1
        return dwell*v,100.0

def estimate_deq_k_fixed_surf_bond(labels,dwell,tsmol):
    """
    Estimate the equilibrium bond length and force constant for surface bonds
    """
    return 0.0,100.0

def get_surface_forming_bond_pairings(tsstructs,slab,atom_bond_potential_lists,
                                      site_bond_potential_lists,constraints_list,site_bond_dict_list,
                                      slab_sites):
    """
    Identify unique site targets for the harmonically forced optimization
    """
    if len(site_bond_dict_list[0]) == 0: #no site bonds formed
        return tsstructs,atom_bond_potential_lists,site_bond_potential_lists,constraints_list

    nslab = len(slab)
    adslablen = len(tsstructs[0])

    #label sites with unique noble gas atoms
    he = Atoms('He',positions=[[0, 0, 0],])
    ne = Atoms('Ne',positions=[[0, 0, 0],])
    ar = Atoms('Ar',positions=[[0, 0, 0],])
    kr = Atoms('Kr',positions=[[0, 0, 0],])
    xe = Atoms('Xe',positions=[[0, 0, 0],])
    rn = Atoms('Rn',positions=[[0, 0, 0],])
    site_tags = [he,ne,ar,kr,xe,rn]

    atm_inds = list(site_bond_dict_list[0].keys())
    site_tags = {atm_ind : site_tags[i] for i,atm_ind in enumerate(atm_inds)}

    new_atom_bond_potential_lists = []
    new_site_bond_potential_lists = []
    new_constraints_list = []
    out_tsstructs = []

    for i,tsstruct in enumerate(tsstructs):
        atom_bond_potential_list = atom_bond_potential_lists[i]
        constraints = constraints_list[i]
        occ = get_occupied_sites(tsstruct,slab_sites,nslab)
        unocc = [site for site in slab_sites if not any(sites_match(site,osite,slab) for osite in occ)]
        site_bond_dict = site_bond_dict_list[i]
        site_bond_potential_dict = sites_to_site_bond_potentials(unocc,site_bond_dict,atm_inds)
        geoms = []
        site_parameters = []

        pd = [unocc for i in range(len(atm_inds))]
        for sites in itertools.product(*pd):
            if len(set([repr(x) for x in sites])) != len(sites) or any([sites[j]["site"] not in site_bond_dict[atm_ind].keys() for j,atm_ind in enumerate(atm_inds)]):
                continue
            else:
                param_list = []
                geo = tsstruct.copy()
                for j,atm_ind in enumerate(atm_inds):
                    tag = site_tags[atm_ind]
                    bond_dict = site_bond_dict[atm_ind]
                    site = sites[j]
                    add_adsorbate_to_site(geo,adsorbate=tag,surf_ind=0,site=site,height=1.5)
                    params = bond_dict[site["site"]].copy()
                    params["site_pos"] = deepcopy(site["position"])
                    params["site_pos"][2] += params["dwell"]
                    del params["dwell"]
                    params["ind"] = atm_ind
                    param_list.append(params)

                site_parameters.append(param_list)
                geoms.append(geo)

        unique_geoms = get_unique_sym_structs(geoms)
        unique_site_parameters = []

        for geom in unique_geoms:
            ind = geoms.index(geom)
            out_tsstructs.append(geom[:adslablen])
            new_atom_bond_potential_lists.append(atom_bond_potential_list)
            new_constraints_list.append(constraints)

            params = site_parameters[ind]

            site_bond_potential = site_bond_potential_lists[i].copy()
            site_bond_potential.extend(params)

            new_site_bond_potential_lists.append(site_bond_potential)

    return out_tsstructs,new_atom_bond_potential_lists,new_site_bond_potential_lists,new_constraints_list

def sites_to_site_bond_potentials(sites,site_bond_dicts,atm_inds):
    """
    Generate a list of possible site bond formation harmonic parameters for each
    atom that forms bonds with a site
    """
    site_bond_potentials = dict()
    for atm_ind in atm_inds:
        params_list = []
        for site in sites:
            bond_dict = site_bond_dicts[atm_ind]
            if site["site"] in bond_dict.keys():
                params = bond_dict[site["site"]].copy()
                params["site_pos"] = deepcopy(site["position"])
                params["ind"] = atm_ind
                params_list.append(params)
        site_bond_potentials[atm_ind] = params_list

    return site_bond_potentials


#------------------------------------------------------------------------------------------------------------------------
#transition state guesses between configurations in the site-less atom-bond representation (every metal atom explicit,
#see atoms_to_atom_bond_mol in geometricanalysis.py)

def label_atom_bond_reaction(reactant_mol,product_mol,product_to_reactant_map):
    """
    copies of the reactant and product atom-bond Molecules with the atoms whose bonds change labeled "*1", "*2", ...,
    corresponding atoms getting the same label, product_to_reactant_map maps every product atom index to a reactant index
    """
    if len(product_to_reactant_map) != len(product_mol.atoms) or len(product_mol.atoms) != len(reactant_mol.atoms):
        raise ValueError("product_to_reactant_map must map every product atom onto a reactant atom")
    formed,kept,broken = get_atom_bond_changes(product_mol,reactant_mol,product_to_reactant_map)
    rmol = reactant_mol.copy(deep=True)
    pmol = product_mol.copy(deep=True)
    for a in rmol.atoms + pmol.atoms:
        a.label = ""
    for k,i in enumerate(sorted({i for b in formed | broken for i in b})):
        pmol.atoms[i].label = "*%d"%(k+1)
        rmol.atoms[product_to_reactant_map[i]].label = "*%d"%(k+1)
    return rmol,pmol

def atom_bond_mol_from_adjacency_list(adjlist):
    """
    read an atom-bond Molecule (with labels) from an adjacency list, rebuilt from its elements, bonds and labels with
    the bond orders resolved (resolve_atom_bond_mol_bond_orders) so it matches Molecules from atoms_to_atom_bond_mol
    the adjacency list is parsed without Molecule.from_adjacency_list's atom typing and ring perception, which only the
    connectivity is needed from and which takes about a second for a metal slab (its lattice is full of rings)
    """
    from molecule.molecule.adjlist import from_adjacency_list
    atoms,multiplicity,metal,facet = from_adjacency_list(adjlist,group=False,saturate_h=False,check_consistency=False)
    return resolve_atom_bond_mol_bond_orders(get_atom_bond_connectivity_mol(Molecule(atoms=atoms)))

def write_atom_bond_reaction_yaml(path,reactions):
    """
    write a reaction yaml file (like Pynta's reaction files) for atom-bond reactions, reactions is a list of dictionaries
    with labeled "reactant" and "product" atom-bond Molecules (see label_atom_bond_reaction), any other entries
    (ex: "reaction", a name) are written as they are
    """
    out = []
    for k,rxn in enumerate(reactions):
        d = {key:val for key,val in rxn.items() if key not in ("reactant","product")}
        d.setdefault("index",k)
        d["reactant"] = rxn["reactant"].to_adjacency_list()
        d["product"] = rxn["product"].to_adjacency_list()
        out.append(d)
    with open(path,"w") as f:
        yaml.dump(out,f)

def read_atom_bond_reaction_yaml(path):
    """
    read a reaction yaml file written by write_atom_bond_reaction_yaml, returns a list of dictionaries with the labeled
    "reactant" and "product" atom-bond Molecules and the other entries
    """
    with open(path,"r") as f:
        reactions = yaml.safe_load(f)
    for rxn in reactions:
        rxn["reactant"] = atom_bond_mol_from_adjacency_list(rxn["reactant"])
        rxn["product"] = atom_bond_mol_from_adjacency_list(rxn["product"])
    return reactions

def get_atom_bond_ts_mol(reactant_mol,product_mol,product_to_reactant_map):
    """
    2D transition state Molecule in reactant atom order: bonds broken or formed are reaction bonds (order "R") and the
    orders of bonds in both reactant and product are resolved with resolve_atom_bond_mol_bond_orders (metal-metal bonds
    single), atoms whose bonds change are labeled as in label_atom_bond_reaction
    """
    rmol,pmol = label_atom_bond_reaction(reactant_mol,product_mol,product_to_reactant_map)
    formed,kept,broken = get_atom_bond_changes(product_mol,reactant_mol,product_to_reactant_map)
    to_r = lambda b: tuple(sorted((product_to_reactant_map[b[0]],product_to_reactant_map[b[1]])))
    ts = make_atom_bond_mol([a.element.symbol for a in rmol.atoms],[to_r(b) for b in kept])
    for i,j in [to_r(b) for b in formed | broken]:
        ts.add_bond(Bond(ts.atoms[i],ts.atoms[j],order="R"))
    for a,b in zip(ts.atoms,rmol.atoms):
        a.label = b.label
    return resolve_atom_bond_mol_bond_orders(ts)

def set_atom_bond_coordination(mol):
    """
    set each atom's coordination number props["Ncoord"] (what SIDT coordination extensions, r_ncoord, split on) to its
    number of non-reacting bonds in a transition state Molecule (get_atom_bond_ts_mol), the bonds present in both the
    reactant and the product: for metal atoms the site (adatom, step, terrace, bulk), for adsorbate atoms the bonds
    that stay. Molecule.update sets it to the number of bonds instead, reacting bonds included
    """
    for a in mol.atoms:
        a.props["Ncoord"] = sum(1 for b in a.bonds.values() if not b.is_reaction_bond())
    return mol

def get_atom_bond_stretch_mol(ts_mol,i,j,broken_pairs):
    """
    the Molecule an SIDT predicting the stretch factor of reacting bond i-j is evaluated on: a copy of the transition
    state Molecule from get_atom_bond_ts_mol with i and j labeled "*", every atom with a reacting bond to i or j of the
    opposite kind (formed if i-j is broken, broken if i-j is formed) labeled "*o", every other label cleared and the
    atoms' coordination numbers set (set_atom_bond_coordination)
    broken_pairs: set of sorted (i,j) reactant index pairs of the broken bonds
    """
    mol = set_atom_bond_coordination(ts_mol.copy(deep=True))
    for a in mol.atoms:
        a.label = ""
    is_broken = tuple(sorted((i,j))) in broken_pairs
    inds = {a:k for k,a in enumerate(mol.atoms)}
    for a in (i,j):
        for nbr,bd in mol.atoms[a].edges.items():
            k = inds[nbr]
            if k in (i,j) or not bd.is_reaction_bond():
                continue
            if (tuple(sorted((a,k))) in broken_pairs) != is_broken:
                nbr.label = "*o"
    mol.atoms[i].label = "*"
    mol.atoms[j].label = "*"
    return mol

def atom_bond_reactions_match(reactant_mol1,product_mol1,map1,reactant_mol2,product_mol2,map2):
    """
    whether two mapped atom-bond reactions are the same reaction (their transition state Molecules are isomorphic, up to
    resonance: get_atom_bond_reaction_skeleton)
    """
    ts1 = get_atom_bond_reaction_skeleton(get_atom_bond_ts_mol(reactant_mol1,product_mol1,map1))
    ts2 = get_atom_bond_reaction_skeleton(get_atom_bond_ts_mol(reactant_mol2,product_mol2,map2))
    return ts1.is_isomorphic(ts2,save_order=True)

def get_atom_bond_reaction_map(reactant_atoms,product_atoms,reactant_mol=None,product_mol=None):
    """
    map the atoms of a product geometry onto the atoms of a reactant geometry (same atoms, rearranged)
    without reaction Molecules this is the mapping minimizing the total displacement (get_min_displacement_map)
    if the labeled reactant and product Molecules of a reaction (ex: from read_atom_bond_reaction_yaml) are given, the
    candidates are that mapping and those from get_atom_bond_slab_map (product atom-bond Molecule onto the reactant
    geometry), only mappings giving that same reaction are kept and the one with the smallest total displacement is chosen
    returns a dictionary mapping product atom indices to reactant atom indices
    """
    if len(reactant_atoms) != len(product_atoms) or sorted(reactant_atoms.get_chemical_symbols()) != sorted(product_atoms.get_chemical_symbols()):
        raise ValueError("reactant and product must contain the same atoms")
    min_map = get_min_displacement_map(reactant_atoms,product_atoms)
    if reactant_mol is None or product_mol is None:
        return min_map
    rmol3 = atoms_to_atom_bond_mol(reactant_atoms)
    pmol3 = atoms_to_atom_bond_mol(product_atoms)
    candidates = [min_map]+[c for c in get_atom_bond_slab_map(pmol3,reactant_atoms,rmol3,return_all=True) if len(c) == len(product_atoms)]
    #the reaction's own mapping between its labeled Molecules, to compare against
    rmap = get_atom_bond_label_maps(reactant_mol,product_mol)
    if not rmap:
        raise ValueError("could not map the labeled reactant and product Molecules onto each other")
    candidates = [c for c in candidates if atom_bond_reactions_match(rmol3,pmol3,c,reactant_mol,product_mol,rmap[0])]
    if not candidates:
        raise ValueError("no mapping of the product geometry onto the reactant geometry gives the reaction")
    def displacement(c):
        return sum(np.linalg.norm(get_mic_vectors(reactant_atoms,reactant_atoms.positions[r],[product_atoms.positions[p]])[0])
                   for p,r in c.items())
    return min(candidates,key=displacement)

def get_atom_bond_product_slab_map(reactant_mol,product_mol,reactant_atoms,reactant_slab_mol=None,return_reactant_map=False):
    """
    mapping of the atoms of a reaction's labeled product atom-bond Molecule onto a reactant structure, for building a
    product guess from that reactant (get_atom_bond_3D_initial_guess with mol_slab_map) with the reaction happening
    relative to it: every mapping of the reactant Molecule onto reactant_atoms without bond changes (get_atom_bond_slab_map)
    is composed with the reaction's label mappings (get_atom_bond_label_maps) and the one with the lowest
    get_atom_bond_slab_map_cost for the product (ex: keeping fixed atoms and the bottom of the slab out of the bond
    changes) is chosen. Unlike a product guess built from the slab on its own, this works when the reactant and product
    are the same configuration in different places (ex: vacancy diffusion). Placements are tried in order of that cost
    and the first whose product guess (get_atom_bond_3D_initial_guess) has the product bonding is used, since graph
    automorphisms of a slab need not be rigid symmetries.
    returns a dictionary mapping product Molecule atom indices to reactant_atoms indices, and if return_reactant_map the
    mapping of the reactant Molecule atoms onto reactant_atoms it was built on
    """
    slab_mol = reactant_slab_mol if reactant_slab_mol is not None else atoms_to_atom_bond_mol(reactant_atoms)
    label_maps = get_atom_bond_label_maps(reactant_mol,product_mol)
    if not label_maps:
        raise ValueError("could not map the labeled reactant and product Molecules onto each other")
    reactant_maps = [m for m in get_atom_bond_slab_map(reactant_mol,reactant_atoms,slab_mol=slab_mol,return_all=True)
                     if len(m) == len(reactant_mol.atoms) and get_atom_bond_slab_map_cost(reactant_mol,reactant_atoms,slab_mol,m)[3] == 0]
    if not reactant_maps:
        raise ValueError("the reactant structure does not have the bonding of the reactant Molecule")
    candidates = [({p:rm[r] for p,r in lm.items()},rm) for rm in reactant_maps for lm in label_maps]
    candidates.sort(key=lambda c: get_atom_bond_slab_map_cost(product_mol,reactant_atoms,slab_mol,c[0]))
    #graph automorphisms of a slab need not be rigid symmetries (ex: swapping layers of a hcp(0001) slab), so a placement can
    #be cheap on the graph but impossible in 3D (ex: the change in a subsurface layer): take the first placement whose
    #product guess has the product bonding, as get_atom_bond_3D_initial_guess does for its tied mappings
    best = None
    for c,rm in candidates:
        try:
            guess,_,mol_to_atoms_map = get_atom_bond_3D_initial_guess(product_mol,reactant_atoms,slab_mol=slab_mol,mol_slab_map=c)
        except Exception:
            continue
        nmismatch = sum(len(m) for m in get_atom_bond_mismatches(guess,product_mol,mol_to_atoms_map))
        if nmismatch == 0:
            best = (0,c,rm)
            break
        if best is None or nmismatch < best[0]:
            best = (nmismatch,c,rm)
    c,rm = (best[1],best[2]) if best is not None else candidates[0]
    return (c,rm) if return_reactant_map else c

def get_atom_bond_product_operation(reactant_atoms,product_atoms,to_reactant,tol=0.1,reactant_slab_mol=None):
    """
    the product structure moved onto the frame of the reactant structure by the slab symmetry operation (a rotation or
    reflection keeping +z, fit to the bond vectors between bonded fixed atoms, and a translation set by one fixed
    atom) that takes each product atom p to reactant atom to_reactant[p] (a dictionary covering every product atom):
    returns the moved structure in reactant atom order (reactant constraints and cell, fixed atoms exactly at their
    reactant positions), or None if the correspondence is not such an operation (every fixed atom within tol of its
    reactant position, minimum image); reactant_slab_mol: the atom-bond Molecule of reactant_atoms, if already made
    """
    fixed = sorted(get_fixed_atom_indices(reactant_atoms))
    fixed_set = set(fixed)
    product_fixed = get_fixed_atom_indices(product_atoms)
    if len(fixed) < 3 or (product_fixed and {to_reactant[p] for p in product_fixed} != fixed_set):
        return None
    slab_mol = reactant_slab_mol if reactant_slab_mol is not None else atoms_to_atom_bond_mol(reactant_atoms)
    fixed_bonds = [(i,j) for i,j in get_atom_bond_mol_bonds(slab_mol) if i in fixed_set and j in fixed_set]
    if len(fixed_bonds) < 3:
        return None
    to_product = {r:p for p,r in to_reactant.items()}
    dr = np.array([get_mic_vectors(reactant_atoms,reactant_atoms.positions[i],[reactant_atoms.positions[j]])[0] for i,j in fixed_bonds])
    dp = np.array([get_mic_vectors(product_atoms,product_atoms.positions[to_product[i]],[product_atoms.positions[to_product[j]]])[0]
                   for i,j in fixed_bonds])
    u,_,vt = np.linalg.svd(dp.T @ dr)
    rot = (u @ vt).T #rotation or reflection taking the product bond vectors onto the reactant bond vectors
    if abs(rot[2,2]-1.0) > 1e-2 or np.max(np.linalg.norm(dp @ rot.T - dr,axis=1)) > tol:
        return None
    shift = reactant_atoms.positions[fixed[0]] - rot @ product_atoms.positions[to_product[fixed[0]]]
    moved = reactant_atoms.copy()
    for p in range(len(product_atoms)):
        moved.positions[to_reactant[p]] = rot @ product_atoms.positions[p] + shift
    dev = np.linalg.norm(get_mic_vectors(reactant_atoms,np.zeros(3),moved.positions[fixed]-reactant_atoms.positions[fixed]),axis=1)
    if np.max(dev) > tol:
        return None
    moved.positions[fixed] = reactant_atoms.positions[fixed]
    moved.wrap()
    return moved

def set_atom_bond_product_energy(moved,product_atoms):
    """give the moved product structure the energy of the product structure, if it has one"""
    from ase.calculators.singlepoint import SinglePointCalculator
    try:
        moved.calc = SinglePointCalculator(moved,energy=product_atoms.get_potential_energy())
    except Exception:
        pass
    return moved

def get_atom_bond_tracked_aligned_product(reactant_atoms,product_atoms,reactant_mol,product_mol,reactant_mol_to_atoms_map,
                                          product_mol_to_atoms_map,tol=0.1):
    """
    the product structure aligned onto the reactant structure through the tracked atom mappings: the labeled reaction's
    product to reactant Molecule mapping (get_atom_bond_label_maps, from the labels of the reaction yaml; more than one
    only when unlabeled atoms are equivalent in 2D) and the mappings of the reactant and product Molecules onto their
    structures (reactant_mol_to_atoms_map, product_mol_to_atoms_map, Molecule index -> structure index) give every
    product atom its reactant atom, and the product is moved there by the slab symmetry operation for that
    correspondence (get_atom_bond_product_operation); no correspondence is searched for
    returns (the moved product in reactant atom order, the product Molecule to moved product atom mapping), or None if
    for no label mapping the correspondence is a symmetry operation giving the product bonding (up to borderline
    contacts, get_atom_bond_borderline_bonds)
    """
    for lm in get_atom_bond_label_maps(reactant_mol,product_mol):
        product_map = {pm:reactant_mol_to_atoms_map[rm] for pm,rm in lm.items()}
        to_reactant = {product_mol_to_atoms_map[pm]:r for pm,r in product_map.items()}
        moved = get_atom_bond_product_operation(reactant_atoms,product_atoms,to_reactant,tol=tol)
        if moved is not None and get_atom_bond_mismatches(moved,product_mol,product_map,margin=atom_bond_cutoff_margin) == ([],[]):
            return set_atom_bond_product_energy(moved,product_atoms),product_map
    return None

def get_atom_bond_aligned_product(reactant_atoms,product_atoms,reactant_mol,product_mol,tol=0.1,return_maps=False):
    """
    an optimized product structure moved onto the frame of a reactant structure by a symmetry operation of the slab, so
    configurations optimized once can be used for every reaction they are in even when they were not optimized next to
    each other (and for reactions between equivalent configurations, ex: vacancy diffusion, where the product is the
    reactant structure moved by a symmetry operation), when the atom mappings are not tracked (see
    get_atom_bond_tracked_aligned_product, which uses them)
    The product Molecule is placed relative to the reactant (get_atom_bond_product_slab_map), every isomorphism of the
    product Molecule onto product_atoms gives a correspondence between product and reactant atoms and the first
    whose symmetry operation (get_atom_bond_product_operation) gives the product bonding is applied to the whole
    product structure; the product structure's bonding is taken up to borderline contacts (get_atom_bond_matching_bonds)
    returns the moved product structure in reactant atom order (reactant constraints and cell, fixed atoms exactly at
    their reactant positions, the product energy if it has one), or None if no symmetry operation works; if
    return_maps, (moved product, reactant Molecule to reactant atom mapping, product Molecule to moved product atom
    mapping), or None
    """
    if len(reactant_atoms) != len(product_atoms) or sorted(reactant_atoms.get_chemical_symbols()) != sorted(product_atoms.get_chemical_symbols()):
        return None
    if len(get_fixed_atom_indices(reactant_atoms)) < 3:
        return None
    reactant_slab_mol = atoms_to_atom_bond_mol(reactant_atoms)
    placement,reactant_map = get_atom_bond_product_slab_map(reactant_mol,product_mol,reactant_atoms,reactant_slab_mol=reactant_slab_mol,
                                                            return_reactant_map=True) #product Molecule -> reactant atoms
    pmol = get_atom_bond_connectivity_mol(product_mol)
    for a in pmol.atoms:
        a.label = ""
    struct_bonds = get_atom_bond_matching_bonds(product_atoms,product_mol)
    if struct_bonds is None:
        return None
    struct_mol = make_atom_bond_mol(product_atoms.get_chemical_symbols(),struct_bonds)
    pinds = {a:i for i,a in enumerate(pmol.atoms)}
    sinds = {a:i for i,a in enumerate(struct_mol.atoms)}
    for iso in pmol.find_isomorphism(struct_mol,save_order=True):
        to_reactant = {sinds[sa]:placement[pinds[ma]] for ma,sa in iso.items()} #product atoms -> reactant atoms
        moved = get_atom_bond_product_operation(reactant_atoms,product_atoms,to_reactant,tol=tol,reactant_slab_mol=reactant_slab_mol)
        if moved is None or get_atom_bond_mismatches(moved,product_mol,placement,margin=atom_bond_cutoff_margin) != ([],[]):
            continue
        moved = set_atom_bond_product_energy(moved,product_atoms)
        return (moved,reactant_map,placement) if return_maps else moved
    return None

def get_atom_bond_configurations(path,mol,return_maps=False):
    """
    optimized structures of a configuration in path (path/<prefix>/<prefix>.xyz with a guess.json, see
    AtomBondConfigurationEstimate) whose atom-bond graph matches the atom-bond Molecule mol, up to borderline contacts
    (atoms_match_atom_bond_mol), returns a dictionary
    mapping each guess prefix to its xyz path and ase Atoms object
    if return_maps, mol must be the configuration's own Molecule (its info.json adjacency list, in that atom order) and
    each value also has the tracked mapping of mol's atoms onto the structure (get_atom_bond_configuration_map, from
    the guess's mol_to_atoms_map), None if it cannot be tracked
    """
    out = dict()
    if not os.path.isdir(path):
        return out
    for prefix in sorted(os.listdir(path)):
        xyz = os.path.join(path,prefix,prefix+".xyz")
        gfile = os.path.join(path,prefix,"guess.json")
        if os.path.exists(gfile) and os.path.exists(xyz):
            atoms = read(xyz)
            if atoms_match_atom_bond_mol(atoms,mol):
                if not return_maps:
                    out[prefix] = (xyz,atoms)
                    continue
                with open(gfile,"r") as f:
                    guess = json.load(f)
                m = guess.get("mol_to_atoms_map")
                m = get_atom_bond_configuration_map(atoms,mol,{int(k):int(v) for k,v in m.items()}) if m else None
                out[prefix] = (xyz,atoms,m)
    return out

def get_atom_bond_reaction_configuration_structures(path,mol,to_config=None):
    """
    the optimized structures of a configuration in path (get_atom_bond_configurations, against the configuration's own
    Molecule in path/info.json) with the tracked mapping of a reaction's reactant or product Molecule mol onto each: mol
    -> the configuration's Molecule (to_config, ex: the reaction's "<side>_configuration_map", or found by
    get_atom_bond_mol_map) -> the structure (the configuration guess's tracked mapping)
    returns a dictionary mapping each guess prefix to its xyz path, ase Atoms object and mapping (mol index -> structure
    index, None if it cannot be tracked)
    """
    with open(os.path.join(path,"info.json"),"r") as f:
        config_mol = atom_bond_mol_from_adjacency_list(json.load(f)["adjlist"])
    #no mapping if mol is not isomorphic to the configuration's Molecule (ex: a found reaction's IRC endpoint that
    #matched the configuration only up to borderline contacts)
    to_config = {int(k):int(v) for k,v in to_config.items()} if to_config else get_atom_bond_mol_map(mol,config_mol)
    return {prefix:(xyz,atoms,{m:cmap[to_config[m]] for m in to_config} if cmap is not None and to_config is not None else None)
            for prefix,(xyz,atoms,cmap) in get_atom_bond_configurations(path,config_mol,return_maps=True).items()}

def get_atom_bond_configuration_map(atoms,mol,mol_to_atoms_map):
    """
    the mapping of a configuration's Molecule mol onto its optimized structure atoms, tracked from the mapping of its
    guess (mol_to_atoms_map, Molecule index -> structure index; optimizing keeps the atom indices): that mapping if the
    structure still has mol's bonding through it, otherwise (the adsorbate moved to other metal atoms while keeping its
    bonding, ex: to the next site) the adsorbate (nonmetal) atoms keep their tracked atoms and the metal atoms are matched
    again (get_atom_bond_slab_map with the adsorbate atoms pinned), keeping as many of their tracked atoms as possible
    returns the mapping (Molecule index -> structure index), or None if the structure does not have mol's bonding with
    the adsorbate atoms where they were tracked; borderline contacts of the structure (get_atom_bond_borderline_bonds)
    are not compared
    """
    if get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map,margin=atom_bond_cutoff_margin) == ([],[]):
        return dict(mol_to_atoms_map)
    pins = {m:a for m,a in mol_to_atoms_map.items() if mol.atoms[m].element.symbol in nonmetal_symbols}
    try:
        candidates = get_atom_bond_slab_map(mol,atoms,initial_map=pins,return_all=True)
    except Exception:
        return None
    candidates = [c for c in candidates if len(c) == len(mol.atoms) and all(c.get(m) == a for m,a in pins.items())
                  and get_atom_bond_mismatches(atoms,mol,c,margin=atom_bond_cutoff_margin) == ([],[])]
    if not candidates:
        return None
    return max(candidates,key=lambda c: sum(c[m] == mol_to_atoms_map.get(m) for m in c))

def get_atom_bond_mol_map(mol,ref_mol):
    """
    mapping of the atoms of an atom-bond Molecule onto those of an isomorphic one (connectivity only, labels ignored),
    ex: a reaction's reactant onto the configuration it was identified with; isomorphisms differ only by 2D symmetry
    (automorphisms of ref_mol), the first is used; returns a dictionary mapping mol indices to ref_mol indices or None
    """
    m1,m2 = get_atom_bond_connectivity_mol(mol),get_atom_bond_connectivity_mol(ref_mol)
    for a in m1.atoms + m2.atoms:
        a.label = ""
    i1,i2 = {a:i for i,a in enumerate(m1.atoms)},{a:i for i,a in enumerate(m2.atoms)}
    isos = m1.find_isomorphism(m2,save_order=True)
    return {i1[a]:i2[b] for a,b in isos[0].items()} if isos else None

def get_atom_bond_starting_points(paths):
    """
    candidate starting structures for building configuration guesses from a list of paths, each an xyz file, a
    reference slab folder (slab.xyz, or slab_init.xyz if there is no slab.xyz), a configuration folder (info.json with
    the configuration's "adjlist", its optimized structures with that bonding are used, see get_atom_bond_configurations),
    a folder of configuration folders (ex: a PyntaConfiguration run's Configurations folder) or a run folder with a
    Configurations folder; paths that do not exist yet are skipped
    returns a list of (xyz path, ase Atoms object) without duplicates
    """
    out = []
    seen = set()
    def add(xyz,atoms):
        if xyz not in seen:
            seen.add(xyz)
            out.append((xyz,atoms))
    def add_configuration(d):
        with open(os.path.join(d,"info.json"),"r") as f:
            info = json.load(f)
        if "adjlist" in info.keys(): #transition state folders also have an info.json
            for xyz,atoms in get_atom_bond_configurations(d,atom_bond_mol_from_adjacency_list(info["adjlist"])).values():
                add(xyz,atoms)
    for p in paths:
        p = os.path.abspath(p)
        if os.path.isfile(p):
            add(p,read(p))
        elif os.path.isdir(p):
            slab_file = get_reference_slab_file(p)
            if slab_file is not None:
                add(slab_file,read(slab_file))
            if os.path.exists(os.path.join(p,"info.json")):
                add_configuration(p)
            folders = [p] + ([os.path.join(p,"Configurations")] if os.path.isdir(os.path.join(p,"Configurations")) else [])
            for folder in folders:
                for name in sorted(os.listdir(folder)):
                    if os.path.exists(os.path.join(folder,name,"info.json")):
                        add_configuration(os.path.join(folder,name))
    return out

def iter_referenceable_atom_bond_guesses(mol,starts,reference_slabs=None,guess_kwargs=None,slab_mols=None,max_rank=None,progress=None):
    """
    build 3D initial guesses of the atom-bond Molecule mol from starting points as the configuration estimates do:
    starts (list of (xyz path, ase Atoms object), see get_atom_bond_starting_points) are tried in the order of
    rank_atom_bond_starting_points and each guess is built with get_atom_bond_3D_initial_guess (guess_kwargs)
    yields (rank, xyz path, guess, problem) for each ranked start: guess is the (atoms, potentials, mol_to_atoms_map)
    tuple from get_atom_bond_3D_initial_guess, or None with problem saying why the start cannot be used (the guess
    could not be built or, if reference_slabs (ase Atoms objects) are given, does not have the frozen atoms and surface
    cell of one of them, see get_atom_bond_reference_problems)
    slab_mols: optional list of the starts' atom-bond Molecules, filled in as they are built so callers trying the same
        starts for several configurations build each only once
    max_rank: stop before the first start whose rank (its first five entries) is not better than max_rank's
    progress: optional function called with the xyz path of each start before it is mapped (ranked or built from)
    with reference_slabs, starts whose frozen atoms do not match any of them (atom_bond_frozen_atoms_match) are left out
    before ranking (a guess keeps the frozen atoms of its start, minus any it drops, so it could not match either, and
    ranking starts from unrelated slabs can be slow), they are yielded last with rank None
    """
    guess_kwargs = guess_kwargs if guess_kwargs else dict()
    if slab_mols is None:
        slab_mols = [None]*len(starts)
    usable = [k for k,(xyz,atoms) in enumerate(starts) if not reference_slabs or any(atom_bond_frozen_atoms_match(atoms,ref) for ref in reference_slabs)]
    dropped = [k for k in range(len(starts)) if k not in set(usable)]
    sub_mols = [slab_mols[k] for k in usable]
    rank_progress = (lambda ki: progress(starts[usable[ki]][0])) if progress is not None else None
    for rank,ki in rank_atom_bond_starting_points(mol,[starts[k][1] for k in usable],slab_mols=sub_mols,progress=rank_progress):
        k = usable[ki]
        slab_mols[k] = sub_mols[ki]
        if max_rank is not None and tuple(rank[:5]) >= tuple(max_rank[:5]):
            break
        xyz,start = starts[k]
        if progress is not None:
            progress(xyz)
        try:
            guess = get_atom_bond_3D_initial_guess(mol,start,slab_mol=slab_mols[k],**guess_kwargs)
        except Exception as e:
            yield rank,xyz,None,"could not build a guess ({})".format(e)
            continue
        problems = get_atom_bond_reference_problems(guess[0],reference_slabs) if reference_slabs else []
        yield rank,xyz,(None if problems else guess),("; ".join(problems) if problems else None)
    for k in dropped:
        yield None,starts[k][0],None,"its frozen atoms or surface cell do not match any reference slab"

def find_atom_bond_configuration_guesses(mol_adjlist,starting_points,reference_slab_dirs=None,guess_kwargs=None,max_num=1,exclude=(),
                                         max_rank=None,progress_file=None):
    """
    the starting point search of a configuration estimate with plain arguments, so it can run in its own process with a
    time limit (call_with_time_limit): up to max_num guesses of the configuration (atom-bond adjacency list mol_adjlist)
    from iter_referenceable_atom_bond_guesses over get_atom_bond_starting_points(starting_points) without the starts in
    exclude, referenced to the reference slab folders reference_slab_dirs (stopping at max_rank, see
    iter_referenceable_atom_bond_guesses)
    progress_file: if given, the xyz path of the start being mapped is written to it before each mapping, so a start
        the time limit stopped at is known
    returns the list of (rank, start xyz, guess atoms, potentials, mol_to_atoms_map) and the list of (start xyz, problem)
    of the starts skipped
    """
    mol = atom_bond_mol_from_adjacency_list(mol_adjlist)
    exclude = set(exclude)
    starts = [s for s in get_atom_bond_starting_points(starting_points) if s[0] not in exclude]
    refs = [read(get_reference_slab_file(d)) for d in reference_slab_dirs] if reference_slab_dirs else None
    def progress(xyz):
        with open(progress_file,"w") as f:
            f.write(xyz)
    guesses,skipped = [],[]
    for rank,xyz,result,problem in iter_referenceable_atom_bond_guesses(mol,starts,reference_slabs=refs,guess_kwargs=guess_kwargs,
                                                                       max_rank=max_rank,progress=progress if progress_file else None):
        if result is None:
            skipped.append((xyz,problem))
            continue
        guesses.append((rank,xyz)+tuple(result))
        if len(guesses) == max_num:
            break
    return guesses,skipped

def get_min_displacement_map(reactant_atoms,product_atoms):
    """
    mapping of product atoms onto reactant atoms of the same element minimizing the total (minimum image) distance
    between mapped atoms, returns a dictionary mapping product atom indices to reactant atom indices
    """
    from scipy.optimize import linear_sum_assignment
    out = dict()
    rsyms = np.array(reactant_atoms.get_chemical_symbols())
    psyms = np.array(product_atoms.get_chemical_symbols())
    for sym in set(psyms):
        pinds = np.where(psyms == sym)[0]
        rinds = np.where(rsyms == sym)[0]
        cost = np.array([np.linalg.norm(get_mic_vectors(reactant_atoms,reactant_atoms.positions[r],product_atoms.positions[pinds]),axis=1)
                         for r in rinds]).T
        rows,cols = linear_sum_assignment(cost)
        for a,b in zip(rows,cols):
            out[int(pinds[a])] = int(rinds[b])
    return out

def get_atom_bond_label_maps(reactant_mol,product_mol):
    """
    mappings of product atoms onto reactant atoms for labeled atom-bond Molecules of a reaction (see
    label_atom_bond_reaction): labeled atoms map to the atom with the same label and every bond not between two
    labeled atoms is in both, returns a list of dictionaries mapping product atom indices to reactant atom indices
    only the connectivity and labels are compared (the radicals, lone pairs and bond orders of the reacting atoms change
    when bonds break or form, ex: an O of adsorbed O2 and an adsorbed O atom)
    """
    def core(mol):
        c = get_atom_bond_connectivity_mol(mol)
        for bd in list(c.get_all_edges()):
            if bd.atom1.label and bd.atom2.label:
                c.remove_bond(bd)
        c.update_connectivity_values() #the copy keeps connectivity values cached by earlier isomorphism checks on mol
        return c
    rc,pc = core(reactant_mol),core(product_mol)
    rinds = {a:i for i,a in enumerate(rc.atoms)}
    pinds = {a:i for i,a in enumerate(pc.atoms)}
    isos = rc.find_isomorphism(pc,save_order=True,check_labels=True)
    return [{pinds[pa]:rinds[ra] for ra,pa in iso.items()} for iso in isos]

class HeuristicBondStretch:
    """
    transition state stretch factors (TS bond length / bond length where the bond exists) by the kind of bond:
    between two nonmetal atoms (default 1.41, the mean of the covalent bond branch of Pynta's TS SIDT), between a metal
    and a nonmetal atom (default 1.2) and between two metal atoms (default 1.2, about the stretch of the broken bond
    when an adatom hops through a bridge site)
    """
    def __init__(self,nonmetal=1.41,metal_nonmetal=1.2,metal=1.2):
        self.nonmetal = nonmetal
        self.metal_nonmetal = metal_nonmetal
        self.metal = metal

    def factor(self,kind):
        """the factor for a reacting atom pair kind ("metal-metal", "nonmetal-metal" or "nonmetal-nonmetal")"""
        return {"metal-metal":self.metal,"nonmetal-metal":self.metal_nonmetal,"nonmetal-nonmetal":self.nonmetal}[kind]

    def __call__(self,ts_mol,i,j,broken_pairs=None):
        nnonmetal = sum(ts_mol.atoms[k].element.symbol in nonmetal_symbols for k in (i,j))
        return self.factor(["metal-metal","nonmetal-metal","nonmetal-nonmetal"][nnonmetal])

class SIDTBondStretch:
    """
    transition state stretch factors from a stretch factor SIDT (load_atom_bond_stretch_sidt) evaluated on
    get_atom_bond_stretch_mol for each resonance form of the transition state Molecule (get_atom_bond_resonance_forms,
    as the tree is trained), the mean of the values of the forms whose evaluation matches a node with data, falling back
    to another stretch model (default HeuristicBondStretch) when no form does (evaluation fails, only the root node
    matches or the matched node has no data, rule num_data 0)
    log_value: if True the tree predicts log stretch factors, min_factor: smallest factor returned
    """
    def __init__(self,sidt,fallback=None,log_value=True,min_factor=1.0):
        self.sidt = sidt
        self.fallback = fallback if fallback is not None else HeuristicBondStretch()
        self.log_value = log_value
        self.min_factor = min_factor

    def __call__(self,ts_mol,i,j,broken_pairs):
        values = []
        for form in get_atom_bond_resonance_forms(ts_mol):
            try:
                value,node = self.sidt.evaluate(get_atom_bond_stretch_mol(form,i,j,broken_pairs),trace=True)
            except Exception as e:
                logging.warning("SIDT stretch evaluation failed ({}), using the fallback".format(e))
                continue
            if node != self.sidt.root.name and self.sidt.nodes[node].rule.num_data > 0:
                values.append(value)
        if not values:
            return self.fallback(ts_mol,i,j,broken_pairs)
        value = float(np.mean(values))
        factor = np.exp(value) if self.log_value else value
        return max(factor,self.min_factor)

#training data and tree for the atom-bond transition state stretch factor SIDT: the validated reactions (reactant,
#product and transition state geometries) are kept so the training data can be regenerated when the representation
#changes, atom_bond_ts_bond_factor_training.json holds the data built from them and atom_bond_TS_tree_nodes.json the tree
atom_bond_ts_reactions_path = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_TS_reactions")
atom_bond_ts_training_file = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_ts_bond_factor_training.json")
atom_bond_ts_tree_file = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_TS_tree_nodes.json")

def save_atom_bond_ts_reaction(name,reactant_atoms,product_atoms,ts_atoms,product_to_reactant_map,comment="",path=None,
                               software=None,software_kwargs=None,level_of_theory=None):
    """
    add a validated atom-bond reaction (reactant and product minima and the transition state connecting them, the
    transition state in reactant atom order) to the stretch factor SIDT reaction set with the mapping of its product
    atoms onto its reactant atoms, product_to_reactant_map (product index -> reactant index), which the caller has tracked
    (ex: the identity for the two IRC endpoints of one transition state, or the reaction's label mapping carried
    through the structures built from it); it is stored, never derived from the geometries, writes in path/name:
    reactant.xyz, product.xyz, ts.xyz: the geometries (positions, cell and fixed atoms only, no stale calculator data)
    reaction.yaml: the 2D representations (write_atom_bond_reaction_yaml): the labeled reactant and product atom-bond
        Molecules, the transition state Molecule (get_atom_bond_ts_mol) and product_to_reactant_map
    and adds the entry to path/reactions.json: the comment and, if software (an ASE calculator or a Pynta calculator
    name with software_kwargs) is given, single point energies of the reactant, transition state and product, the
    forward and reverse barriers and level_of_theory
    """
    m = {int(k):int(v) for k,v in product_to_reactant_map.items()}
    if sorted(m) != list(range(len(product_atoms))) or sorted(m.values()) != list(range(len(reactant_atoms))) or \
            any(product_atoms[p].symbol != reactant_atoms[r].symbol for p,r in m.items()) or \
            ts_atoms.get_chemical_symbols() != reactant_atoms.get_chemical_symbols():
        raise ValueError("product_to_reactant_map must map every product atom onto a reactant atom of the same element and "
                         "the transition state must be in reactant atom order")
    path = path if path is not None else atom_bond_ts_reactions_path
    os.makedirs(os.path.join(path,name),exist_ok=True)
    clean = {}
    for label,atoms in (("reactant",reactant_atoms),("product",product_atoms),("ts",ts_atoms)):
        a = Atoms(atoms.get_chemical_symbols(),positions=atoms.positions,cell=atoms.cell,pbc=atoms.pbc)
        a.set_constraint(FixAtoms(indices=sorted(get_fixed_atom_indices(atoms))))
        write(os.path.join(path,name,label+".xyz"),a)
        clean[label] = a
    rmol,pmol = atoms_to_atom_bond_mol(clean["reactant"]),atoms_to_atom_bond_mol(clean["product"])
    ts_mol = get_atom_bond_ts_mol(rmol,pmol,m)
    rmol,pmol = label_atom_bond_reaction(rmol,pmol,m)
    write_atom_bond_reaction_yaml(os.path.join(path,name,"reaction.yaml"),[{"reaction":name,"reactant":rmol,"product":pmol,
        "transition_state":ts_mol.to_adjacency_list(),"product_to_reactant_map":m}])
    entry = {"comment":comment}
    if software is not None:
        calc = get_atom_bond_calculator(software,software_kwargs)
        energies = {}
        for label,a in clean.items():
            b = a.copy(); b.calc = calc
            energies[label] = float(b.get_potential_energy())
        entry.update({"energies":energies,"barrier_forward":energies["ts"]-energies["reactant"],
                      "barrier_reverse":energies["ts"]-energies["product"],"level_of_theory":level_of_theory})
    index = os.path.join(path,"reactions.json")
    reactions = json.load(open(index)) if os.path.exists(index) else dict()
    reactions[name] = entry
    with open(index,"w") as f:
        json.dump(reactions,f,indent=1,sort_keys=True)

def update_atom_bond_ts_reactions(path=None,software=None,software_kwargs=None,level_of_theory=None):
    """
    rewrite every reaction of the stretch factor SIDT reaction set with save_atom_bond_ts_reaction (keeping its comment
    and stored product to reactant map), which cleans the geometry files, writes reaction.yaml and, with software,
    recomputes the energies and barriers
    """
    for name,(R,P,TS,entry) in read_atom_bond_ts_reactions(path).items():
        save_atom_bond_ts_reaction(name,R,P,TS,read_atom_bond_ts_reaction_map(name,path),comment=entry.get("comment",""),
                                   path=path,software=software,software_kwargs=software_kwargs,level_of_theory=level_of_theory)

def read_atom_bond_ts_reaction_map(name,path=None):
    """the stored product to reactant atom map of reaction name of the stretch factor SIDT reaction set"""
    path = path if path is not None else atom_bond_ts_reactions_path
    rxn = read_atom_bond_reaction_yaml(os.path.join(path,name,"reaction.yaml"))[0]
    return {int(k):int(v) for k,v in rxn["product_to_reactant_map"].items()}

def read_atom_bond_ts_reactions(path=None):
    """
    the stretch factor SIDT reaction set saved with save_atom_bond_ts_reaction
    returns a dictionary mapping reaction names to (reactant, product, transition state, entry) tuples
    """
    path = path if path is not None else atom_bond_ts_reactions_path
    reactions = json.load(open(os.path.join(path,"reactions.json")))
    return {name:tuple(read(os.path.join(path,name,label+".xyz")) for label in ("reactant","product","ts"))+(entry,)
            for name,entry in reactions.items()}

def get_atom_bond_stretch_data(reactant_atoms,product_atoms,ts_atoms,product_to_reactant_map,reaction=""):
    """
    stretch factor training data from a validated transition state (in reactant atom order) with the tracked mapping of
    the product atoms onto the reactant atoms (see save_atom_bond_ts_reaction): for each bond broken or formed, the
    Molecule the SIDT is evaluated on (get_atom_bond_stretch_mol, as an adjacency list with its atom types) and the
    value ln(TS length / length where the bond exists)
    returns a list of dictionaries
    """
    m = product_to_reactant_map
    rmol,pmol = atoms_to_atom_bond_mol(reactant_atoms),atoms_to_atom_bond_mol(product_atoms)
    ts_mol = get_atom_bond_ts_mol(rmol,pmol,m)
    forms = get_atom_bond_resonance_forms(ts_mol)
    formed,kept,broken = get_atom_bond_changes(pmol,rmol,m)
    to_r = lambda b: tuple(sorted((m[b[0]],m[b[1]])))
    broken_pairs = {to_r(b) for b in broken}
    out = []
    for pairs,is_broken in ((broken,True),(formed,False)):
        for b in sorted(pairs):
            i,j = to_r(b)
            d = reactant_atoms.get_distance(i,j,mic=True) if is_broken else product_atoms.get_distance(b[0],b[1],mic=True)
            factor = ts_atoms.get_distance(i,j,mic=True)/d
            mols = []
            for form in forms:
                mol = get_atom_bond_stretch_mol(form,i,j,broken_pairs)
                if not any(mol.copy(deep=True).is_isomorphic(m.copy(deep=True),check_labels=True) for m in mols):
                    mols.append(mol)
            for mol in mols:
                out.append({"value":float(np.log(factor)),"mol":mol.to_adjacency_list(),"atomtypes":[a.atomtype.label for a in mol.atoms],
                            "reaction":reaction,"bond":[int(i),int(j)],"elements":reactant_atoms[i].symbol+"-"+reactant_atoms[j].symbol,
                            "kind":"broken" if is_broken else "formed","factor":float(factor),"weight":1.0/len(mols)})
    return out

def write_atom_bond_stretch_training_data(path=None,out_file=None):
    """
    build the stretch factor training data (get_atom_bond_stretch_data) for every reaction in the reaction set and
    write it to out_file (default atom_bond_ts_training_file), returns the data
    """
    data = []
    for name,(R,P,TS,entry) in sorted(read_atom_bond_ts_reactions(path).items()):
        data.extend(get_atom_bond_stretch_data(R,P,TS,read_atom_bond_ts_reaction_map(name,path),reaction=name))
    with open(out_file if out_file is not None else atom_bond_ts_training_file,"w") as f:
        json.dump(data,f,indent=1)
    return data

def get_atom_bond_stretch_datums(data):
    """
    pysidt Datums (value ln stretch factor) from stretch factor training data, symmetry equivalent bonds of a reaction
    (isomorphic labeled Molecules, which no extension can split) merged into one datum with their weighted mean value
    and the sum of their weights (an entry's "weight", 1 if it has none; resonance forms of one bond share a weight of 1)
    """
    datums,groups = [],[]
    for d in data:
        mol = Molecule().from_adjacency_list(d["mol"],check_consistency=False,raise_atomtype_exception=False,raise_charge_exception=False)
        for a,t in zip(mol.atoms,d["atomtypes"]):
            a.atomtype = ATOMTYPES[t]
        set_atom_bond_coordination(mol) #as get_atom_bond_stretch_mol does for prediction
        for datum,members in zip(datums,groups):
            if members[0]["reaction"] == d["reaction"] and mol.copy(deep=True).is_isomorphic(datum.mol.copy(deep=True),check_labels=True):
                members.append(d)
                break
        else:
            datums.append(Datum(mol,d["value"]))
            groups.append([d])
    for datum,members in zip(datums,groups):
        weights = [d.get("weight",1.0) for d in members]
        datum.value = float(np.average([d["value"] for d in members],weights=weights))
        datum.weight = float(sum(weights))
        datum.reaction = members[0]["reaction"]
    return datums

def get_atom_bond_metal_atomtypes():
    """labels of the molecule atom types of the metal elements (Li is treated as an adsorbate atom, as in Pynta)"""
    from ase.data import chemical_symbols
    return [x for x in chemical_symbols[1:] if x in ATOMTYPES and x not in nonmetal_symbols and x != "Li"]

class AtomBondStretchSIDT(SubgraphIsomorphicDecisionTree):
    """single evaluation SIDT for transition state stretch factors, adding fit_tree (refitting node values)"""

    def fit_tree(self, data=None):
        """
        refit the rule of every node keeping the tree structure (ex: to a subset of the training data for
        leave-one-reaction-out, which for a large tree approximates regrowing it on the subset at a small fraction of
        the cost): each node gets the weighted mean of the data matching it, including its descendants' data
        (PySIDT v1.1.0's single evaluation fit_tree, removed from SubgraphIsomorphicDecisionTree on later branches),
        except that nodes no datum matches get their parent's value with num_data 0, so SIDTBondStretch falls back
        for them as it does for nodes trained without data
        """
        if data:
            self.clear_data()
            self.root.items = data[:]
            self.descend_training_from_top(only_specific_match=False)
        for node in sorted(self.nodes.values(),key=lambda x: x.depth):
            node.rule = None
            if node.parent is None and len(node.items) == 1:   # fit_node would take the uncertainty from the parent
                node.rule = Rule(value=node.items[0].value,uncertainty=0.0,num_data=1)
            elif node.items:
                self.fit_node(node,skip_val=True)
        self.fill_empty_rules()

    def fill_empty_rules(self):
        """nodes without a rule (no data) get their parent's value with num_data 0, so SIDTBondStretch falls back"""
        for node in sorted(self.nodes.values(),key=lambda x: x.depth):
            if node.rule is None:
                parent = node.parent.rule
                node.rule = Rule(value=parent.value,uncertainty=parent.uncertainty,num_data=0,comment="no data")

def make_atom_bond_stretch_sidt(datums,metals="columns",ncoord_groups=((0,),(1,),(2,),(3,),(4,),(5,6),(7,),(8,),(9,),(10,11,12))):
    """
    the stretch factor SIDT (not yet trained): the root (any reacting bond) is split by the kinds of the two reacting
    atoms (metal-metal, nonmetal-metal, nonmetal-nonmetal), extensions may add atoms labeled "*o" (opposite side
    reacting partners), specify the adsorbate atom types in the data (by element) and with metals="columns" also
    metal atom types by periodic table column (with very few reactions per metal, column splits tend to stand in for
    reaction identity and metals="generic" does better), and specify atoms' coordination numbers (non-reacting bonds,
    set_atom_bond_coordination) in the groups of ncoord_groups present in the data, ex: a metal atom at a step edge (7)
    or on a (111) terrace (9), or an adsorbate atom keeping 0, 1, 2 or 3 bonds
    """
    metal_types = get_atom_bond_metal_atomtypes()
    atomtypes = sorted({a.atomtype.label for d in datums for a in d.mol.atoms})
    bond_orders = sorted({b.order for d in datums for b in d.mol.get_all_edges()})
    ncoords = {a.props["Ncoord"] for d in datums for a in d.mol.atoms if "Ncoord" in a.props}
    r_ncoord = [g for g in ([[x for x in grp if x in ncoords] for grp in ncoord_groups]) if g]
    M = "[%s]"%",".join(metal_types)
    N = "[H,C,N,O,S,Si,P,F,Cl,Br,I]"
    root_splits = [Group().from_adjacency_list("1 * %s u0 {2,R}\n2 * %s u0 {1,R}\n"%(a,b)) for a,b in ((M,M),(N,M),(N,N))]
    #adsorbate atom types by element, the generic element type for elements without specific types in the data
    ext_types = [[t for t in atomtypes if t not in metal_types and t[0] == el and not t.startswith("Cl")] or [el] for el in "CNOH"]
    if metals == "columns":
        ext_types = [["Fe","Ru","Os"],["Co","Rh","Ir"],["Ni","Pd","Pt"],["Cu","Ag","Au"]] + ext_types
    tree = AtomBondStretchSIDT(
        root_group=Group().from_adjacency_list("1 * R u0 {2,R}\n2 * R u0 {1,R}\n"),
        initial_root_splits=root_splits,
        r=[[ATOMTYPES[x] for x in sub] for sub in ext_types],
        r_bonds=bond_orders,
        r_un=[0],
        r_ncoord=r_ncoord or None,
        r_label=["","*o"],
        n_strucs_min=1,
        iter_max=2,
        iter_item_cap=100,
        reverse_extension_generation_allowed=False,  #the reverse generator needs Group.get_relevant_cycles
    )
    return tree

def get_atom_bond_stretch_pair_kind(datum):
    """the kinds of the two reacting atoms of a stretch factor datum: metal-metal, nonmetal-metal or nonmetal-nonmetal"""
    stars = [a.element.symbol for a in datum.mol.atoms if a.label == "*"]
    return ["metal-metal","nonmetal-metal","nonmetal-nonmetal"][sum(x in nonmetal_symbols for x in stars)]

def split_atom_bond_stretch_validation(datums,validation_fraction=0.15,seed=0):
    """
    split stretch factor datums into training and validation sets by reaction (every datum of a reaction on the same
    side, so validation measures prediction for new reactions), keeping every reacting atom pair kind in the training
    set, returns (training datums, validation datums, validation reaction names)
    """
    rng = np.random.default_rng(seed)
    reactions = sorted({d.reaction for d in datums})
    val = set(rng.choice(reactions,size=max(1,int(round(validation_fraction*len(reactions)))),replace=False))
    kinds = lambda rxns: {get_atom_bond_stretch_pair_kind(d) for d in datums if d.reaction in rxns}
    for k in kinds(reactions) - kinds(set(reactions)-val):   # a kind only in validation: move one of its reactions back
        val.discard(next(r for r in sorted(val) if k in kinds({r})))
    return [d for d in datums if d.reaction not in val],[d for d in datums if d.reaction in val],sorted(val)

def train_atom_bond_stretch_sidt(data=None,metals="columns",out_file=None,max_nodes_fraction=0.8,validation_fraction=None,
                                 seeds=(0,)):
    """
    train the stretch factor SIDT on stretch factor training data (default: read from atom_bond_ts_training_file)
    by default the tree is grown to max_nodes_fraction times the number of training datums (after merging symmetry
    equivalent bonds, see get_atom_bond_stretch_datums), a good size for SIDTs when there is too little data to choose
    the size by validation
    if validation_fraction, the tree size is instead chosen by validation and the returned tree is grown on all the data to
    that size: for each seed, that fraction of the reactions is held out (split_atom_bond_stretch_validation) and a
    tree grown on the rest is pruned to the size with the lowest validation error (PySIDT's postpruning during
    generate_tree), then a tree is grown on all the data with max_nodes set to the median of those sizes (with sparse
    data, growing the used tree on every reaction is better than keeping the structure grown without the held-out ones)
    nodes without data (ex: nonmetal-nonmetal until such reactions are added) keep their parent's value with num_data 0
    so SIDTBondStretch falls back for them, writes the tree to out_file if given, returns the tree, with
    tree.validation = list of (seed, validation reactions, pruned size, best validation MAE, heuristic MAE on them)
    """
    if data is None:
        data = json.load(open(atom_bond_ts_training_file))
    datums = get_atom_bond_stretch_datums(data)
    validation = []
    if validation_fraction:
        h = HeuristicBondStretch()
        heur = lambda d: np.log(h.factor(get_atom_bond_stretch_pair_kind(d)))
        for seed in seeds:
            train,val,val_rxns = split_atom_bond_stretch_validation(datums,validation_fraction,seed)
            if not val:
                continue
            vtree = make_atom_bond_stretch_sidt(datums,metals=metals)
            vtree.generate_tree(data=train,validation_set=val)
            validation.append((seed,val_rxns,len(vtree.nodes),float(vtree.min_val_error),float(np.mean([abs(heur(d)-d.value) for d in val]))))
            logging.info("validation seed {0}: pruned to {1} nodes, MAE {2:.3f} (heuristic {3:.3f})".format(seed,*validation[-1][2:]))
    tree = make_atom_bond_stretch_sidt(datums,metals=metals)
    if validation:
        tree.max_nodes = int(np.median([v[2] for v in validation]))
    elif max_nodes_fraction:
        tree.max_nodes = int(max_nodes_fraction*len(datums))
    tree.generate_tree(data=datums)
    tree.validation = validation
    tree.fill_empty_rules()
    if out_file is not None:
        write_nodes(tree,out_file)
    return tree

def load_atom_bond_stretch_sidt(tree_file=None):
    """the trained stretch factor SIDT (default atom_bond_ts_tree_file), ready for SIDTBondStretch"""
    return AtomBondStretchSIDT(nodes=read_nodes(tree_file if tree_file is not None else atom_bond_ts_tree_file),r_label=["","*o"])

def get_atom_bond_interpolation(reactant_atoms,product_atoms,product_to_reactant_map,interpolation=0.5,method="idpp",
                                nimages=9,seed=0):
    """
    geometry between a reactant and a product (reactant atom order, reactant constraints) at fraction interpolation
    (0 the reactant, 1 the product): method "linear" interpolates positions (minimum image displacements), "idpp"
    relaxes a band of nimages images with ASE's image dependent pair potential, which bends paths of atoms that would
    pass through each other (ex: two atoms exchanging places), and returns the image closest to interpolation, the
    band's middle images get a small random displacement (seed) so exactly head on exchanges are not stuck
    """
    from ase.mep.neb import NEB, idpp_interpolate
    start = reactant_atoms.copy()
    start.set_constraint(FixAtoms(indices=sorted(get_fixed_atom_indices(reactant_atoms))))
    end = start.copy()
    end.set_constraint(start.constraints)
    for p,r in product_to_reactant_map.items():
        end.positions[r] = reactant_atoms.positions[r] + get_mic_vectors(reactant_atoms,reactant_atoms.positions[r],[product_atoms.positions[p]])[0]
    if method == "linear":
        atoms = start.copy(); atoms.set_constraint(start.constraints)
        atoms.positions = start.positions + interpolation*(end.positions-start.positions)
        return atoms
    images = [start] + [start.copy() for _ in range(nimages-2)] + [end]
    for im in images[1:-1]:
        im.set_constraint(start.constraints)
    NEB(images).interpolate(method="linear")
    rng = np.random.default_rng(seed)
    free = [i for i in range(len(start)) if i not in get_fixed_atom_indices(reactant_atoms)]
    for im in images[1:-1]:
        im.positions[free] += rng.normal(scale=0.01,size=(len(free),3))
    idpp_interpolate(images,traj=None,log=None,fmax=0.05,steps=500,mic=True)
    k = int(round(interpolation*(nimages-1)))
    atoms = images[k].copy(); atoms.set_constraint(start.constraints)
    return atoms

def get_atom_bond_ts_guess(reactant_atoms,product_atoms,product_to_reactant_map,stretch_model=None,k_bond=100.0,
                           k_retention=10.0,k_nonbonded=1.0,retention_skin=0.4,repulsion_skin=0.7,interpolation=0.5,
                           interpolation_method="idpp"):
    """
    Generate a transition state guess and the potentials for the harmonically forced optimization between a reactant
    and a product geometry (optimized minima with the same atoms) mapped by product_to_reactant_map (see
    get_atom_bond_reaction_map). The guess is in reactant atom order.

    Like Pynta's site based TS guesses, every bond broken or formed in the reaction is pulled by a harmonic potential
    (k_bond) toward its transition state length, its length in the configuration where it exists (reactant for broken
    bonds, product for formed bonds) times the stretch factor from stretch_model (default HeuristicBondStretch, see
    SIDTBondStretch). Bonds in both are held within bonding distance by one sided retention potentials and other atoms
    are kept from bonding by a weak nonbonded repulsion. The starting geometry is between the reactant and product
    (interpolation 0 is the reactant, 1 the product, see get_atom_bond_interpolation for interpolation_method).

    Returns:
        atoms: ase Atoms object with the starting geometry (reactant constraints)
        potentials: dictionary of potentials for optimize_atom_bond_ts_guess (keyword arguments for SpringCalculator)
        ts_mol: 2D transition state Molecule (get_atom_bond_ts_mol)
        reacting_bonds: list of dictionaries for each broken or formed bond (reactant indices "ind1","ind2", "broken",
            the length where the bond exists "d", the stretch factor "factor" and the transition state length "deq")
    """
    stretch_model = stretch_model if stretch_model is not None else HeuristicBondStretch()
    reactant_mol = atoms_to_atom_bond_mol(reactant_atoms)
    product_mol = atoms_to_atom_bond_mol(product_atoms)
    ts_mol = get_atom_bond_ts_mol(reactant_mol,product_mol,product_to_reactant_map)
    formed,kept,broken = get_atom_bond_changes(product_mol,reactant_mol,product_to_reactant_map)
    p2r = product_to_reactant_map

    atoms = get_atom_bond_interpolation(reactant_atoms,product_atoms,product_to_reactant_map,interpolation=interpolation,
                                        method=interpolation_method)

    reacting_bonds = []
    broken_pairs = {tuple(sorted((p2r[a],p2r[b]))) for a,b in broken}
    for pairs,is_broken in [(broken,True),(formed,False)]:
        for pi,pj in sorted(pairs):
            i,j = sorted((p2r[pi],p2r[pj]))
            d = reactant_atoms.get_distance(i,j,mic=True) if is_broken else product_atoms.get_distance(pi,pj,mic=True)
            factor = float(stretch_model(ts_mol,i,j,broken_pairs=broken_pairs))
            reacting_bonds.append({"ind1":int(i),"ind2":int(j),"broken":is_broken,"d":float(d),"factor":factor,"deq":float(factor*d)})

    radii = lambda i,j: covalent_radii[reactant_atoms.numbers[i]] + covalent_radii[reactant_atoms.numbers[j]]
    kept_r = sorted(tuple(sorted((p2r[a],p2r[b]))) for a,b in kept)
    potentials = {"atom_bond_potentials":[{"ind1":b["ind1"],"ind2":b["ind2"],"k":k_bond,"deq":b["deq"]} for b in reacting_bonds],
                  "atom_repulsion_potentials":[],
                  "atom_retention_potentials":[{"ind1":int(i),"ind2":int(j),"k":k_retention,"dmax":float(radii(i,j)+retention_skin)} for i,j in kept_r],
                  "nonbonded_repulsion":{"k":k_nonbonded,"repulsion_skin":repulsion_skin,
                                         "bonded_pairs":[[int(i),int(j)] for i,j in kept_r] + [[b["ind1"],b["ind2"]] for b in reacting_bonds]}}
    return atoms,potentials,ts_mol,reacting_bonds

def optimize_atom_bond_ts_guess(atoms,potentials,software="MACECalculator",software_kwargs=None,fmax=0.05,steps=500,
                                opt_method="BFGS",trajectory=None):
    """
    harmonically forced optimization of a transition state guess from get_atom_bond_ts_guess with a (machine learning)
    interpotential plus its potentials (the reacting bonds stay pulled toward their transition state lengths)
    returns the optimized ase Atoms object and the remaining spring energy
    """
    return optimize_atom_bond_3D_initial_guess(atoms,potentials,software=software,software_kwargs=software_kwargs,fmax=fmax,
                                               steps=steps,opt_method=opt_method,trajectory=trajectory,guard_rails=False)

def get_atom_bond_calculator(software,software_kwargs=None):
    """an ASE calculator from a pynta software name and keyword arguments, or a calculator object passed through"""
    if isinstance(software,str):
        return to_ase_software(software,software_kwargs if software_kwargs else dict())
    return software

def get_atom_bond_reaction_displacement(reactant_atoms,product_atoms,product_to_reactant_map):
    """
    minimum image displacement of each atom from the reactant to the product geometry, in reactant atom order
    """
    disp = np.zeros((len(reactant_atoms),3))
    for p,r in product_to_reactant_map.items():
        disp[r] = get_mic_vectors(reactant_atoms,reactant_atoms.positions[r],[product_atoms.positions[p]])[0]
    return disp

def get_atom_bond_irc_dx(atoms,displacement,step=0.1):
    """
    Sella IRC step (mass weighted, A amu^0.5): step times the square root of the effective mass of the reactant to
    product displacement (get_atom_bond_reaction_displacement), sum(m |d|^2)/sum(|d|^2), so the atoms that move take
    steps of about step A. Pynta's dx of 0.1 (the same for H) moves a metal atom about 0.01 A per step: in MACE runs
    IRCs of moving metal atoms then often ended at the same minimum on both sides and took 2-4 times the force calls
    """
    d2 = np.sum(np.asarray(displacement)**2,axis=1)
    return float(step*np.sqrt(np.sum(atoms.get_masses()*d2)/np.sum(d2)))

def optimize_atom_bond_ts(guess,software="MACECalculator",software_kwargs=None,fmax=0.05,steps=500,trajectory=None):
    """
    optimize a transition state guess to a first order saddle point with Sella
    returns the optimized ase Atoms object (with the constraints of guess) and whether the optimization converged
    """
    from sella import Sella
    ts = guess.copy()
    ts.set_constraint(guess.constraints)
    ts.calc = get_atom_bond_calculator(software,software_kwargs)
    converged = Sella(ts,order=1,trajectory=trajectory,logfile=None).run(fmax=fmax,steps=steps)
    return ts,bool(converged)

def get_atom_bond_neb_ts_guess(reactant_atoms,product_atoms,software="MACECalculator",software_kwargs=None,nimages=7,k=0.1,
                               interpolation="idpp",method="improvedtangent",relax_fmax=0.5,relax_steps=100,fmax=0.1,steps=150,
                               trajectory=None):
    """
    transition state guess from an ASE nudged elastic band between the reactant and product structures (same atoms in the
    same order, ex: the aligned product of AtomBondTSEstimate) with software (the harmonic level of theory): nimages
    intermediate images interpolated with minimum image displacements (interpolation "idpp" or "linear") and the
    reactant's constraints, relaxed as a regular band to relax_fmax and then with the climbing image to fmax (FIRE,
    spring constant k, tangent method), all images share one calculator, in MACE runs the climbing image bands that
    converged took up to ~140 steps and none of those that did not converge in 300 steps gave a valid TS so steps is kept low
    returns the highest energy intermediate image (with the reactant's constraints) and a dictionary with the image
    energies relative to the reactant ("energies", including both ends), the index of the highest ("highest_image"),
    whether the climbing image band converged ("converged") and the optimizer steps taken ("steps")
    """
    from ase.mep import NEB
    from ase.optimize import FIRE
    from ase.calculators.singlepoint import SinglePointCalculator
    calc = get_atom_bond_calculator(software,software_kwargs)
    ends = []
    for a in (reactant_atoms,product_atoms):
        end = a.copy()
        end.set_constraint(reactant_atoms.constraints)
        end.calc = calc
        end.calc = SinglePointCalculator(end,energy=end.get_potential_energy(),forces=end.get_forces(apply_constraint=False))
        ends.append(end)
    images = [ends[0]]
    for _ in range(nimages):
        image = ends[0].copy()
        image.set_constraint(reactant_atoms.constraints)
        image.calc = calc
        images.append(image)
    images.append(ends[1])
    nsteps = 0
    neb = NEB(images,k=k,climb=False,method=method,allow_shared_calculator=True)
    neb.interpolate(interpolation,mic=True,apply_constraint=False)
    opt = FIRE(neb,trajectory=trajectory,logfile=None)
    opt.run(fmax=relax_fmax,steps=relax_steps)
    nsteps += opt.nsteps
    neb.climb = True
    opt = FIRE(neb,trajectory=trajectory,append_trajectory=True,logfile=None) if trajectory else FIRE(neb,logfile=None)
    converged = opt.run(fmax=fmax,steps=steps)
    nsteps += opt.nsteps
    energies = [float(E) for E in neb.energies] #of the last band evaluated, the ends included
    E0 = energies[0]
    highest = 1+int(np.argmax(energies[1:-1]))
    ts = images[highest].copy()
    ts.set_constraint(reactant_atoms.constraints)
    return ts,{"energies": [float(E-E0) for E in energies], "highest_image": highest, "converged": bool(converged), "steps": int(nsteps)}

def get_atom_bond_vib_hessian(atoms,vib_path):
    """
    the Cartesian Hessian (3N x 3N, eV/A^2) of atoms from vibrations computed for every atom not fixed by its FixAtoms
    constraints (vib_path, a <label>_vib.json written by vibrations_firework), the fixed atoms get 1 eV/A^2 on the
    diagonal (Sella projects their directions out), raises ValueError if the Hessian does not cover exactly the free atoms
    """
    fixed = get_fixed_atom_indices(atoms)
    inds = [i for i in range(len(atoms)) if i not in fixed]
    with open(vib_path,"r") as f:
        Hf = np.asarray(json.load(f)["hessian"])
    if Hf.size != (3*len(inds))**2:
        raise ValueError("the vibrations in {} do not cover the {} free atoms".format(vib_path,len(inds)))
    cart = np.array([3*i+k for i in inds for k in range(3)])
    H = np.eye(3*len(atoms))
    H[np.ix_(cart,cart)] = Hf.reshape(len(cart),len(cart))
    return H

def get_atom_bond_hessian_imaginary_mode(atoms,hessian):
    """
    the lowest eigenvalue lambda (eV/(A^2 amu), negative at a saddle point) and normalized eigenvector v (3N) of the
    mass weighted Hessian M^-1/2 hessian M^-1/2 (hessian: 3N x 3N, eV/A^2, see get_atom_bond_vib_hessian)
    """
    m = np.repeat(atoms.get_masses(),3)
    w,V = np.linalg.eigh(np.asarray(hessian)/np.sqrt(np.outer(m,m)))
    return w[0],V[:,0]

def get_atom_bond_mode_irc_dx(atoms,hessian,step=0.1):
    """
    Sella IRC step (mass weighted, A amu^0.5) giving a step of about step A for the atoms that move along the imaginary
    mode v (get_atom_bond_hessian_imaginary_mode): step times the square root of the mode's reduced mass 1/sum(v_i^2/m_i).
    Unlike the effective mass of the reactant to product displacement (get_atom_bond_irc_dx) it is light when a light
    atom moves at the saddle point while heavier atoms rearrange elsewhere along the reaction (ex: H transfer with metal
    relaxation), where a step sized for the whole reaction overshoots
    """
    v = get_atom_bond_hessian_imaginary_mode(atoms,hessian)[1]
    return float(step*np.sqrt(1.0/np.sum(v**2/np.repeat(atoms.get_masses(),3))))

def get_atom_bond_saddle_newton_shift(atoms,hessian,forces):
    """
    Cartesian displacement (N x 3, A) moving atoms to the maximum of the quadratic model of the energy along its
    imaginary mode: in mass weighted coordinates q = M^1/2 x, with the mass weighted gradient g = -M^-1/2 forces and the
    lowest eigenvalue lambda < 0 and eigenvector v of the mass weighted Hessian (get_atom_bond_hessian_imaginary_mode), the step
    is -(v.g/lambda) v (a Newton step restricted to the imaginary mode). An optimized saddle point is off the true saddle
    along a soft imaginary mode by |v.g|/|lambda|, often more than an IRC step, and then both IRCs from it go downhill
    to the same side
    hessian: 3N x 3N (eV/A^2, see get_atom_bond_vib_hessian), forces: N x 3 (eV/A, zero on fixed atoms)
    """
    w,v = get_atom_bond_hessian_imaginary_mode(atoms,hessian)
    if w >= 0:
        return np.zeros((len(atoms),3))
    m = np.repeat(atoms.get_masses(),3)
    g = -np.asarray(forces).ravel()/np.sqrt(m)
    return (-(v@g)/w*v/np.sqrt(m)).reshape(-1,3)

def get_atom_bond_hessian_mode_displacement(atoms,hessian):
    """
    the imaginary mode of hessian (3N x 3N, eV/A^2, see get_atom_bond_vib_hessian) as Cartesian atom displacements
    (N x 3, M^-1/2 v for the lowest eigenvector v of the mass weighted Hessian, get_atom_bond_hessian_imaginary_mode)
    scaled so the largest atom displacement is 1 A
    """
    v = get_atom_bond_hessian_imaginary_mode(atoms,hessian)[1]
    d = (v/np.sqrt(np.repeat(atoms.get_masses(),3))).reshape(-1,3)
    return d/np.linalg.norm(d,axis=1).max()

def get_atom_bond_lowest_curvature(atoms,calc,start=None,iterations=15,delta=0.005,seed=0):
    """
    estimate of the lowest vibrational mode of atoms (its free atoms, those not fixed by its FixAtoms constraints) by
    Lanczos iterations on the mass weighted Hessian with finite difference Hessian-vector products (central differences
    of the forces of calc with the largest atom displacement delta, A: two force calls per iteration, with full
    reorthogonalization), started from start (N x 3 Cartesian displacements, ex: a transition state's imaginary mode)
    or a random vector (seed); the estimate converges from above, so a negative value means the structure is not a
    minimum
    returns the frequency (cm^-1, negative for an imaginary mode) and the mode as Cartesian displacements (N x 3,
    largest atom displacement 1 A)
    """
    free = [i for i in range(len(atoms)) if i not in get_fixed_atom_indices(atoms)]
    cart = np.array([3*i+k for i in free for k in range(3)])
    m = np.repeat(atoms.get_masses(),3)[cart]
    a = atoms.copy()
    a.set_constraint()
    a.calc = calc
    x0 = a.positions.copy()
    def to_cart(v):
        d = np.zeros(3*len(a))
        d[cart] = v/np.sqrt(m)
        return d.reshape(-1,3)
    def hv(v):
        d = to_cart(v)
        s = delta/np.linalg.norm(d,axis=1).max()
        a.positions = x0+s*d
        fp = a.get_forces().ravel()[cart]
        a.positions = x0-s*d
        fm = a.get_forces().ravel()[cart]
        a.positions = x0
        return -(fp-fm)/(2*s)/np.sqrt(m)
    v = np.asarray(start).ravel()[cart]*np.sqrt(m) if start is not None else np.zeros(len(cart))
    if np.linalg.norm(v) < 1e-8:
        v = np.random.default_rng(seed).normal(size=len(cart))
    V = [v/np.linalg.norm(v)]
    alphas,betas = [],[]
    for k in range(min(iterations,len(cart))):
        w = hv(V[-1])
        alphas.append(V[-1]@w)
        for u in V: #full reorthogonalization
            w = w-(u@w)*u
        beta = np.linalg.norm(w)
        if beta < 1e-10 or k == min(iterations,len(cart))-1:
            break
        betas.append(beta)
        V.append(w/beta)
    T = np.diag(alphas)+np.diag(betas[:len(alphas)-1],1)+np.diag(betas[:len(alphas)-1],-1)
    theta,y = np.linalg.eigh(T)
    mode = to_cart(np.array(V[:len(alphas)]).T@y[:,0])
    #eV/(A^2 amu) to cm^-1 (as in ase.vibrations)
    freq = float(np.sign(theta[0])*np.sqrt(abs(theta[0])*units._e*1e20/units._amu)/(2*np.pi*units._c*100))
    return freq,mode/np.linalg.norm(mode,axis=1).max()

def run_atom_bond_ts_ircs(ts,dx=0.1,software="MACECalculator",software_kwargs=None,eta=1e-4,gamma=0.4,fmax=0.1,steps=70,
                          relax_fmax=0.02,relax_steps=1000,trajectory_prefix=None,hessian=None,configurations=(),
                          saddle_energy=0.01,saddle_displacement=0.1,saddle_pushes=(0.15,0.3,0.6),min_imaginary_frequency=3.0,
                          curvature_push=0.1,max_pushes=4,curvature_iterations=15,lower_max_displacement=0.5,lower_max_energy=0.1,
                          path_images=8,path_tol=0.002):
    """
    forward and reverse IRCs from a transition state with Sella (dx, eta, gamma, fmax and steps as in Pynta's IRC task,
    MolecularIRC, see get_atom_bond_irc_dx for a step for moving metal atoms) with the constraints of ts
    an IRC endpoint with the bonding of one of configurations (optimized structures with energies in the atom order of
    ts, ex: the target reactant and product, compared by get_atom_bond_mismatches_permuted) is taken to be that
    configuration (its structure and energy, computed if it has none, info["configuration"] its index) in the atom order
    of the endpoint, any other endpoint is relaxed to a minimum
    (relax_fmax, tight enough that bonds near the bonding cutoff settle before the endpoints are compared) with the
    constraints of ts and then taken to be one of configurations if it is that configuration up to metal-metal bonds
    flipped by surface relaxation (atom_bond_configurations_match)
    if hessian (3N x 3N, see get_atom_bond_vib_hessian) is given Sella starts each IRC from it instead of estimating the
    initial Hessian (and so the direction off the saddle) iteratively, and the IRCs start from ts moved to the saddle
    along its imaginary mode (get_atom_bond_saddle_newton_shift, with the forces ts carries, or computed if it has none)
    with hessian, a relaxed endpoint that is not one of configurations must be a minimum: on a soft imaginary mode the
    forces near the saddle are under fmax and relax_fmax, so an IRC can stop after a step or two and its relaxation stay
    on the saddle, or on a flat ridge further along. An endpoint less than saddle_energy (eV) below ts or with no atom
    moved more than saddle_displacement (A) from ts is relaxed again from ts displaced along the imaginary mode
    (get_atom_bond_hessian_mode_displacement) by each of saddle_pushes (A, largest atom displacement) in turn until it
    leaves the saddle, to the side opposite the other IRC if that one moved along the mode, otherwise to the side this
    IRC moved (forward +, reverse - if neither moved); any other endpoint whose lowest mode (get_atom_bond_lowest_curvature,
    curvature_iterations started from the imaginary mode) is imaginary by more than min_imaginary_frequency (cm^-1) is
    relaxed again from itself displaced along that mode by curvature_push (doubled on each such push, to the side away
    from ts, the other side if that does not lower the energy). This repeats, up to max_pushes times, until the endpoint
    is a minimum, however shallow, so a real intermediate just below the saddle is kept. info["irc_fallback"] describes
    the pushes (None if none) and info["lowest_frequency"] is the endpoint's lowest mode (cm^-1, None if not checked)
    a relaxed endpoint more than 0.01 eV lower in energy than the configuration it matches, or, if it is a minimum, lower
    than one of configurations by at most lower_max_energy with every atom within lower_max_displacement and only
    metal-metal bonds differing (a slab settling into a lower minimum around the same adsorbate bonding,
    atom_bond_configurations_match with lower_max_energy), is taken to be a better relaxation of that configuration, keeping its own structure and energy with info["lower_variant"] its energy below the
    configuration (eV), only if the energy falls monotonically (within path_tol, eV) along the straight line from the
    configuration to it (path_images single points), so no barrier separates them; otherwise it is another configuration
    returns the forward and reverse endpoints (ase Atoms objects), each with the number of IRC steps taken in
    info["irc_steps"] and the largest atom displacement of the saddle correction in info["saddle_shift"]
    """
    from sella import IRC
    from ase.calculators.singlepoint import SinglePointCalculator
    calc = get_atom_bond_calculator(software,software_kwargs)
    shift = np.zeros((len(ts),3))
    if hessian is not None:
        try:
            forces = ts.get_forces()
        except RuntimeError: #no stored forces
            b = ts.copy()
            b.set_constraint(ts.constraints)
            b.calc = calc
            forces = b.get_forces()
        shift = get_atom_bond_saddle_newton_shift(ts,hessian,forces)
    start = ts.positions+shift

    def relax(positions):
        end = ts.copy()
        end.positions = positions
        end.calc = calc
        end.set_constraint(ts.constraints)
        name_to_ase_opt("BFGS")(end,logfile=None).run(fmax=relax_fmax,steps=relax_steps)
        #keep this end's own energy and forces: the calculator is shared, so it holds the results of the last structure it saw
        end.calc = SinglePointCalculator(end,energy=end.get_potential_energy(),forces=end.get_forces(apply_constraint=False))
        return end

    ircs = []
    for direction in ("forward","reverse"):
        a = ts.copy()
        a.set_constraint(ts.constraints)
        a.positions = start
        a.calc = calc
        traj = trajectory_prefix+"_irc_"+direction+".traj" if trajectory_prefix else None
        extra = {"hessian_function": lambda atoms: np.array(hessian)} if hessian is not None else dict()
        irc = IRC(a,trajectory=traj,dx=dx,eta=eta,gamma=gamma,logfile=None,**extra)
        try:
            irc.run(fmax=fmax,steps=steps,direction=direction)
        except Exception as e:
            logging.warning("{} IRC failed: {}".format(direction,e))
        ircs.append((direction,a,irc.nsteps))

    if hessian is not None:
        mode = get_atom_bond_hessian_mode_displacement(ts,hessian)
        unit = mode/np.linalg.norm(mode)
        moved = {direction: float(np.vdot(a.positions-start,unit)) for direction,a,_ in ircs}
        try:
            Ets = ts.get_potential_energy()
        except RuntimeError: #a structure saved without its energy
            b = ts.copy()
            b.calc = calc
            Ets = b.get_potential_energy()
    def on_saddle(end):
        D,_ = find_mic(end.positions-ts.positions,ts.cell,ts.pbc)
        return Ets-end.get_potential_energy() < saddle_energy or np.linalg.norm(D,axis=1).max() < saddle_displacement

    def lower_variant(end,candidates):
        """the index of a configuration of candidates end is a better relaxation of (lower in energy, with no barrier between them) and its energy below it"""
        for k in candidates:
            c = configurations[k]
            try:
                if end.get_potential_energy() > c.get_potential_energy()-1e-2:
                    continue
            except RuntimeError: #a structure saved without its energy
                continue
            m = get_min_displacement_map(c,end)
            ref = c[[m[i] for i in range(len(end))]]
            D,_ = find_mic(end.positions-ref.positions,ts.cell,ts.pbc)
            path = ref.copy()
            path.calc = calc
            energies = []
            for x in np.linspace(0.0,1.0,path_images+2)[1:-1]:
                path.positions = ref.positions+x*D
                energies.append(path.get_potential_energy())
            energies = [c.get_potential_energy()]+energies+[end.get_potential_energy()]
            if all(e2 <= e1+path_tol for e1,e2 in zip(energies[:-1],energies[1:])):
                return k,float(energies[0]-energies[-1])
        return None

    ends = []
    for direction,a,nsteps in ircs:
        match = [k for k,c in enumerate(configurations) if get_atom_bond_mismatches_permuted(a,c) == 0]
        end = a
        pushes,lowest,lower = [],None,None
        if not match:
            end = relax(a.positions)
            match = [k for k,c in enumerate(configurations) if atom_bond_configurations_match(end,c)]
            n_curvature = 0
            while hessian is not None and not match and len(pushes) < max_pushes:
                if on_saddle(end):
                    if not saddle_pushes:
                        break
                    other,own = moved["reverse" if direction == "forward" else "forward"],moved[direction]
                    sign = -np.sign(other) if abs(other) > 0.05 else (np.sign(own) if abs(own) > 0.05 else (1.0 if direction == "forward" else -1.0))
                    for disp in saddle_pushes:
                        b = relax(start+sign*disp*mode)
                        if not on_saddle(b):
                            break
                    pushes.append("saddle {:.2f}".format(disp))
                    end,lowest = b,None
                    if on_saddle(end):
                        break
                else:
                    lowest,cmode = get_atom_bond_lowest_curvature(end,calc,start=mode,iterations=curvature_iterations)
                    if lowest >= -min_imaginary_frequency:
                        break
                    disp = curvature_push*2**n_curvature
                    n_curvature += 1
                    D,_ = find_mic(end.positions-ts.positions,ts.cell,ts.pbc)
                    sign = 1.0 if np.vdot(cmode,D) >= 0 else -1.0
                    b = relax(end.positions+sign*disp*cmode)
                    if b.get_potential_energy() > end.get_potential_energy()-1e-4:
                        b = relax(end.positions-sign*disp*cmode)
                    pushes.append("curvature {:.1f} {:.2f}".format(lowest,disp))
                    end,lowest = b,None
                match = [k for k,c in enumerate(configurations) if atom_bond_configurations_match(end,c)]
            if hessian is not None and not match and lowest is None and not on_saddle(end):
                lowest = get_atom_bond_lowest_curvature(end,calc,start=mode,iterations=curvature_iterations)[0]
            if match: #the configuration, or a lower energy relaxation of it with the same bonding
                lower = lower_variant(end,match[:1])
            elif lowest is None or lowest >= -min_imaginary_frequency:
                lower = lower_variant(end,[k for k,c in enumerate(configurations) if atom_bond_configurations_match(end,c,
                                           lower_max_displacement=lower_max_displacement,lower_max_energy=lower_max_energy)])
        if lower is not None: #a better relaxation of a configuration: keep it
            end.info["configuration"] = lower[0]
        elif match:
            #the configuration's structure in the atom order of this endpoint (and so of ts): identical atoms the IRC has
            #exchanged (ex: two H of a CH3) keep the indices the IRC gave them
            ref = configurations[match[0]]
            m = get_min_displacement_map(ref,end)
            end = ref[[m[i] for i in range(len(end))]]
            try:
                energy = ref.get_potential_energy()
            except RuntimeError: #a structure saved without its energy
                end.calc = calc
                energy = end.get_potential_energy()
            end.calc = SinglePointCalculator(end,energy=energy)
            end.info["configuration"] = match[0]
        end.set_constraint(ts.constraints)
        end.info["irc_steps"] = nsteps
        end.info["saddle_shift"] = float(np.linalg.norm(shift,axis=1).max())
        end.info["irc_fallback"] = "; ".join(pushes) if pushes else None
        end.info["lowest_frequency"] = lowest
        end.info["lower_variant"] = lower[1] if lower is not None else None
        ends.append(end)
    return ends[0],ends[1]

def get_atom_bond_mismatches_permuted(atoms,ref_atoms):
    """
    number of atom-bond graph bonds that differ between atoms and ref_atoms after mapping atoms onto ref_atoms by
    get_min_displacement_map, so configurations that differ only by which of several identical atoms sits where
    (ex: a neighbor moved into a vacancy) are the same
    """
    m = get_min_displacement_map(ref_atoms,atoms)
    bonds = {tuple(sorted((m[i],m[j]))) for i,j in get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms))}
    return len(bonds ^ get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(ref_atoms)))

def atom_bond_configurations_match(atoms,ref_atoms,max_displacement=0.2,max_energy=0.01,lower_max_displacement=0.5,
                                   lower_max_energy=0.0):
    """
    whether atoms is the configuration ref_atoms: no atom-bond graph bonds differ (get_atom_bond_mismatches_permuted),
    or only metal-metal bonds and borderline contacts of either structure (get_atom_bond_borderline_bonds) differ, which
    can flip on surface relaxation alone when a distance is near the bonding cutoff, and the structures are the same, every atom within max_displacement (Angstrom, minimum image
    after mapping atoms onto ref_atoms by get_min_displacement_map) and, if both have energies, the energies within
    max_energy (eV), or, if lower_max_energy > 0 (off by default: a lower structure may be a separate minimum,
    see run_atom_bond_ts_ircs), atoms is a better relaxation of ref_atoms: lower in energy by at most lower_max_energy with
    every atom within lower_max_displacement (a slab settling into a lower minimum around the same adsorbate bonding;
    well short of a metal atom hop, so vacancy and adatom moves, also only metal-metal bond changes, stay different
    configurations, and a structure higher in energy, which may be an intermediate, still has to be within
    max_displacement and max_energy)
    """
    m = get_min_displacement_map(ref_atoms,atoms)
    bonds = {tuple(sorted((m[i],m[j]))) for i,j in get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms))}
    diff = bonds ^ get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(ref_atoms))
    if not diff:
        return True
    syms = ref_atoms.get_chemical_symbols()
    borderline = {tuple(sorted((m[i],m[j]))) for i,j in get_atom_bond_borderline_bonds(atoms)} | set(get_atom_bond_borderline_bonds(ref_atoms))
    if any((syms[i] in nonmetal_symbols or syms[j] in nonmetal_symbols) and (i,j) not in borderline for i,j in diff):
        return False
    d,_ = find_mic(atoms.positions[list(m)]-ref_atoms.positions[list(m.values())],ref_atoms.cell,ref_atoms.pbc)
    disp = np.linalg.norm(d,axis=1).max()
    try:
        dE = atoms.get_potential_energy()-ref_atoms.get_potential_energy()
    except RuntimeError: #a structure without an energy
        return bool(disp <= max_displacement)
    return bool((disp <= max_displacement and abs(dE) <= max_energy) or (disp <= lower_max_displacement and -lower_max_energy <= dE < 0 and lower_max_energy > 0))

def validate_atom_bond_ts(forward_end,reverse_end,reactant_atoms,product_atoms,lower_variants=None,lower_max_displacement=0.5,
                          lower_max_energy=0.1):
    """
    check whether the IRC endpoints of a transition state are the reactant and the product
    endpoints are compared by their atom-bond graphs after mapping their atoms onto the reactant or product geometry by
    minimum displacement (atom_bond_configurations_match, which also matches an endpoint that differs only by metal-metal
    bonds flipped by surface relaxation), so an endpoint with identical atoms exchanged still matches, but an endpoint with the same bonding at a different (ex: symmetry equivalent) place does not, which is
    reported separately ("isomorphic_to")
    endpoints that are not the reactant and product themselves still validate the transition state if they are
    symmetry equivalent copies of them: one endpoint is isomorphic to the reactant, the other to the product, and they
    are not the same configuration, ex: the saddle connects the reactant to the product configuration at an equivalent
    place, which may be a different path between the two configurations than the target reaction
    returns a dictionary with, for each endpoint ("forward", "reverse"), the number of bond mismatches with the reactant
    and product, which it matches ("reactant", "product" or None) and which it is isomorphic to, whether both endpoints
    are the same configuration ("same_endpoints", which can happen from a Sella bug), "exact": one endpoint is the
    reactant and the other the product, "symmetry_equivalent": the endpoints are symmetry equivalent copies of the
    reactant and product (only when not exact), "equivalent_reaction": the endpoints are the reactant and product or the
    target reaction at an equivalent place (atom_bond_reactions_equivalent: the same bonds break and form) and "valid":
    exact or symmetry_equivalent
    an endpoint matching neither is often an intermediate (the reaction happens in more than one step), which can be
    checked by searching for transition states between it and the reactant and product
    lower_variants: dictionary of "forward"/"reverse" to whether run_atom_bond_ts_ircs found that endpoint to be a better
    relaxation of a configuration with no barrier between them (its info["lower_variant"]), which may then match the
    reactant or product lower in energy by up to lower_max_energy with atoms within lower_max_displacement
    """
    rmol = atoms_to_atom_bond_mol(reactant_atoms)
    pmol = atoms_to_atom_bond_mol(product_atoms)
    out = dict()
    matches = []
    for label,end in [("forward",forward_end),("reverse",reverse_end)]:
        nr = get_atom_bond_mismatches_permuted(end,reactant_atoms)
        np_ = get_atom_bond_mismatches_permuted(end,product_atoms)
        kw = {"lower_max_displacement": lower_max_displacement,"lower_max_energy": lower_max_energy} if lower_variants and lower_variants.get(label) else dict()
        match = "reactant" if atom_bond_configurations_match(end,reactant_atoms,**kw) else \
            ("product" if atom_bond_configurations_match(end,product_atoms,**kw) else None)
        #only which atoms are bonded matters, not the bond orders (the resonance form chosen for each structure), up to
        #the endpoint's borderline contacts
        iso = [name for name,mol in [("reactant",rmol),("product",pmol)] if atoms_match_atom_bond_mol(end,mol)]
        matches.append(match)
        out[label] = {"reactant_mismatches":nr,"product_mismatches":np_,"matches":match,"isomorphic_to":iso}
    out["same_endpoints"] = atom_bond_configurations_match(forward_end,reverse_end)
    out["exact"] = sorted(m for m in matches if m) == ["product","reactant"]
    fi,ri = out["forward"]["isomorphic_to"],out["reverse"]["isomorphic_to"]
    out["symmetry_equivalent"] = not out["exact"] and not out["same_endpoints"] and \
        (("reactant" in fi and "product" in ri) or ("product" in fi and "reactant" in ri))
    out["equivalent_reaction"] = out["exact"] or (out["symmetry_equivalent"] and (
        ("reactant" in fi and "product" in ri and atom_bond_reactions_equivalent(forward_end,reverse_end,reactant_atoms,product_atoms)) or
        ("product" in fi and "reactant" in ri and atom_bond_reactions_equivalent(reverse_end,forward_end,reactant_atoms,product_atoms))))
    out["valid"] = out["exact"] or out["symmetry_equivalent"]
    return out

def get_atom_bond_reaction_mol(atoms1,atoms2):
    """
    atom-bond Molecule of the change from atoms1 to atoms2 (same atoms in the same order): every bond of either, single
    if it is in both, double if only in atoms1 (broken) and triple if only in atoms2 (formed)
    """
    b1 = get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms1,bond_orders=False))
    b2 = get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(atoms2,bond_orders=False))
    mol = make_atom_bond_mol(atoms1.get_chemical_symbols(),[])
    for i,j in b1 | b2:
        mol.add_bond(Bond(mol.atoms[i],mol.atoms[j],1.0 if (i,j) in b1 and (i,j) in b2 else (2.0 if (i,j) in b1 else 3.0)))
    return mol

def atom_bond_reactions_equivalent(reactant1,product1,reactant2,product2):
    """
    whether the reaction reactant1 -> product1 is the reaction reactant2 -> product2 (each pair with its atoms in the same
    order) up to symmetry: one mapping of the atoms takes the bonds that are kept, broken and formed in one onto those
    of the other (get_atom_bond_reaction_mol), ex: the same hop at an equivalent site; the two endpoints matching the
    reactant and product separately is not enough, since a different reaction can connect the same two configurations
    """
    m1,m2 = get_atom_bond_reaction_mol(reactant1,product1),get_atom_bond_reaction_mol(reactant2,product2)
    def counts(mol):
        return sorted(a.element.symbol for a in mol.atoms),sorted(bd.order for bd in mol.get_all_edges())
    if counts(m1) != counts(m2):
        return False
    return m1.is_isomorphic(m2,strict=True)

def get_atom_bond_imaginary_mode(mode_traj):
    """
    the imaginary mode displacement of each atom (N x 3, unnormalized) from the animated mode trajectory written by the
    vibrations fireworks (vib.0.traj), the difference between its frames 15 and 16 as in Pynta's validate_TS_geometry
    """
    tr = Trajectory(mode_traj) if isinstance(mode_traj,str) else mode_traj
    a,b = tr[15],tr[16]
    D,_ = find_mic(b.positions-a.positions,a.cell,a.pbc)
    return D

def validate_atom_bond_ts_geometry(ts,mode,reactant_atoms,product_atoms,min_reaction_bond_alignment=0.7,max_fixed_bond_alignment=0.4):
    """
    Pynta's direct check of a transition state geometry and imaginary mode (validate_TS_geometry) on the atom-bond
    graphs, for transition states whose IRCs do not show they connect the reactant and product:
    1) the TS 2D representation, the bonds of ts with the reaction bonds (the bonds that differ between the reactant and
    product, which have the same atom order as ts) added, has the connectivity of the target, the reactant bonds with the
    reaction bonds added
    2) the imaginary mode (N x 3, get_atom_bond_imaginary_mode) stretches the reaction bonds and not the others: the
    alignment of a bond, the number of reaction bonds times the overlap of the normalized mode with the normalized
    stretch of the bond, is above min_reaction_bond_alignment for every reaction bond and below max_fixed_bond_alignment
    for every other bond of the TS 2D representation, bonds between two fixed atoms are left out
    returns a dictionary with "valid" (both), "struct_match", "missing_bonds" and "extra_bonds" (non reaction bonds of
    the target missing from ts and the reverse), "alignment_valid", "reaction_bond_alignments" and
    "fixed_bond_alignments" ([i,j,alignment] lists)
    """
    rb = get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(reactant_atoms,bond_orders=False))
    pb = get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(product_atoms,bond_orders=False))
    reacting = rb ^ pb
    target = rb | pb
    ts2d = get_atom_bond_mol_bonds(atoms_to_atom_bond_mol(ts,bond_orders=False)) | reacting
    syms = ts.get_chemical_symbols()
    struct_match = ts2d == target or atom_bond_mols_isomorphic(make_atom_bond_mol(syms,ts2d),make_atom_bond_mol(syms,target))

    v = np.asarray(mode,dtype=float).flatten()
    v /= np.linalg.norm(v)
    fixed = set(get_fixed_atom_indices(ts))
    reaction_alignments,fixed_alignments = [],[]
    for i,j in sorted(ts2d):
        if i in fixed and j in fixed:
            continue
        vb = np.zeros((len(ts),3))
        vb[j] = ts.get_distance(i,j,mic=True,vector=True)
        vb[i] = -vb[j]
        alignment = len(reacting)*abs(np.dot(v,vb.flatten()/np.linalg.norm(vb)))
        (reaction_alignments if (i,j) in reacting else fixed_alignments).append([i,j,float(alignment)])
    alignment_valid = all(a > min_reaction_bond_alignment for _,_,a in reaction_alignments) and \
        all(a < max_fixed_bond_alignment for _,_,a in fixed_alignments)
    return {"valid": bool(struct_match and alignment_valid), "struct_match": bool(struct_match),
            "missing_bonds": sorted(target - ts2d), "extra_bonds": sorted(ts2d - target), "alignment_valid": bool(alignment_valid),
            "reaction_bond_alignments": reaction_alignments, "fixed_bond_alignments": fixed_alignments}

def validate_atom_bond_ts_result(validation,ts,mode,reactant_atoms,product_atoms,irc_concern_len=8,**geometry_kwargs):
    """
    Pynta's transition state validation (validate_TS) for an atom-bond transition state with IRC validation validation
    (validate_atom_bond_ts, with "irc_steps"): the transition state is valid if its IRC endpoints are the reactant and
    product or a symmetry equivalent copy of them, or, if an IRC is short (fewer than irc_concern_len steps) or both end
    at the same target configuration (or a symmetry equivalent copy of it), if its geometry and imaginary mode pass
    validate_atom_bond_ts_geometry (geometry_kwargs are passed to it)
    returns a copy of validation with "valid" updated and "validated_by" ("irc", "irc_symmetry_equivalent",
    "ts_geometry" or None), "short_irc", "same_side" and "ts_geometry" (the geometry check, when it was run)
    """
    out = deepcopy(validation)
    steps = validation.get("irc_steps")
    out["short_irc"] = bool(steps) and None not in steps.values() and min(steps.values()) < irc_concern_len
    targets = [({validation[s]["matches"]} | set(validation[s]["isomorphic_to"])) - {None} for s in ("forward","reverse")]
    out["same_side"] = bool(targets[0] & targets[1])
    if validation["valid"]:
        out["validated_by"] = "irc_symmetry_equivalent" if validation.get("symmetry_equivalent") else "irc"
    elif out["short_irc"] or out["same_side"]:
        out["ts_geometry"] = validate_atom_bond_ts_geometry(ts,mode,reactant_atoms,product_atoms,**geometry_kwargs)
        out["valid"] = out["ts_geometry"]["valid"]
        out["validated_by"] = "ts_geometry" if out["valid"] else None
    else:
        out["validated_by"] = None
    return out

def run_and_validate_atom_bond_ts_ircs(ts,reactant_atoms,product_atoms,software="MACECalculator",software_kwargs=None,
                                       product_to_reactant_map=None,step=0.1,dx_scales=(1.0,),**irc_kwargs):
    """
    IRCs from a transition state (run_atom_bond_ts_ircs) validated against the reactant and product
    (validate_atom_bond_ts), with an IRC step giving the moving atoms steps of about step A, from the imaginary mode
    (get_atom_bond_mode_irc_dx) if irc_kwargs has the "hessian", otherwise from the reactant to product displacement
    (get_atom_bond_irc_dx), scaled by each of dx_scales in turn until the endpoints are the reactant and product. By
    default the IRCs run once: in MACE runs a different step rarely validated
    a failed transition state, and when it did the IRCs from the other step were mostly a relaxation from the saddle
    into the target basin rather than a path. IRC endpoints with the bonding of the reactant or product are taken to be
    them (run_atom_bond_ts_ircs configurations), so those need energies.
    irc_kwargs are passed to run_atom_bond_ts_ircs
    returns the forward and reverse endpoints and the validation (with the "dx" used, the "irc_steps" of each IRC and the
    largest atom displacement of the saddle correction, "saddle_shift") of
    the first valid attempt, or of the last attempt if none is valid
    """
    if irc_kwargs.get("hessian") is not None:
        dx0 = get_atom_bond_mode_irc_dx(ts,irc_kwargs["hessian"],step=step)
    else:
        m = product_to_reactant_map if product_to_reactant_map is not None else get_atom_bond_reaction_map(reactant_atoms,product_atoms)
        dx0 = get_atom_bond_irc_dx(reactant_atoms,get_atom_bond_reaction_displacement(reactant_atoms,product_atoms,m),step=step)
    for scale in dx_scales:
        forward,reverse = run_atom_bond_ts_ircs(ts,dx0*scale,software=software,software_kwargs=software_kwargs,
                                                configurations=(reactant_atoms,product_atoms),**irc_kwargs)
        lower = {"forward": forward.info.get("lower_variant"), "reverse": reverse.info.get("lower_variant")}
        v = validate_atom_bond_ts(forward,reverse,reactant_atoms,product_atoms,lower_variants=lower)
        v["dx"] = dx0*scale
        v["irc_steps"] = {"forward": forward.info.get("irc_steps"), "reverse": reverse.info.get("irc_steps")}
        v["saddle_shift"] = forward.info.get("saddle_shift")
        v["irc_fallback"] = {"forward": forward.info.get("irc_fallback"), "reverse": reverse.info.get("irc_fallback")}
        v["lower_variant"] = lower
        v["lowest_frequency"] = {"forward": forward.info.get("lowest_frequency"), "reverse": reverse.info.get("lowest_frequency")}
        if v["valid"]:
            break
    return forward,reverse,v

def check_atom_bond_found_reaction(ts,forward_end,reverse_end,frequencies,imaginary_tol=1.0e-3):
    """
    whether a transition state (with its energy) whose IRCs did not give its target reaction is still a saddle point
    for the reaction between its own relaxed IRC endpoints (with their energies, same atoms in the same order): it has
    an imaginary frequency (frequencies in cm^-1, complex or strings of complex numbers; the mode itself is not checked,
    the IRCs show what it connects) and its endpoints are different configurations (atom_bond_configurations_match)
    returns a dictionary with "found" (both), "imaginary_frequencies" (cm^-1), "same_endpoints", "barrier_forward" and
    "barrier_reverse" (eV, from the forward and the reverse endpoint, for information)
    """
    imag = sorted([abs(complex(f).imag) for f in frequencies if abs(complex(f).imag) > imaginary_tol],reverse=True)
    E = ts.get_potential_energy()
    bf,br = float(E-forward_end.get_potential_energy()),float(E-reverse_end.get_potential_energy())
    same = atom_bond_configurations_match(forward_end,reverse_end)
    return {"found": len(imag) > 0 and not same, "imaginary_frequencies": imag, "same_endpoints": bool(same),
            "barrier_forward": bf, "barrier_reverse": br}
