from molecule.molecule import Molecule, Bond
import yaml
import json
from ase.io import read, write
from ase import Atoms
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
    """
    mol = Molecule().from_adjacency_list(adjlist,check_consistency=False,raise_atomtype_exception=False,raise_charge_exception=False)
    return resolve_atom_bond_mol_bond_orders(get_atom_bond_connectivity_mol(mol))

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

def get_atom_bond_stretch_mol(ts_mol,i,j,broken_pairs):
    """
    the Molecule an SIDT predicting the stretch factor of reacting bond i-j is evaluated on: a copy of the transition
    state Molecule from get_atom_bond_ts_mol with i and j labeled "*", every atom with a reacting bond to i or j of the
    opposite kind (formed if i-j is broken, broken if i-j is formed) labeled "*o" and every other label cleared
    broken_pairs: set of sorted (i,j) reactant index pairs of the broken bonds
    """
    mol = ts_mol.copy(deep=True)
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
    whether two mapped atom-bond reactions are the same reaction (their transition state Molecules are isomorphic)
    """
    ts1 = get_atom_bond_ts_mol(reactant_mol1,product_mol1,map1)
    ts2 = get_atom_bond_ts_mol(reactant_mol2,product_mol2,map2)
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
    """
    def core(mol):
        c = mol.copy(deep=True)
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
    get_atom_bond_stretch_mol, falling back to another stretch model (default HeuristicBondStretch) when evaluation
    fails, when only the root node matches or when the matched node has no data (rule num_data 0)
    log_value: if True the tree predicts log stretch factors, min_factor: smallest factor returned
    """
    def __init__(self,sidt,fallback=None,log_value=True,min_factor=1.0):
        self.sidt = sidt
        self.fallback = fallback if fallback is not None else HeuristicBondStretch()
        self.log_value = log_value
        self.min_factor = min_factor

    def __call__(self,ts_mol,i,j,broken_pairs):
        try:
            value,node = self.sidt.evaluate(get_atom_bond_stretch_mol(ts_mol,i,j,broken_pairs),trace=True)
        except Exception as e:
            logging.warning("SIDT stretch evaluation failed ({}), using the fallback".format(e))
            return self.fallback(ts_mol,i,j,broken_pairs)
        if node == self.sidt.root.name or self.sidt.nodes[node].rule.num_data == 0:
            return self.fallback(ts_mol,i,j,broken_pairs)
        factor = np.exp(value) if self.log_value else value
        return max(factor,self.min_factor)

#training data and tree for the atom-bond transition state stretch factor SIDT: the validated reactions (reactant,
#product and transition state geometries) are kept so the training data can be regenerated when the representation
#changes, atom_bond_ts_bond_factor_training.json holds the data built from them and atom_bond_TS_tree_nodes.json the tree
atom_bond_ts_reactions_path = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_TS_reactions")
atom_bond_ts_training_file = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_ts_bond_factor_training.json")
atom_bond_ts_tree_file = os.path.join(os.path.split(pynta.models.__file__)[0],"atom_bond_TS_tree_nodes.json")

def save_atom_bond_ts_reaction(name,reactant_atoms,product_atoms,ts_atoms,comment="",path=None,software=None,
                               software_kwargs=None,level_of_theory=None):
    """
    add a validated atom-bond reaction (reactant and product minima and the transition state connecting them, all in
    the same atom order) to the stretch factor SIDT reaction set, writes in path/name:
    reactant.xyz, product.xyz, ts.xyz: the geometries (positions, cell and fixed atoms only, no stale calculator data)
    reaction.yaml: the 2D representations (write_atom_bond_reaction_yaml): the labeled reactant and product atom-bond
        Molecules, the transition state Molecule (get_atom_bond_ts_mol) and the product to reactant atom map
    and adds the entry to path/reactions.json: the comment and, if software (an ASE calculator or a Pynta calculator
    name with software_kwargs) is given, single point energies of the reactant, transition state and product, the
    forward and reverse barriers and level_of_theory
    """
    path = path if path is not None else atom_bond_ts_reactions_path
    os.makedirs(os.path.join(path,name),exist_ok=True)
    clean = {}
    for label,atoms in (("reactant",reactant_atoms),("product",product_atoms),("ts",ts_atoms)):
        a = Atoms(atoms.get_chemical_symbols(),positions=atoms.positions,cell=atoms.cell,pbc=atoms.pbc)
        a.set_constraint(FixAtoms(indices=sorted(get_fixed_atom_indices(atoms))))
        write(os.path.join(path,name,label+".xyz"),a)
        clean[label] = a
    m = get_atom_bond_reaction_map(clean["reactant"],clean["product"])
    rmol,pmol = atoms_to_atom_bond_mol(clean["reactant"]),atoms_to_atom_bond_mol(clean["product"])
    ts_mol = get_atom_bond_ts_mol(rmol,pmol,m)
    rmol,pmol = label_atom_bond_reaction(rmol,pmol,m)
    write_atom_bond_reaction_yaml(os.path.join(path,name,"reaction.yaml"),[{"reaction":name,"reactant":rmol,"product":pmol,
        "transition_state":ts_mol.to_adjacency_list(),"product_to_reactant_map":{int(k):int(v) for k,v in m.items()}}])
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
    rewrite every reaction of the stretch factor SIDT reaction set with save_atom_bond_ts_reaction (keeping its comment),
    which cleans the geometry files, writes reaction.yaml and, with software, recomputes the energies and barriers
    """
    for name,(R,P,TS,entry) in read_atom_bond_ts_reactions(path).items():
        save_atom_bond_ts_reaction(name,R,P,TS,comment=entry.get("comment",""),path=path,software=software,
                                   software_kwargs=software_kwargs,level_of_theory=level_of_theory)

def read_atom_bond_ts_reactions(path=None):
    """
    the stretch factor SIDT reaction set saved with save_atom_bond_ts_reaction
    returns a dictionary mapping reaction names to (reactant, product, transition state, entry) tuples
    """
    path = path if path is not None else atom_bond_ts_reactions_path
    reactions = json.load(open(os.path.join(path,"reactions.json")))
    return {name:tuple(read(os.path.join(path,name,label+".xyz")) for label in ("reactant","product","ts"))+(entry,)
            for name,entry in reactions.items()}

def get_atom_bond_stretch_data(reactant_atoms,product_atoms,ts_atoms,reaction=""):
    """
    stretch factor training data from a validated transition state: for each bond broken or formed, the Molecule the
    SIDT is evaluated on (get_atom_bond_stretch_mol, as an adjacency list with its atom types) and the value
    ln(TS length / length where the bond exists)
    returns a list of dictionaries
    """
    m = get_atom_bond_reaction_map(reactant_atoms,product_atoms)
    rmol,pmol = atoms_to_atom_bond_mol(reactant_atoms),atoms_to_atom_bond_mol(product_atoms)
    ts_mol = get_atom_bond_ts_mol(rmol,pmol,m)
    formed,kept,broken = get_atom_bond_changes(pmol,rmol,m)
    to_r = lambda b: tuple(sorted((m[b[0]],m[b[1]])))
    broken_pairs = {to_r(b) for b in broken}
    out = []
    for pairs,is_broken in ((broken,True),(formed,False)):
        for b in sorted(pairs):
            i,j = to_r(b)
            d = reactant_atoms.get_distance(i,j,mic=True) if is_broken else product_atoms.get_distance(b[0],b[1],mic=True)
            factor = ts_atoms.get_distance(i,j,mic=True)/d
            mol = get_atom_bond_stretch_mol(ts_mol,i,j,broken_pairs)
            out.append({"value":float(np.log(factor)),"mol":mol.to_adjacency_list(),"atomtypes":[a.atomtype.label for a in mol.atoms],
                        "reaction":reaction,"bond":[int(i),int(j)],"elements":reactant_atoms[i].symbol+"-"+reactant_atoms[j].symbol,
                        "kind":"broken" if is_broken else "formed","factor":float(factor)})
    return out

def write_atom_bond_stretch_training_data(path=None,out_file=None):
    """
    build the stretch factor training data (get_atom_bond_stretch_data) for every reaction in the reaction set and
    write it to out_file (default atom_bond_ts_training_file), returns the data
    """
    data = []
    for name,(R,P,TS,entry) in sorted(read_atom_bond_ts_reactions(path).items()):
        data.extend(get_atom_bond_stretch_data(R,P,TS,reaction=name))
    with open(out_file if out_file is not None else atom_bond_ts_training_file,"w") as f:
        json.dump(data,f,indent=1)
    return data

def get_atom_bond_stretch_datums(data):
    """
    pysidt Datums (value ln stretch factor) from stretch factor training data, symmetry equivalent bonds of a reaction
    (isomorphic labeled Molecules, which no extension can split) merged into one datum with their mean value and a
    weight equal to their number
    """
    datums,groups = [],[]
    for d in data:
        mol = Molecule().from_adjacency_list(d["mol"],check_consistency=False,raise_atomtype_exception=False,raise_charge_exception=False)
        for a,t in zip(mol.atoms,d["atomtypes"]):
            a.atomtype = ATOMTYPES[t]
        for datum,members in zip(datums,groups):
            if members[0]["reaction"] == d["reaction"] and mol.copy(deep=True).is_isomorphic(datum.mol.copy(deep=True),check_labels=True):
                members.append(d)
                break
        else:
            datums.append(Datum(mol,d["value"]))
            groups.append([d])
    for datum,members in zip(datums,groups):
        datum.value = float(np.mean([d["value"] for d in members]))
        datum.weight = float(len(members))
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

def make_atom_bond_stretch_sidt(datums,metals="columns"):
    """
    the stretch factor SIDT (not yet trained): the root (any reacting bond) is split by the kinds of the two reacting
    atoms (metal-metal, nonmetal-metal, nonmetal-nonmetal), extensions may add atoms labeled "*o" (opposite side
    reacting partners) and specify the adsorbate atom types in the data (by element) and with metals="columns" also
    metal atom types by periodic table column (with very few reactions per metal, column splits tend to stand in for
    reaction identity and metals="generic" does better)
    """
    metal_types = get_atom_bond_metal_atomtypes()
    atomtypes = sorted({a.atomtype.label for d in datums for a in d.mol.atoms})
    bond_orders = sorted({b.order for d in datums for b in d.mol.get_all_edges()})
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
    Sella IRC step (mass weighted, A amu^0.5) giving a step of about step A for the atoms that move: step times the
    square root of the effective mass of the reactant to product displacement (get_atom_bond_reaction_displacement),
    sum(m |d|^2)/sum(|d|^2). Pynta's dx of 0.1 is meant for light atoms and makes IRCs of moving metal atoms stall at
    the saddle point, while a step sized for the metal atoms overshoots when a light atom does most of the moving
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

def run_atom_bond_ts_ircs(ts,dx,software="MACECalculator",software_kwargs=None,eta=1e-4,gamma=0.4,fmax=0.1,steps=500,
                          relax_fmax=0.02,relax_steps=1000,trajectory_prefix=None):
    """
    forward and reverse IRCs from a transition state with Sella (IRC step dx, see get_atom_bond_irc_dx; eta and gamma
    as in Pynta's IRC task), each endpoint then relaxed to a minimum (relax_fmax, tight enough that bonds near the
    bonding cutoff settle before the endpoints are compared) with the constraints of ts
    returns the relaxed forward and reverse endpoints (ase Atoms objects)
    """
    from sella import IRC
    calc = get_atom_bond_calculator(software,software_kwargs)
    ends = []
    for direction in ("forward","reverse"):
        a = ts.copy()
        a.set_constraint(ts.constraints)
        a.calc = calc
        traj = trajectory_prefix+"_irc_"+direction+".traj" if trajectory_prefix else None
        irc = IRC(a,trajectory=traj,dx=dx,eta=eta,gamma=gamma,logfile=None)
        try:
            irc.run(fmax=fmax,steps=steps,direction=direction)
        except Exception as e:
            logging.warning("{} IRC failed: {}".format(direction,e))
        end = a.copy()
        end.set_constraint(ts.constraints)
        end.calc = calc
        name_to_ase_opt("BFGS")(end,logfile=None).run(fmax=relax_fmax,steps=relax_steps)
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

def validate_atom_bond_ts(forward_end,reverse_end,reactant_atoms,product_atoms):
    """
    check whether the IRC endpoints of a transition state are the reactant and the product
    endpoints are compared by their atom-bond graphs after mapping their atoms onto the reactant or product geometry by
    minimum displacement (get_atom_bond_mismatches_permuted), so an endpoint with identical atoms exchanged still
    matches, but an endpoint with the same bonding at a different (ex: symmetry equivalent) place does not, which is
    reported separately ("isomorphic_to")
    returns a dictionary with, for each endpoint ("forward", "reverse"), the number of bond mismatches with the reactant
    and product, which it matches ("reactant", "product" or None) and which it is isomorphic to, whether both endpoints
    are the same configuration ("same_endpoints", which can happen from a Sella bug) and "valid": one endpoint is the
    reactant and the other the product
    an endpoint matching neither is often an intermediate (the reaction happens in more than one step), which can be
    checked by searching for transition states between it and the reactant and product
    """
    rmol = atoms_to_atom_bond_mol(reactant_atoms)
    pmol = atoms_to_atom_bond_mol(product_atoms)
    out = dict()
    matches = []
    for label,end in [("forward",forward_end),("reverse",reverse_end)]:
        nr = get_atom_bond_mismatches_permuted(end,reactant_atoms)
        np_ = get_atom_bond_mismatches_permuted(end,product_atoms)
        match = "reactant" if nr == 0 else ("product" if np_ == 0 else None)
        emol = atoms_to_atom_bond_mol(end)
        #is_isomorphic can reorder the atoms of the Molecules it compares, so compare copies
        iso = [name for name,mol in [("reactant",rmol),("product",pmol)] if emol.copy(deep=True).is_isomorphic(mol.copy(deep=True))]
        matches.append(match)
        out[label] = {"reactant_mismatches":nr,"product_mismatches":np_,"matches":match,"isomorphic_to":iso}
    out["same_endpoints"] = get_atom_bond_mismatches_permuted(forward_end,reverse_end) == 0
    out["valid"] = sorted(m for m in matches if m) == ["product","reactant"]
    return out

def run_and_validate_atom_bond_ts_ircs(ts,reactant_atoms,product_atoms,software="MACECalculator",software_kwargs=None,
                                       product_to_reactant_map=None,dx_scales=(1.0,2.0,0.5),**irc_kwargs):
    """
    IRCs from a transition state (run_atom_bond_ts_ircs) validated against the reactant and product
    (validate_atom_bond_ts), retried with the IRC step scaled by each of dx_scales in turn until the endpoints are the
    reactant and product: Sella's IRCs from a correct saddle sometimes both end on the same side or stall, and a
    different step usually fixes it. The step is get_atom_bond_irc_dx of the reactant to product displacement.
    irc_kwargs are passed to run_atom_bond_ts_ircs (not dx)
    returns the forward and reverse endpoints and the validation (with the "dx" used) of the first valid attempt, or
    of the last attempt if none is valid
    """
    m = product_to_reactant_map if product_to_reactant_map is not None else get_atom_bond_reaction_map(reactant_atoms,product_atoms)
    disp = get_atom_bond_reaction_displacement(reactant_atoms,product_atoms,m)
    dx0 = get_atom_bond_irc_dx(reactant_atoms,disp)
    for scale in dx_scales:
        forward,reverse = run_atom_bond_ts_ircs(ts,dx0*scale,software=software,software_kwargs=software_kwargs,**irc_kwargs)
        v = validate_atom_bond_ts(forward,reverse,reactant_atoms,product_atoms)
        v["dx"] = dx0*scale
        if v["valid"]:
            break
    return forward,reverse,v
