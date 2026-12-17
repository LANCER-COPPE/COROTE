#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#%%

print('''
     ######   ####   ######    ####   #######  ########
    #        #    #  #     #  #    #     #     #
    #        #    #  #     #  #    #     #     #
    #        #    #  ######   #    #     #     ######
    #        #    #  #   #    #    #     #     #
    #        #    #  #    #   #    #     #     #
     ######   ####   #     #   ####      #     ########
    
    CORE OPTIMIZED TOOLKIT FOR END-USERS
    
    COPYRIGHT | 2026 LANCER/COPPE/UFRJ
    VERSION   | 0.1
''')

#%% Importing libraries:

import glob
import pickle
# import time
import numpy as np
import openmc
import openmc.lib
import openmc.data
import openmc.deplete
from inputs import *
from TH_functions import *

openmc.deplete.pool.USE_MULTIPROCESSING = False

#%% Interpolating polynomials for coolant data:

h_to_T, T_to_h = water_h_T(water_data_address)

h_to_rho, rho_to_h = water_h_rho(water_data_address)

h_to_mu, mu_to_h = water_h_mu(water_data_address)

h_to_cp, cp_to_h = water_h_cp(water_data_address)

h_to_k, k_to_h = water_h_k(water_data_address)

#%% List to store batch-wise temperatures and densities to assess simulation convergence:

# temp_batch_wise_data = np.zeros((n_active_before_reset, n_axial_levels, len(pin_types[1])))

#%% List to store boron concentrations:

if restart_boron_ppm == None:

    boron_ppm_data = [boron_ppm]

if restart_boron_ppm != None:
    
    boron_ppm_data = list(np.load(file = restart_boron_ppm))

#%% Depletion parameters:

# Power [W]:

power = reactor_power*1e6

# Depletable materials:

depletable_materials = openmc.Materials.from_xml(path = './depletable_materials.xml')

depletable_materials_temperature_dict = {}

initial_heavy_metal_mass = 0

for mat in depletable_materials:
    depletable_materials_temperature_dict[mat.id] = mat.temperature
    U234_mass = mat.get_mass(nuclide = 'U234')
    U235_mass = mat.get_mass(nuclide = 'U235')
    U236_mass = mat.get_mass(nuclide = 'U236')
    U238_mass = mat.get_mass(nuclide = 'U238')
    initial_heavy_metal_mass = initial_heavy_metal_mass + U234_mass + U235_mass + U236_mass + U238_mass

initial_heavy_metal_mass = initial_heavy_metal_mass/1000 # kg
# TODO: the following line assumes every assembly and axial layer has the same initial mass of HM.
initial_heavy_metal_mass_per_assembly = initial_heavy_metal_mass/(n_assemblies*n_axial_levels) # kg

print(f'Initial heavy metal mass: {initial_heavy_metal_mass} kg')
print(f'Initial heavy metal mass per assembly: {initial_heavy_metal_mass/n_assemblies} kg')

# Depletion chain:

nuclear_data_library = openmc.data.DataLibrary.from_xml(path = nuclear_data_address)

chain = openmc.deplete.Chain.from_xml(filename = chain_file)

nucs_to_load = [
    nuc.name for nuc in chain.nuclides
    if nuclear_data_library.get_by_material(nuc.name, data_type = 'neutron') is not None
]

# Total recoverable energy per fission [eV] for depletion normalization. The chain values (ENDF MT458, 193.4 MeV for U235)
# exclude capture-gamma energy. Serpent-equivalent values: U235 = 202.27 MeV, other nuclides scaled by their ENDF/B-VII.1
# fission Q relative to U235 (same as openmc-dev/data depletion/serpent_fissq.json). Unlisted nuclides keep the chain Q.

fission_q = {
    'U234': 200.633e6, 'U235': 202.270e6, 'U236': 203.404e6, 'U237': 196.430e6, 'U238': 206.851e6, 'U239': 196.183e6,
    'Np237': 205.370e6, 'Np238': 208.699e6, 'Np239': 198.519e6,
    'Pu238': 209.540e6, 'Pu239': 208.019e6, 'Pu240': 208.613e6, 'Pu241': 211.238e6, 'Pu242': 212.072e6,
    'Am241': 211.217e6, 'Am242': 215.147e6, 'Am242_m1': 215.145e6, 'Am243': 212.953e6,
    'Cm242': 212.786e6, 'Cm243': 213.375e6, 'Cm244': 217.927e6, 'Cm245': 214.624e6,
}

# Burnup array:

if restart_burnup_array == None:

    assembly_wise_burnup = np.zeros((n_axial_levels, NA, NA))
    
if restart_burnup_array != None:
    
    assembly_wise_burnup = np.load(file = restart_burnup_array)

#%% Running the coupled simulation:

lattice_files = sorted(glob.glob(lattice_files_addresses))

core_map_mask = np.load(core_map_address)

openmc.lib.init()

# for nuc in chain.nuclides:
#     try:
#         openmc.lib.load_nuclide(name = nuc.name)
#     except:
#         pass

if restart_materials_file != None:
    
    with open(restart_materials_file, 'rb') as f:
        last_step_materials_dict = pickle.load(f)

    for mat_id, mat_dict in last_step_materials_dict.items():
        openmc.lib.materials[mat_id].set_densities(list(mat_dict['composition'].keys()), list(mat_dict['composition'].values()))

openmc.lib.simulation_init()

for t in range(len(time_steps) + 1):
    
    print('----------------')
    print(f'BURNUP STEP {t + checkpoint}')
    print('----------------')
    
    # INACTIVE BATCHES:
    
    for b in range(1, n_inactive + 1):
        
        openmc.lib.next_batch()
    
    openmc.lib.reset()
    
    # COUPLING BATCHES:
    
    for b in range(1, n_active_before_reset + 1):
        
        openmc.lib.next_batch()
        
        if b%10 == 0:
            
            universe_tally = openmc.lib.tallies[1]
            assembly_mesh_tally = openmc.lib.tallies[3]
            coolant_tally = openmc.lib.tallies[5]
            
            # CRITICALITY SEARCH:
            
            print('CRITICALITY SEARCH')
            # start = time.perf_counter()
                
            leakage = openmc.lib.global_tallies()[3][0]
            neutron_production = universe_tally.mean[0][1] + 1*universe_tally.mean[0][4] + 2*universe_tally.mean[0][5] + 3*universe_tally.mean[0][6]
            total_absorption = universe_tally.mean[0][2]
            boron_absorption = np.sum(a = coolant_tally.mean, axis = None)
            boron_absorption_target = neutron_production - leakage - (total_absorption - boron_absorption)
            
            print(f'Neutron balance (should be close to zero): {neutron_production - total_absorption - leakage}')
            
            if boron_absorption > 0.0 and boron_absorption_target > 0.0:
            
                adjust_factor = boron_absorption_target/boron_absorption
                
                print(f'Adjust factor: {adjust_factor}')
                
                for mat in openmc.lib.materials.values():
                    if mat.name == 'Water':
                        H1_index = mat.nuclides.index('H1')
                        H2_index = mat.nuclides.index('H2')
                        O16_index = mat.nuclides.index('O16')
                        O17_index = mat.nuclides.index('O17')
                        B10_index = mat.nuclides.index('B10')
                        B11_index = mat.nuclides.index('B11')
                        H1_density = mat.densities[H1_index]
                        H2_density = mat.densities[H2_index]
                        O16_density = mat.densities[O16_index]
                        O17_density = mat.densities[O17_index]
                        B10_density = mat.densities[B10_index]
                        B11_density = mat.densities[B11_index]
                        mat.set_densities(mat.nuclides, [H1_density, H2_density, O16_density, O17_density, B10_density*adjust_factor, B11_density*adjust_factor])
                        
                boron_mass_density = openmc.data.atomic_mass('B10')*B10_density*adjust_factor + openmc.data.atomic_mass('B11')*B11_density*adjust_factor
                water_mass_density = openmc.data.atomic_mass('H1')*H1_density + openmc.data.atomic_mass('H2')*H2_density + openmc.data.atomic_mass('O16')*O16_density + openmc.data.atomic_mass('O17')*O17_density
                boron_ppm = (boron_mass_density/(water_mass_density + boron_mass_density))*1e6
                boron_ppm_data.append(boron_ppm)
                
                print(f'New boron concentration: {boron_ppm} ppm')
            
            if boron_absorption <= 0.0 or boron_absorption_target <= 0.0:
                
                print('Criticality search not performed.')
            
            # end = time.perf_counter()
            # print(f"Time in CS: {end - start:.6f} seconds")
            
            # THERMAL-HYDRAULICS:
            
            print('THERMAL-HYDRAULICS')
            # start = time.perf_counter()
            
            heating_tally = openmc.lib.tallies[1].mean[0][0]
            N_factor = norm_factor(reactor_power, heating_tally)
            # TODO: this assumes all assemblies have the same number of fuel rods.
            q_array = (openmc.lib.tallies[3].mean.reshape(n_axial_levels, NA, NA)*eV*N_factor)/(n_fuel_rods/n_assemblies)
            outlet_enthalpies = []

            for i in range(NA):
                for j in range(NA):
                    if core_map_mask[i][j] == -1:
                        pass
                    if core_map_mask[i][j] != -1:
                        assembly_mask = np.load(lattice_files[int(core_map_mask[i][j])])
                        core_pos = np.array([(i*N*pitch) - (NA*N*pitch/2), (j*N*pitch) - (NA*N*pitch/2), 0.0])
                        pin_index_list = []
                        for m in range(N):
                            for n in range(N):
                                assembly_pos = np.array([(pitch/2) + (pitch*m), (pitch/2) + (pitch*n), 0])
                                fuel_pin_index = int(assembly_mask[m][n])
                                wo_Gd2O3 = pin_types[fuel_pin_index][2]
                                fuel_pin_radii = pin_types[fuel_pin_index][0]
                                if fuel_pin_index not in pin_index_list and pin_types[fuel_pin_index][3] == 'F':
                                    # feedback_outputs = TH_feedback(q_array[:, i, j], wo_Gd2O3, height, n_axial_levels, T_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)
                                    h_in = T_to_h(T_in)
                                    for k in range(n_axial_levels):
                                        BU = assembly_wise_burnup[k, j, i] # MWd/kgU = GWd/tU
                                        feedback_outputs = node_TH_feedback(q_array[k, j, i], wo_Gd2O3, BU, height, n_axial_levels, h_in, total_mass_flow, n_fuel_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k, fuel_heat_fraction = fuel_heat_fraction)
                                        axial_pos = np.array([0.0, 0.0, (k*height/n_axial_levels) + (height/(2*n_axial_levels)) - (height/2)])
                                        for r in range(len(fuel_pin_radii) + 1):
                                            if r == 0:
                                                pin_pos = np.array([0, 0, 0])
                                            if r > 0 and r < len(fuel_pin_radii):
                                                d = (fuel_pin_radii[r] - fuel_pin_radii[r - 1])/2
                                                pin_pos = np.array([d + fuel_pin_radii[r - 1], 0, 0])
                                            if r == len(fuel_pin_radii):
                                                d = ((pitch/2) - fuel_pin_radii[r - 1])/2
                                                pin_pos = np.array([d + fuel_pin_radii[r - 1], 0, 0])
                                            cell, cell_instance = openmc.lib.find_cell(core_pos + assembly_pos + axial_pos + pin_pos)
                                            cell.set_temperature(T = feedback_outputs[r])
                                            if cell.fill.depletable == True:
                                                depletable_materials_temperature_dict[cell.fill.id] = cell.get_temperature()
                                            if cell.fill.name == 'Water':
                                                mat_id = cell.fill.id
                                                mat = openmc.lib.materials[mat_id]
                                                #mat.set_density(density = feedback_outputs[-1]/1000, units = 'g/cm3')
                                                mat.set_density(density = openmc.data.water_density(temperature = feedback_outputs[r], pressure = P_cool)/(1 - boron_ppm*1e-6), units = 'g/cm3')
                                        h_in = feedback_outputs[-2]
                                    outlet_enthalpies.append(h_in)
                                    pin_index_list.append(fuel_pin_index)
                                if fuel_pin_index not in pin_index_list and pin_types[fuel_pin_index][3] != 'F':
                                    h_in = T_to_h(T_in)
                                    for k in range(n_axial_levels):
                                        BU = assembly_wise_burnup[k, j, i] # MWd/kgU = GWd/tU
                                        feedback_outputs = node_TH_feedback(q_array[k, j, i], wo_Gd2O3, BU, height, n_axial_levels, h_in, total_mass_flow, n_fuel_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k, fuel_heat_fraction = fuel_heat_fraction)
                                        axial_pos = np.array([0.0, 0.0, (k*height/n_axial_levels) + (height/(2*n_axial_levels)) - (height/2)])
                                        for r in range(len(fuel_pin_radii) + 1):
                                            if r == 0:
                                                pin_pos = np.array([0, 0, 0])
                                            if r > 0 and r < len(fuel_pin_radii):
                                                d = (fuel_pin_radii[r] - fuel_pin_radii[r - 1])/2
                                                pin_pos = np.array([d + fuel_pin_radii[r - 1], 0, 0])
                                            if r == len(fuel_pin_radii):
                                                d = ((pitch/2) - fuel_pin_radii[r - 1])/2
                                                pin_pos = np.array([d + fuel_pin_radii[r - 1], 0, 0])
                                            cell, cell_instance = openmc.lib.find_cell(core_pos + assembly_pos + axial_pos + pin_pos)
                                            if cell.fill.name == 'Water':
                                                cell.set_temperature(T = feedback_outputs[3])
                                        h_in = feedback_outputs[-2]
                                    pin_index_list.append(fuel_pin_index)

            # Top reflector at the mixed core outlet temperature (same flow in every assembly):

            T_outlet = h_to_T(np.mean(outlet_enthalpies))
            top_reflector_cell, cell_instance = openmc.lib.find_cell([0.0, 0.0, (height/2) + (axial_reflector_thickness/2)])
            top_reflector_cell.set_temperature(T = T_outlet)
            top_reflector_cell.fill.set_density(density = openmc.data.water_density(temperature = T_outlet, pressure = P_cool)/(1 - boron_ppm*1e-6), units = 'g/cm3')

            # end = time.perf_counter()
            # print(f"Time in TH: {end - start:.6f} seconds")
            
            openmc.lib.reset()
    
    # ACTIVE BATCHES:
    
    for b in range(1, n_active_after_reset + 1):
        
        openmc.lib.next_batch()
        
    # SAVE STATEPOINT FROM THIS BURNUP STEP
    
    print(f'Saving statepoint file from burnup step {t + checkpoint}.')
    
    openmc.lib.statepoint_write(filename = f'./statepoint_burnup_step_{t + checkpoint}.h5', write_source = False)
    
    # DEPLETION
    
    if t < len(time_steps):
    
        print('DEPLETION')
        
        heating_tally = openmc.lib.tallies[1].mean[0][0]
        
        N_factor = norm_factor(reactor_power, heating_tally)
        
        with openmc.StatePoint(f'./statepoint_burnup_step_{t + checkpoint}.h5') as SP:
        
            depletable_materials_reaction_tally = SP.get_tally(name = 'Depletable materials reaction tally')
            
            depletable_materials_flux_tally = SP.get_tally(name = 'Depletable materials flux tally')
            
            micro_XS_list = []
            fluxes_list = []
            
            for mat in depletable_materials:
                mat_reactions = depletable_materials_reaction_tally.get_values(scores = chain.reactions, filters = [openmc.MaterialFilter], filter_bins = [tuple([mat.id])], nuclides = nucs_to_load)
                mat_flux = depletable_materials_flux_tally.get_values(scores = ['flux'], filters = [openmc.MaterialFilter], filter_bins = [tuple([mat.id])], nuclides = [])
                micro_xs_data = (mat_reactions/mat_flux[0][0][0]).reshape(len(nucs_to_load), len(chain.reactions), 1)
                micro_XS = openmc.deplete.MicroXS(data = micro_xs_data, nuclides = nucs_to_load, reactions = chain.reactions)
                fluxes_list.append(mat_flux[0][0][0])
                micro_XS_list.append(micro_XS)
        
        time_step_size = (time_steps[t]*initial_heavy_metal_mass*1e6/power)/intermediate_steps # days
        time_steps_array = [time_step_size]*intermediate_steps
        
        operator = openmc.deplete.IndependentOperator(materials = depletable_materials, fluxes = fluxes_list, micros = micro_XS_list, chain_file = chain_file, prev_results = None, normalization_mode = 'fission-q', fission_q = fission_q)
        
        # integrator = openmc.deplete.PredictorIntegrator(operator = operator, timesteps = time_steps_array, power = power, timestep_units = 'd')
        
        integrator = openmc.deplete.CECMIntegrator(operator = operator, timesteps = time_steps_array, power = power, timestep_units = 'd')
        
        print('Solving Bateman equations')
        # start = time.perf_counter()
        
        integrator.integrate(final_step = False, output = True, path = f'./depletion_results_step_{t + checkpoint}.h5')
        
        # end = time.perf_counter()
        # print(f"Time solving Bateman equations: {end - start:.6f} seconds")
        
        print('Updating depletable materials')
        # start = time.perf_counter()
        
        depletion_results = openmc.deplete.Results(filename = f'./depletion_results_step_{t + checkpoint}.h5')
        
        depletable_materials = depletion_results.export_to_materials(burnup_index = len(time_steps_array), path = './depletable_materials.xml')
        
        for mat in depletable_materials:
            lib_mat = openmc.lib.materials[mat.id]
            nucs = list(mat.get_nuclide_atom_densities().keys())
            dens = list(mat.get_nuclide_atom_densities().values())
            lib_mat.set_densities(nucs, dens)
            #lib_mat.set_density(density = np.sum(lib_mat.densities), units = 'atom/b-cm')
        
        # end = time.perf_counter()
        # print(f"Time updating depletable materials: {end - start:.6f} seconds")
        
        # Updating assembly burnup array:
        
        step_size = sum(integrator.timesteps)/(60*60*24) # day
        
        assembly_wise_power = openmc.lib.tallies[3].mean.reshape(n_axial_levels, NA, NA)*eV*N_factor/1e6 # MW
        
        assembly_wise_burnup = assembly_wise_burnup + (assembly_wise_power*step_size/initial_heavy_metal_mass_per_assembly)
        
        np.save(file = f'./assembly_burnup_step_{t + checkpoint}.npy', arr = assembly_wise_burnup)
        
        # TODO: Maybe add a pinwise burnup array?
        
# # Exporting last step's materials to a nested dict:

# last_step_materials_dict = {}

# for mat_id, mat in openmc.lib.materials.items():
#     mat_dict = {}
#     mat_dict['name'] = mat.name
#     mat_dict['volume'] = mat.volume
#     mat_dict['depletable'] = mat.depletable
#     mat_dict['composition'] = dict(zip(mat.nuclides, mat.densities))
#     last_step_materials_dict[mat_id] = mat_dict

# with open(f'./materials_step_{t + checkpoint}.pkl', 'wb') as f:
#     pickle.dump(last_step_materials_dict, f)

openmc.lib.simulation_finalize()
openmc.lib.finalize()

np.save(file = './boron_ppm_data.npy', arr = boron_ppm_data)

# np.save(file = './temp_batch_wise_data.npy', arr = temp_batch_wise_data)