#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import glob
import numpy as np
import openmc
from TH_functions import helium_density, UO2_Gd2O3_density

# %% ADDRESSES

# Local machine addresses:

openmc.config['cross_sections'] = 'Insert_cross_sections.xml_address'

nuclear_data_address = 'Insert_cross_sections.xml_address'

output_address = './'

water_data_address = '../water_data_15.5MPa.txt'

chain_file = 'Insert_chain_casl_pwr.xml_address'

# Core configuration files:

lattice_files_addresses = '../reactor_inputs/Angra_1/Cycle_8/*F*.npy'

core_map_address = '../reactor_inputs/Angra_1/Cycle_8/core_map_CR_out.npy'

# %% REACTOR OPERATING CONDITION

##### HOT FULL POWER ######

# Total core thermal power:

reactor_power = 1876 # MW

# Fraction of the thermal power deposited in the fuel:

fuel_heat_fraction = 0.974

# Coolant temperature:

T_cool = 560.65 # K

# Cladding temperature:

T_clad = 560.65 # K

# Gap temperature:

T_gap = 560.65 # K

# Fuel temperature:

T_fuel = 560.65 # K

# Coolant pressure:

P_cool = 15.5132 # MPa

# Gap pressure:

P_gap = 2206322.0 # P

# Boron concentration:

boron_ppm = 2000 # ppm

# Coolant total mass flow rate:

total_mass_flow = 8863.9508971*0.95 # kg/s

# Inlet coolant temperature:

T_in = 560.65 # K

##### HOT ZERO POWER ######

# # Total core thermal power:

# reactor_power = 0.01 # MW

# # Fraction of the thermal power deposited in the fuel:

# fuel_heat_fraction = 0.974

# # Coolant temperature:

# T_cool = 564.82 # K

# # Cladding temperature:

# T_clad = 564.82 # K

# # Gap temperature:

# T_gap = 564.82 # K

# # Fuel temperature:

# T_fuel = 564.82 # K

# # Coolant pressure:

# P_cool = 15.5132 # MPa

# # Gap pressure:

# P_gap = 2206322.0 # P

# # Boron concentration:

# boron_ppm = 2000 # ppm

# # Coolant total mass flow rate:

# total_mass_flow = 8863.9508971*0.95 # kg/s

# # Inlet coolant temperature:

# T_in = 564.82 # K

# %% MATERIALS

# Gd2O3 weight percent in fuel:

wo_Gd2O3 = 0.0

# Uranium dioxide 2.1% enriched (#ETN-GCN.C.006.98):

UOX_21 = openmc.Material(name = 'UOX 2.1%', temperature = T_fuel)
UOX_21.add_element('U', 1.0, 'ao', enrichment = 2.1)
UOX_21.add_nuclide('O16', 2.0, 'ao')
UOX_21.set_density('g/cm3', 10.4)
UOX_21.depletable = True

# Uranium dioxide 2.6% enriched (#ETN-GCN.C.006.98):

UOX_26 = openmc.Material(name = 'UOX 2.6%', temperature = T_fuel)
UOX_26.add_element('U', 1.0, 'ao', enrichment = 2.6)
UOX_26.add_nuclide('O16', 2.0, 'ao')
UOX_26.set_density('g/cm3', 10.4)
UOX_26.depletable = True

# Uranium dioxide 3.2% enriched (#ETN-GCN.C.006.98):

UOX_32 = openmc.Material(name = 'UOX 3.2%', temperature = T_fuel)
UOX_32.add_element('U', 1.0, 'ao', enrichment = 3.245)
UOX_32.add_nuclide('O16', 2.0, 'ao')
UOX_32.set_density('g/cm3', 10.4)
UOX_32.depletable = True

# Helium:

Helium = openmc.Material(name = 'Helium', temperature = T_gap)
Helium.add_nuclide('He4', 1.0, 'ao')
Helium.set_density('g/cm3', helium_density(T_gap, P_gap))
Helium.depletable = False

# Zircaloy 4 (200-DMAMC-128170-PNNL-15870-REV2):

Zircaloy = openmc.Material(name = 'Zircaloy 4', temperature = T_clad)
Zircaloy.add_element('Zr', 0.981859, 'wo')
Zircaloy.add_element('Sn', 0.013955, 'wo')
Zircaloy.add_element('Fe', 0.001993, 'wo')
Zircaloy.add_nuclide('O16', 0.001196, 'wo')
Zircaloy.add_element('Cr', 0.000997, 'wo')
Zircaloy.set_density('g/cm3', 6.56)
Zircaloy.depletable = False

# Borated water:
    
Water = openmc.model.borated_water(boron_ppm, T_cool, P_cool, name = 'Water')
Water.depletable = False

# Control rod absorber (BEAVRS):

AgInCd = openmc.Material(name = 'AgInCd', temperature = T_cool)
AgInCd.add_element('Ag', 0.80, 'wo')
AgInCd.add_element('In', 0.15, 'wo')
AgInCd.add_element('Cd', 0.05, 'wo')
AgInCd.set_density('g/cm3', 10.16)
AgInCd.depletable = False

# Borosilicate glass (BEAVRS):

BA = openmc.Material(name = 'Borosilicate Glass 12.5%', temperature = T_cool)
BA.add_nuclide('O16', 0.5481, 'wo')
BA.add_element('Si', 0.3787, 'wo')
BA.add_nuclide('B10', 0.0071, 'wo')
BA.add_nuclide('B11', 0.0317, 'wo')
BA.add_element('Al', 0.0344, 'wo')
BA.set_density('g/cm3', 2.26)
BA.depletable = True

# Stainless steel 304 (200-DMAMC-128170-PNNL-15870-REV2):

SS304 = openmc.Material(name = 'Stainless Steel 304', temperature = T_cool)
SS304.add_element('Fe', 0.683450, 'wo')
SS304.add_element('Cr', 0.190000, 'wo')
SS304.add_element('Ni', 0.095000, 'wo')
SS304.add_element('Mn', 0.020000, 'wo')
SS304.add_element('Si', 0.010000, 'wo')
SS304.add_element('C', 0.000800, 'wo')
SS304.add_element('P', 0.000450, 'wo')
SS304.add_element('S', 0.000300, 'wo')
SS304.set_density('g/cm3', 8.03)
SS304.depletable = False

# Inconel 718 (BEAVRS):

Inconel = openmc.Material(name = 'Inconel 718', temperature = T_cool)
Inconel.add_element('Ni', 0.5119, 'wo')
Inconel.add_element('Fe', 0.2863, 'wo')
Inconel.add_element('Cr', 0.1896, 'wo')
Inconel.add_element('Mn', 0.0087, 'wo')
Inconel.add_element('Si', 0.0035, 'wo')
Inconel.set_density('g/cm3', 8.2)
Inconel.depletable = False

# Air (200-DMAMC-128170-PNNL-15870-REV2):

Air = openmc.Material(name = 'Air', temperature = T_cool)
Air.add_element('N', 0.755268, 'wo')
Air.add_element('O', 0.231781, 'wo')
Air.add_element('Ar', 0.012827, 'wo')
Air.add_element('C', 0.000124, 'wo')
Air.set_density('g/cm3', 0.001205)
Air.depletable = False

# Spacer grid material:

grid_material = Inconel
grid_material.temperature = T_cool

# List of all materials in the model:

materials_list = [Helium, Zircaloy, AgInCd, SS304, Air, grid_material]

# %% GEOMETRY

# Pin pitch:

pitch = 1.232 # cm

# Fuel assembly lattice size:

N = 16

# Active core lattice size:

NA = 13

# Spacer grids:

grid_mass = 670 # g

grids_per_assembly = 7

# Baffle:

baffle_thickness = 2.8575 # cm

steps = np.array([6.5, 5.5, 4.5, 3.5, 1.5])*N*pitch

baffle_material = SS304

# Core barrel:

core_barrel_inner_radius = 138.43 # cm

core_barrel_thickness = 4.52628 # cm

core_barrel_material = SS304

# Active core height:

height = 365.8 # cm

# Axial reflector thickness:

axial_reflector_thickness = 25.4

# Number of axial regions for TH calculations:

n_axial_levels = 25

# %% PIN TYPES

pin_types = [[[0.4025, 0.4110, 0.4750], [UOX_21, Helium, Zircaloy, Water]],
             [[0.4025, 0.4110, 0.4750], [UOX_26, Helium, Zircaloy, Water]],
             [[0.4025, 0.4110, 0.4750], [UOX_32, Helium, Zircaloy, Water]],
             [[0.41783, 0.42164, 0.46609, 0.55245, 0.59817], [AgInCd, Air, SS304, Water, Zircaloy, Water]],
             [[0.198755, 0.215265, 0.22606, 0.41148, 0.42164, 0.46609, 0.55245, 0.59817], [Air, SS304, Air, BA, Air, SS304, Water, Zircaloy, Water]],
             [[0.55245, 0.59817], [Water, Zircaloy, Water]]]

# %% SIMULATION PARAMETERS

# Burnup steps [MWd/kgU]:

time_steps = [0.113, 0.113, 0.529, 0.754, 1.509, 1.509, 1.509, 1.509, 1.509, 1.508, 1.509, 1.629]

intermediate_steps = 10

# Particles and batches:

n_particles = 10000000

n_generations_per_batch = 1

n_inactive = 0

n_active_before_reset = 200

n_active_after_reset = 100

# %% RESTART SIMULATION

# Index to name the result files following the restart:

checkpoint = 0

# Last step's materials dict (.pkl):

restart_materials_file = None

# Last step's statepoint file (.h5):

restart_source_file = None

# Last step's assembly-wise burnup array (.npy):

restart_burnup_array = None

# Previous boron concentration history (.npy):

restart_boron_ppm = None

#%% Writing Gd2O3 weight fraction and role flag to the pin types:

UO2_atomic_weight = openmc.data.atomic_weight('U') + 2*openmc.data.atomic_weight('O')
Gd2O3_atomic_weight = 2*openmc.data.atomic_weight('Gd') + 3*openmc.data.atomic_weight('O')
for pin_type in pin_types:
    for mat in pin_type[1]:
        if set(mat.get_elements()) == set(['U', 'O', 'Gd']):
            U_density = mat.get_element_atom_densities()['U']
            Gd_density = mat.get_element_atom_densities()['Gd']
            UO2_weight = U_density*UO2_atomic_weight
            Gd2O3_weight = (Gd_density/2)*Gd2O3_atomic_weight
            Gd2O3_weight_fraction = (Gd2O3_weight)/(Gd2O3_weight + UO2_weight)
            pin_type.append(Gd2O3_weight_fraction)
            break
        if set(mat.get_elements()) != set(['U', 'O', 'Gd']):
            pin_type.append(0.0)
            break

fissionable_elements = ['Th', 'U', 'Pu']
for pin_type in pin_types:
    n_fiss_mats = 0
    for mat in pin_type[1]:
        for element in mat.get_elements():
            if element in fissionable_elements:
                pin_type.append('F')
                n_fiss_mats = n_fiss_mats + 1
                break
    if n_fiss_mats == 0:
        pin_type.append('NF')

# %% DERIVED GEOMETRY PARAMETERS

# Model volume:

model_volume = np.pi*((core_barrel_inner_radius + core_barrel_thickness)**2)*height

# Core configuration files:

lattice_files = sorted(glob.glob(lattice_files_addresses))

flat_core_map = np.load(core_map_address).flatten()

# Number of assemblies:

n_assemblies = 0    

for assembly_index in flat_core_map:
    if assembly_index != -1:
        n_assemblies = n_assemblies + 1

# Number of fuel rods:

n_fuel_rods = 0

for assembly_index in flat_core_map:
    if assembly_index != -1:
        assembly_map = np.load(lattice_files[int(assembly_index)])
        flat_assembly_map = assembly_map.flatten()
        for pin_index in flat_assembly_map:
            pin_type = pin_types[int(pin_index)]
            if pin_type[3] == 'F':
                n_fuel_rods = n_fuel_rods + 1

# Total number of rods:

n_total_rods = 0

for assembly_index in flat_core_map:
    if assembly_index != -1:
        assembly_map = np.load(lattice_files[int(assembly_index)])
        flat_assembly_map = assembly_map.flatten()
        for pin_index in flat_assembly_map:
            n_total_rods = n_total_rods + 1

# Rod pitch in meters:

pitch_m = pitch/100 # m

# Fuel rod diameter:

fuel_rod_diameter = (2*pin_types[0][0][-1])/100 # m

# Hydraulic diameter of the channel:

D_h = fuel_rod_diameter*(((4/np.pi)*((pitch_m/fuel_rod_diameter)**2)) - 1) # m

# Channel flow area:

flow_area = (pitch_m**2) - np.pi*((fuel_rod_diameter/2)**2) # m2

# Channel mass flow:
    
channel_mass_flow = total_mass_flow/(n_fuel_rods*flow_area) # kg/m2*s

# Fuel outer radius:

fuel_outer_radius = (pin_types[0][0][0])/100 # m

# Gap outer radius:

gap_outer_radius = (pin_types[0][0][1])/100 # m

# Clad outer radius:

clad_outer_radius = (pin_types[0][0][2])/100 # m

# Spacer grids:

if grid_material != None:
    
    grid_area = grid_mass*grids_per_assembly/(grid_material.get_mass_density()*N*N*height) # cm²
    
    grid_thickness = (pitch - (pitch**2 - grid_area)**0.5)/2 # cm

if grid_material == None:
    
    grid_area = 0.0 # cm²
    
    grid_thickness = 0.0 # cm
