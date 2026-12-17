#!/usr/bin/env python
# coding: utf-8

# %% Importing libraries:

import glob
import numpy as np
import matplotlib.pyplot as plt
import openmc
import openmc.deplete
from inputs import *
from build_functions import *

#%%

nuclear_data_library = openmc.data.DataLibrary.from_xml(path = openmc.config['cross_sections'])

chain = openmc.deplete.Chain.from_xml(filename = chain_file)

nucs_to_load = [
    nuc.name for nuc in chain.nuclides
    if nuclear_data_library.get_by_material(nuc.name, data_type = 'neutron') is not None
]

# %% Creating an openmc.Materials object:

materials = openmc.Materials(materials_list)

materials.cross_sections = nuclear_data_address

#%% Surfaces that axially bound the model:

min_z = openmc.ZPlane(z0 = -height/2 - axial_reflector_thickness, boundary_type = 'vacuum')
max_z = openmc.ZPlane(z0 = +height/2 + axial_reflector_thickness, boundary_type = 'vacuum')

# %% Baffle geometry:

baffle_inner_surface = openmc.model.CruciformPrism(distances = steps, center = (0.0, 0.0), axis = 'z')
baffle_outer_surface = openmc.model.CruciformPrism(distances = steps + baffle_thickness, center = (0.0, 0.0), axis = 'z')

baffle_region = +baffle_inner_surface & -baffle_outer_surface & +min_z & -max_z
baffle_cell = openmc.Cell(fill = baffle_material, region = baffle_region)
#materials.append(baffle_cell.fill)

# %% Plotting the baffle:

# baffle_cell.plot(origin = (0.0, 0.0, 0.0), width = (NA*N*pitch + 2*baffle_thickness, NA*N*pitch + 2*baffle_thickness), pixels = (3200, 3200), basis = 'xy', color_by = 'material')

#%% Axial reflectors geometry:

top_reflector_lower_surface = openmc.ZPlane(z0 = +height/2)
bottom_reflector_upper_surface = openmc.ZPlane(z0 = -height/2)

top_reflector_region = -baffle_inner_surface & +top_reflector_lower_surface & -max_z
bottom_reflector_region = -baffle_inner_surface & -bottom_reflector_upper_surface & +min_z

top_reflector_cell = openmc.Cell(fill = Water.clone(), region = top_reflector_region)
materials.append(top_reflector_cell.fill)

bottom_reflector_cell = openmc.Cell(fill = Water.clone(), region = bottom_reflector_region)
materials.append(bottom_reflector_cell.fill)

# %% Active core geometry:

lattice_files = sorted(glob.glob(lattice_files_addresses))

core_map_mask = np.load(core_map_address)

core_universes = np.empty(shape = (n_axial_levels, NA, NA), dtype = object)

for i in range(NA):
    for j in range(NA):
        if core_map_mask[i][j] == -1:
            for k in range(n_axial_levels):
                core_universes[k,j,i] = openmc.Universe(cells = [openmc.Cell(fill = None, region = None)])
        if core_map_mask[i][j] != -1:
            assembly_file = lattice_files[int(core_map_mask[j][i])]
            assembly_mask = np.load(assembly_file)
            for k in range(n_axial_levels):
                assembly = build_assembly(assembly_mask, pitch, pin_types, N, grid_material, grid_thickness)
                for mat in assembly.get_all_materials().values():
                    if mat.name != "Grid material":
                        materials.append(mat)
                core_universes[k,j,i] = assembly

# Loop to set depletable material volumes:

for i in range(NA):
    for j in range(NA):
        if core_map_mask[i][j] != -1:
            assembly_file = lattice_files[int(core_map_mask[j][i])]
            assembly_mask = np.load(assembly_file)
            for pin_index in range(len(pin_types)):
                pin_type = pin_types[pin_index]
                for mat_index in range(len(pin_type[1])):
                    mat = pin_type[1][mat_index]
                    if mat.depletable == True:
                        if mat_index == 0:
                            rod_volume = np.pi*(pin_type[0][0]**2)*(height/n_axial_levels)
                        if mat_index > 0 and mat_index < len(pin_type[1]) - 1:
                            rod_volume = np.pi*((pin_type[0][mat_index]**2) - (pin_type[0][mat_index - 1]**2))*(height/n_axial_levels)
                        if mat_index == len(pin_type[1]) - 1:
                            rod_volume = ((pitch**2) - (np.pi*(pin_type[0][mat_index - 1]**2)))*(height/n_axial_levels)
                        rod_number = 0
                        for p in range(N):
                            for q in range(N):
                                if assembly_mask[p][q] == pin_index:
                                    rod_number = rod_number + 1
                        total_volume = rod_volume*rod_number
                        #print(total_volume)
                        for assembly in core_universes[:,j,i]:
                            for assembly_mat in assembly.get_all_materials().values():
                                if assembly_mat.name == pin_type[1][mat_index].name:
                                    assembly_mat.volume = total_volume
                                    #print(f'Assembly {k}{j}{i}')
                                    #print(f'{mat.name}: {mat.volume}')

# core_universes = np.array(core_universes).reshape((n_axial_levels, NA, NA))

active_core_lattice = openmc.RectLattice()
active_core_lattice.pitch = (pitch*N, pitch*N, height/n_axial_levels)
active_core_lattice.lower_left = [-pitch*N*NA/2, -pitch*N*NA/2, -height/2]
active_core_lattice.universes = core_universes
active_core_lattice.outer = openmc.Universe(cells = [openmc.Cell(fill = None, region = None)])

active_core_region = -baffle_inner_surface & -top_reflector_lower_surface & +bottom_reflector_upper_surface
active_core_cell = openmc.Cell(fill = active_core_lattice, region = active_core_region)

# %% Plotting the active core:

# active_core_cell.plot(origin = (0.0, 0.0, 0.0), width = (NA*N*pitch, NA*N*pitch), pixels = (5000, 5000), basis = 'xy', color_by = 'material')

# %% Exterior of the active core:

core_barrel_inner_surface = openmc.ZCylinder(x0 = 0.0, y0 = 0.0, r = core_barrel_inner_radius)
core_barrel_outer_surface = openmc.ZCylinder(x0 = 0.0, y0 = 0.0, r = core_barrel_inner_radius + core_barrel_thickness, boundary_type = 'vacuum')

outside_ac_region = +baffle_outer_surface & -core_barrel_inner_surface & +min_z & -max_z

core_barrel_region = +core_barrel_inner_surface & -core_barrel_outer_surface & +min_z & -max_z

outside_ac_cell = openmc.Cell(fill = Water.clone(), region = outside_ac_region)
materials.append(outside_ac_cell.fill)

core_barrel_cell = openmc.Cell(fill = core_barrel_material, region = core_barrel_region)
#materials.append(core_barrel_cell.fill)

# Full core universe:

full_core_universe = openmc.Universe(name = 'Full Core', cells = [active_core_cell, top_reflector_cell, bottom_reflector_cell, baffle_cell, outside_ac_cell, core_barrel_cell])

# Creating an openmc.Geometry object:

geometry = openmc.Geometry(root = full_core_universe, merge_surfaces = True)

#%% Loop to create depletable materials list and set trace concentrations of all nuclides:

depletable_list = []
for mat in materials:
    if mat.depletable == True:
        depletable_list.append(mat)
        present = set(mat.get_nuclides())
        for nuc in nucs_to_load:
            if nuc not in present:
                pc_type = mat.nuclides[0].percent_type
                mat.add_nuclide(nuc, 1.0e-12, pc_type)

openmc.Materials(depletable_list).export_to_xml(path = './depletable_materials.xml')

# %% Tallies:

# Universe tally:

universe_filter = openmc.UniverseFilter(full_core_universe)

T1 = openmc.Tally(1, name = 'Universe tally')
T1.filters = [universe_filter]
T1.scores = ['fission-q-recoverable', 'nu-fission', 'absorption', 'flux', '(n,2n)', '(n,3n)', '(n,4n)']
T1.estimator = 'collision'

# Energy tally:

energy_bins = np.logspace(start = -3, stop = 7, num = 1000, endpoint = True, base = 10)
energy_filter = openmc.EnergyFilter(energy_bins)

# energy_filter = openmc.EnergyFilter.from_group_structure('ECCO-1968')

T2 = openmc.Tally(2, name = 'Energy tally')
T2.filters = [energy_filter]
T2.scores = ['flux']
T2.estimator = 'collision'

# Assembly mesh tally:

assembly_mesh = openmc.RegularMesh(name = 'Assembly mesh')
assembly_mesh.dimension = [NA, NA, n_axial_levels]
assembly_mesh.lower_left = [-pitch*N*NA/2, -pitch*N*NA/2, -height/2]
assembly_mesh.upper_right = [pitch*N*NA/2, pitch*N*NA/2, height/2]

assembly_mesh_filter = openmc.MeshFilter(assembly_mesh)

T3 = openmc.Tally(3, name = 'Assembly mesh tally')
T3.filters = [assembly_mesh_filter]
T3.scores = ['fission-q-recoverable']
T3.estimator = 'collision'

# Pin mesh tally:

pin_mesh = openmc.RegularMesh(name = 'Pin mesh')
pin_mesh.dimension = [NA*N, NA*N, n_axial_levels]
pin_mesh.lower_left = [-pitch*N*NA/2, -pitch*N*NA/2, -height/2]
pin_mesh.upper_right = [pitch*N*NA/2, pitch*N*NA/2, height/2]

pin_mesh_filter = openmc.MeshFilter(pin_mesh)

T4 = openmc.Tally(4, name = 'Pin mesh tally')
T4.filters = [pin_mesh_filter]
T4.scores = ['fission-q-recoverable']
T4.estimator = 'collision'

# Soluble boron absorption tally:

coolant_list = []
for mat in materials:
    if mat.name == 'Water':
        coolant_list.append(mat)

coolant_filter = openmc.MaterialFilter(coolant_list)

T5 = openmc.Tally(5, name = 'Soluble boron tally')
T5.filters = [coolant_filter]
T5.scores = ['absorption']
T5.nuclides = ['B10', 'B11']
T5.estimator = 'collision'

# Depletable materials reaction tally:

material_filter = openmc.MaterialFilter(depletable_list)

T6 = openmc.Tally(6, name = 'Depletable materials reaction tally')
T6.filters = [material_filter]
T6.scores = chain.reactions
T6.nuclides = nucs_to_load
T6.estimator = 'collision'
T6.multiply_density = False

# Depletable materials flux tally:

T7 = openmc.Tally(7, name = 'Depletable materials flux tally')
T7.filters = [material_filter]
T7.scores = ['flux']
T7.estimator = 'collision'
T7.multiply_density = False

# Creating an openmc.Tallies object:

tallies = openmc.Tallies([T1, T2, T3, T4, T5, T6, T7])

# %% Settings:

# Creating an openmc.Settings object:

settings = openmc.Settings()

# Initial particle source:

if restart_source_file == None:

    spatial_dist = openmc.stats.Box([-pitch*N*NA/2, -pitch*N*NA/2, -height/2], [pitch*N*NA/2, pitch*N*NA/2, height/2])
    
    angular_dist = openmc.stats.Isotropic()
    
    energy_dist = openmc.stats.Watt()
    
    origin = openmc.IndependentSource(space = spatial_dist, angle = angular_dist, energy = energy_dist, particle = 'neutron', constraints = {'fissionable': True})
    
    settings.source = origin
    
if restart_source_file != None:
    
    settings.source = openmc.FileSource(path = restart_source_file)

# Shannon entropy mesh:

entropy_mesh = openmc.RegularMesh(name = 'Entropy mesh')
entropy_mesh.dimension = [NA, NA, n_axial_levels]
entropy_mesh.lower_left = [-pitch*N*NA/2, -pitch*N*NA/2, -height/2]
entropy_mesh.upper_right = [pitch*N*NA/2, pitch*N*NA/2, height/2]

# entropy_mesh = openmc.RegularMesh.from_rect_lattice(lattice = active_core_lattice, division = 1, name = 'Entropy mesh')

settings.entropy_mesh = entropy_mesh

# UFS mesh:

# settings.ufs_mesh = entropy_mesh

# Simulation parameters:

settings.run_mode = 'eigenvalue'
settings.photon_transport = False
settings.energy_mode = 'continuous-energy'

settings.temperature = {'default': T_cool, 'method': 'interpolation', 'range': [500, 3000], 'multipole': True}
settings.resonance_scattering = {'enable': True, 'method': 'rvs', 'energy_min': 0.01, 'energy_max': 1000.0}

settings.particles = n_particles
settings.generations_per_batch = n_generations_per_batch
settings.inactive = 0
settings.batches = (n_inactive + n_active_before_reset + n_active_after_reset)*(len(time_steps) + 1)

settings.no_reduce = False

settings.confidence_intervals = False

settings.verbosity = 7

settings.output = {'path': output_address, 'summary': True, 'tallies': False}

# %% Exporting XML files:

# model = openmc.model.Model(geometry = geometry, materials = materials, settings = settings, tallies = tallies, plots = None)
# model.export_to_model_xml(path = './', remove_surfs = False)

materials.export_to_xml()
geometry.export_to_xml()
tallies.export_to_xml()
settings.export_to_xml()

# %% Running the simulation

# openmc.run(threads = 16, geometry_debug = False)

# %% Geometry ploting mode:

# Assembly radial plot:

# assembly_pos = [0.0, 0.0]

# assembly_plot_radial = openmc.Plot(name = 'Assembly plot radial')
# assembly_plot_radial.basis = 'xy'
# assembly_plot_radial.origin = (assembly_pos[0], assembly_pos[1], 0.0)
# assembly_plot_radial.width = (2*N*pitch, 2*N*pitch)
# assembly_plot_radial.pixels = (10000, 10000)
# assembly_plot_radial.color_by = 'material'
# assembly_plot_radial.show_overlaps = True
# assembly_plot_radial.overlap_color = 'black'

# Assembly axial plot:

# assembly_plot_axial = openmc.Plot(name = 'Assembly plot axial')
# assembly_plot_axial.basis = 'xz'
# assembly_plot_axial.origin = (assembly_pos[0], assembly_pos[1] + 5*pitch/2, 0.0)
# assembly_plot_axial.width = (N*pitch, height + 2*axial_reflector_thickness)
# assembly_plot_axial.pixels = (5000, 5000)
# assembly_plot_axial.color_by = 'material'
# assembly_plot_axial.show_overlaps = True
# assembly_plot_axial.overlap_color = 'black'

# reference_color_dict = {'UOX 2.1%': 'yellow', 'UOX 2.6%': 'pink', 'UOX 3.2%': 'orange', 'Helium': 'red', 'Zircaloy 4': 'gray', 'Water': 'lightblue', 'AgInCd': 'black', 'Borosilicate Glass 12.5%': 'green', 'Stainless Steel 304': 'silver', 'Air': 'azure'}
# mat_color_dict = {}

# for mat in materials:
#     mat_color_dict[mat] = reference_color_dict[mat.name]

# assembly_plot_axial.colors = mat_color_dict

# Full core plot:

# model_radius = core_barrel_inner_radius + core_barrel_thickness

# full_core_plot = openmc.Plot(name = 'Full Core Plot')
# full_core_plot.basis = 'xy'
# full_core_plot.origin = (0.0, 0.0, 0.0)
# full_core_plot.width = (2*model_radius, 2*model_radius)
# full_core_plot.pixels = (10000, 10000)
# full_core_plot.color_by = 'material'
# full_core_plot.show_overlaps = True
# full_core_plot.overlap_color = 'black'

# # Exporting the plots to XML:

# geometry_plots = openmc.Plots([assembly_plot_radial])
# geometry_plots.export_to_xml()

# # Running in geometry plotting mode:

# openmc.plot_geometry()