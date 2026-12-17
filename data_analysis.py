#!/usr/bin/env python
# coding: utf-8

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

#%% Import libraries:

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import Normalize
import openmc
import openmc.deplete
from inputs import *
from TH_functions import *
from plot_functions import *

plt.rcParams.update({
    "text.usetex": True,
    "pgf.texsystem": "pdflatex",
    "pgf.rcfonts": False,
    'font.family': 'serif',
    'text.latex.preamble': r'\usepackage{mathptmx}',
    'font.size': 12,
    'axes.titlesize': 12,
    'axes.labelsize': 12,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'legend.fontsize': 12,
    'axes.labelpad': 8,
})

# %% DEPLETION RESULTS

depletion_results = openmc.deplete.Results(filename = None)

times = [0.0]

for step in range(len(time_steps)):
    results = openmc.deplete.Results(filename = f'./depletion_results_step_{step}.h5')
    for sub_step in range(len(results) - 1):
        depletion_results.append(results[sub_step])
        times.append(float(times[-1] + (results[sub_step].time[1] - results[sub_step].time[0])))

depletable_materials = openmc.Materials.from_xml(path = './depletable_materials.xml')

nuclide_list = ['U235', 'U238', 'Pu239', 'B10', 'B11', 'I135', 'Xe135', 'Pm149', 'Sm149']

mass_dict = {}

for nuc in nuclide_list:
    total_mass = np.array([0.0]*(len(times) - 1))
    for mat in depletable_materials:
        total_mass = total_mass + depletion_results.get_mass(mat = str(mat.id), nuc = nuc, mass_units = 'kg', time_units = 's')[1]
    mass_dict[nuc] = total_mass

#%%

plot_nuclide = 'U235'
MASS = plt.figure(figsize = (8, 6))
GMASS = MASS.add_subplot(111)
GMASS.set_title(f'Massa total de {plot_nuclide}', math_fontfamily = 'cm', size = 16, pad = 12)
GMASS.set_ylabel('Massa $(kg)$', math_fontfamily = 'cm', size = 12)
GMASS.set_xlabel('Tempo $(h)$', math_fontfamily = 'cm', size = 12)
GMASS.plot(np.array(times[:-1])/(60*60), mass_dict[plot_nuclide], 'ro', markersize = 2)

# %% Extract data from output files

# Burnup step:

burnup_step = 12

# Opening the statepoint file:

SP = openmc.StatePoint(f'./statepoint_burnup_step_{burnup_step}.h5')

# Retrieving tallies from the statepoint file:

universe_tally = SP.get_tally(name = 'Universe tally')
print(universe_tally)

energy_tally = SP.get_tally(name = 'Energy tally')
print(energy_tally)

assembly_mesh_tally = SP.get_tally(name = 'Assembly mesh tally')
print(assembly_mesh_tally)

pin_mesh_tally = SP.get_tally(name = 'Pin mesh tally')
print(pin_mesh_tally)

# Getiing assembly-wise burnup values:

if burnup_step == 0:
    
    assembly_burnup_array = np.zeros(shape = (n_axial_levels, N, N))

if burnup_step > 0:

    assembly_burnup_array = np.load(f'./assembly_burnup_step_{burnup_step - 1}.npy')

# %% SOURCE CONVERGENCE

keff = SP.k_generation
entropy = SP.entropy

CONV1 = plt.figure(figsize = (8, 6))
GCONV1 = CONV1.add_subplot(111)
GCONV1.plot(keff, '-r', linewidth = 0.75)
#GCONV1.set_title('Convergence of $k_{eff}$', math_fontfamily = 'cm', size = 16, pad = 12)
GCONV1.set_xlabel('Batch', size = 12)
GCONV1.set_ylabel('$k_{eff}$', math_fontfamily = 'cm', size = 12)
for i in range(len(keff) + 300):
    if i%300 == 0:
        GCONV1.axvline(x = i, color = 'gray', linestyle = ':', linewidth = 1.0)
GCONV1.set_xticks([0, 600, 1200, 1800, 2400, 3000, 3600])
CONV1.savefig('keff_vs_batch.svg', format = 'svg', bbox_inches = 'tight')

CONV2 = plt.figure(figsize = (8, 6))
GCONV2 = CONV2.add_subplot(111)
GCONV2.plot(entropy, '-g', linewidth = 0.75)
#GCONV2.set_title('Convergence of Source Distribuition', size = 16, pad = 12)
GCONV2.set_xlabel('Batch', size = 12)
GCONV2.set_ylabel('Entropy (bits)', size = 12);
for i in range(len(entropy) + 300):
    if i%300 == 0:
        GCONV2.axvline(x = i, color = 'gray', linestyle = ':', linewidth = 1.0)
GCONV2.set_xticks([0, 600, 1200, 1800, 2400, 3000, 3600])
GCONV2.set_ylim(11.41, 11.56)
CONV2.savefig('entropy_vs_batch.svg', format = 'svg', bbox_inches = 'tight')

SP.keff

# %% NEUTRON ENERGY SPECTRUM

flux_spectrum = energy_tally.get_values(scores = ['flux'], filters = [], filter_bins = [], nuclides = [], value = 'mean').flatten()

flux_spectrum_std_dev = energy_tally.get_values(scores = ['flux'], filters = [], filter_bins = [], nuclides = [], value = 'std_dev').flatten()

energy_bins = energy_tally.filters[0].values

energy_values = (np.diff(energy_bins)/2) + energy_bins[:999]

SPECTRUM1 = plt.figure(figsize = (8, 6))
GSPECTRUM1 = SPECTRUM1.add_subplot(111)
GSPECTRUM1.loglog(energy_values, flux_spectrum[:]/np.diff(energy_bins), base = 10, linewidth = 1)
GSPECTRUM1.fill_between(energy_values, (flux_spectrum[:] - flux_spectrum_std_dev)/np.diff(energy_bins), (flux_spectrum[:] + flux_spectrum_std_dev)/np.diff(energy_bins), alpha = 0.3)
GSPECTRUM1.set_title('Neutron Flux Spectrum', size = 16, pad = 12)
GSPECTRUM1.set_xlabel('Energy $(\,eV\,\,)$', math_fontfamily = 'cm', size = 12)
GSPECTRUM1.set_ylabel('Flux $(cm^{-2}s^{-1})$', math_fontfamily = 'cm', size = 12);

flux_spectrum_rel_unc = energy_tally.get_values(scores = ['flux'], filters = [], filter_bins = [], nuclides = [], value = 'rel_err').flatten()

SPECTRUM2 = plt.figure(figsize = (8, 6))
GSPECTRUM2 = SPECTRUM2.add_subplot(111)
GSPECTRUM2.hist(flux_spectrum_rel_unc, bins = 100)
GSPECTRUM2.set_title('NFS Relative Uncertainty', size = 16, pad = 12)
GSPECTRUM2.set_xlabel('Relative Uncertainty', size = 12)
GSPECTRUM2.set_ylabel('Number of bins', size = 12);

#%% NORMALIZATION FACTOR

total_heating = universe_tally.get_values(scores = ['fission-q-recoverable'], filters = [], filter_bins = [], nuclides = [], value = 'mean')[0][0][0]

N_factor = norm_factor(reactor_power, total_heating)

#%% THERMAL-HYDRAULICS DATA

# Interpolating polynomials for coolant data:

h_to_T, T_to_h = water_h_T(water_data_address)

h_to_rho, rho_to_h = water_h_rho(water_data_address)

h_to_mu, mu_to_h = water_h_mu(water_data_address)

h_to_cp, cp_to_h = water_h_cp(water_data_address)

h_to_k, k_to_h = water_h_k(water_data_address)

#%%

core_map = np.load(core_map_address)

# %% ASSEMBLY MESH RESULTS

# Raw output array:

output_array = assembly_mesh_tally.get_values(scores = ['fission-q-recoverable'], filters = [], filter_bins = [], nuclides = [], value = 'mean').reshape((n_axial_levels, NA, NA))

# Auxiliary bool array:

bool_array = np.full((n_axial_levels, NA, NA), True)

for i in range(NA):
    for j in range(NA):
        for k in range(n_axial_levels):
            if output_array[k, j, i] > 0.0:
                bool_array[k, j, i] = True
            else:
                bool_array[k, j, i] = False

# Power peak factor:

q_array = output_array*eV*N_factor

q_array_radial = np.sum(a = q_array, axis = 0)

ppf_array = q_array_radial/np.mean(a = q_array_radial, where = bool_array[0])

ppf_max = np.max(ppf_array)

plot_assembly(ppf_array, NA, core_map, '', '')

#%%

# Reference results:

# reference_array = np.load('./HFP_0_MWd_kgU_manual.npy')

# percent_deviation_array = ((reference_array - ppf_array)/reference_array)*100

# plot_assembly(percent_deviation_array, NA, core_map)

# Assembly power:

assembly_power_array = q_array_radial/1e6

plot_assembly(assembly_power_array, NA, core_map, 'Potência por EC', ' MW')

# Linear power:

ql_array = (q_array/(height/n_axial_levels))/(n_fuel_rods/n_assemblies)

axial_domain = np.linspace(-height/2, height/2, n_axial_levels + 1, endpoint = True)
plot_points = axial_domain[:-1] + (height/(2*n_axial_levels))

AXPOW = plt.figure(figsize = (8, 6))
GAXPOW = AXPOW.add_subplot(111)
GAXPOW.set_title('Potência linear (média por EC)', math_fontfamily = 'cm', size = 16, pad = 12)
GAXPOW.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GAXPOW.set_xlabel('Potência linear $(W/cm)$', math_fontfamily = 'cm', size = 12)
for i in range(NA):
    for j in range(NA):
        if core_map[j, i] != -1:
                GAXPOW.plot(ql_array[:, j, i], plot_points, '-', linewidth = 1)
AXPOW.tight_layout()

average_ql = np.mean(a = ql_array, where = bool_array)
max_ql = np.max(ql_array)
print(average_ql, max_ql)

# Temperature distributions:

fuel_temp_array = np.zeros(shape = (n_axial_levels, NA, NA))
gap_temp_array = np.zeros(shape = (n_axial_levels, NA, NA))
clad_temp_array = np.zeros(shape = (n_axial_levels, NA, NA))
coolant_enthalpy_array = np.zeros(shape = (n_axial_levels, NA, NA))
coolant_temp_array = np.zeros(shape = (n_axial_levels, NA, NA))
coolant_dens_array = np.zeros(shape = (n_axial_levels, NA, NA))

for i in range(NA):
    for j in range(NA):
        if core_map[j, i] != -1:
            h_in = T_to_h(T_in)
            for k in range(n_axial_levels):
                BU = assembly_burnup_array[k, j, i]
                TH_results = node_TH_feedback(q_array[k, j, i]/(n_fuel_rods/n_assemblies), wo_Gd2O3, BU, height, n_axial_levels, h_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)
                fuel_temp_array[k,j,i] = TH_results[0]
                gap_temp_array[k,j,i] = TH_results[1]
                clad_temp_array[k,j,i] = TH_results[2]
                coolant_temp_array[k,j,i] = TH_results[3]
                coolant_enthalpy_array[k,j,i] = TH_results[4]
                coolant_dens_array[k,j,i] = TH_results[-1]
                h_in = TH_results[-2]

# Maximum temperatures:

max_fuel_temp = np.max(a = fuel_temp_array)
max_gap_temp = np.max(a = gap_temp_array)
max_clad_temp = np.max(a = clad_temp_array)
max_coolant_temp = np.max(a = coolant_temp_array)

# Average temperatures:

average_fuel_temp = np.mean(a = fuel_temp_array, where = bool_array)
average_gap_temp = np.mean(a = gap_temp_array, where = bool_array)
average_clad_temp = np.mean(a = clad_temp_array, where = bool_array)
average_coolant_temp = np.mean(a = coolant_temp_array, where = bool_array)

# Axial temperature profile:

TEMP = plt.figure(figsize = (8, 6))
GTEMP = TEMP.add_subplot(111)
GTEMP.set_title('Perfil de temperature axial do combustível (média por EC)', math_fontfamily = 'cm', size = 16, pad = 12)
GTEMP.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GTEMP.set_xlabel('Temperatura $(K)$', math_fontfamily = 'cm', size = 12)

for i in range(NA):
    for j in range(NA):
        if core_map[j, i] != -1:
            GTEMP.plot(fuel_temp_array[:,j,i], plot_points, '-', linewidth = 1)

# Assembly maximum temperatures:

max_temp_array = np.zeros(shape = (NA, NA))

for i in range(NA):
    for j in range(NA):
        if core_map[j, i] != -1:
            max_temp_array[j, i] = np.max(a = fuel_temp_array[:, j, i])

plot_assembly(max_temp_array, NA, core_map, 'Temperatura máxima do combustível', ' K')

# Coolant output properties:

coolant_output_temp_array = coolant_temp_array[-1,:,:]

coolant_output_enthalpy_array = coolant_enthalpy_array[-1,:,:]

coolant_output_dens_array = coolant_dens_array[-1,:,:]

plot_assembly(coolant_output_temp_array, NA, core_map, 'Temperatura de saída do refrigerante', ' K')

# Enthalpy rise factor:

input_enthalpy = T_to_h(T_in)

enthalpy_rise_factor_array = coolant_output_enthalpy_array/input_enthalpy

max_enthalpy_rise_factor = np.max(enthalpy_rise_factor_array)

# Find the position of maximum fuel temperature:

fuel_max_temp_pos = np.where(fuel_temp_array == max_fuel_temp)

fuel_max_temp_pos = [fuel_max_temp_pos[0], fuel_max_temp_pos[1], fuel_max_temp_pos[2]]

# Plot the axial and radial temperature profiles in the position of maximum fuel temperature:

z, x, y = fuel_max_temp_pos

TEMP = plt.figure(figsize = (8, 6))
GTEMP = TEMP.add_subplot(111)
GTEMP.set_title('Perfil de temperature axial do EC mais quente', math_fontfamily = 'cm', size = 16, pad = 12)
GTEMP.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GTEMP.set_xlabel('Temperatura $(K)$', math_fontfamily = 'cm', size = 12)

GTEMP.plot(fuel_temp_array[:, x, y], plot_points, color = 'red', label = 'Pastilha.')
GTEMP.plot(gap_temp_array[:, x, y], plot_points, color = 'darkorange', label = 'Gap.')
GTEMP.plot(clad_temp_array[:, x, y], plot_points, color = 'limegreen', label = 'Revestimento.')
GTEMP.plot(coolant_temp_array[:, x, y], plot_points, color = 'steelblue', label = 'Refrigerante.')

GTEMP.legend()

# plot_radial_temp(z, q_array[:, x, y]/(n_fuel_rods/n_assemblies), height, n_axial_levels, T_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)

#%% VOXEL PLOT

# Array to plot in 3D:

values = np.copy(q_array)/1e6

values[:13, :7, 6:] = False

# Normalize values for colormap:
    
norm = Normalize(vmin = values.min(), vmax = values.max())

colors = cm.jet(norm(values))

# Create the plot:

VOX = plt.figure(figsize = (8, 8))
GVOX = VOX.add_subplot(111, projection = '3d')
#GVOX.set_title('Distribuição de potência', math_fontfamily = 'cm', size = 16, pad = 0)
#GVOX.set_xlabel('Eixo Z', size = 12, labelpad = 10)
#GVOX.set_ylabel('Eixo X', size = 12, labelpad = 10)
#GVOX.set_zlabel('Eixo Y', size = 12, labelpad = 10)

# Plot voxels with color mapping:
    
GVOX.voxels(values, facecolors = colors, edgecolor = 'k')

# Add a colorbar:

mappable = cm.ScalarMappable(norm = norm, cmap = cm.jet)
#VOX.colorbar(mappable, ax = GVOX, shrink = 0.5, pad = 0.0)

# Adjust the inital view position:

GVOX.view_init(elev = 25, azim = -150)

# plt.savefig(fname = './voxel_plot.png', transparent = True, format = 'png', bbox_inches = 'tight')

# %% PIN MESH RESULTS

# Raw output array:

output_array = pin_mesh_tally.get_values(scores = ['fission-q-recoverable'], filters = [], filter_bins = [], nuclides = [], value = 'mean').reshape((n_axial_levels, N*NA, N*NA))

# Auxiliary bool array:

bool_array = np.full((n_axial_levels, N*NA, N*NA), True)

for i in range(N*NA):
    for j in range(N*NA):
        for k in range(n_axial_levels):
            if output_array[k, j, i] > 0.0:
                bool_array[k, j, i] = True
            else:
                bool_array[k, j, i] = False

# Power peak factor:

q_array = output_array*eV*N_factor

q_array_radial = np.sum(a = q_array, axis = 0)

ppf_array = q_array_radial/np.mean(a = q_array_radial, where = bool_array[0])

ppf_max = np.max(ppf_array)

plot_pin(ppf_array, N, NA, 'Fatores de potência no pino')

# Reference results:

# reference_array = np.load('./HFP_0_MWd_kgU_manual.npy')

# percent_deviation_array = ((reference_array - ppf_array)/reference_array)*100

# plot_assembly(percent_deviation_array, NA, core_map)

# Pin power:

pin_power_array = q_array_radial/1e3

plot_pin(pin_power_array, N, NA, 'Potência por pino')

# Linear power:

ql_array = q_array/(height/n_axial_levels)

axial_domain = np.linspace(-height/2, height/2, n_axial_levels + 1, endpoint = True)
plot_points = axial_domain[:-1] + (height/(2*n_axial_levels))

plot_polynomial = np.polynomial.Polynomial.fit(plot_points, ql_array[:, 100, 100], 8)

plot_domain = np.linspace(-height/2, height/2, 1000, endpoint = True)

AXPOW = plt.figure(figsize = (8, 6))
GAXPOW = AXPOW.add_subplot(111)
GAXPOW.set_title('Potência linear', math_fontfamily = 'cm', size = 16, pad = 12)
GAXPOW.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GAXPOW.set_xlabel('Potência linear $(W/cm)$', math_fontfamily = 'cm', size = 12)
GAXPOW.plot(ql_array[:, 100, 100], plot_points, '-', linewidth = 1)
GAXPOW.plot(plot_polynomial(plot_domain), plot_domain, '-', linewidth = 1)
GAXPOW.plot()
AXPOW.tight_layout()

average_ql = np.mean(a = ql_array, where = bool_array)
max_ql = np.max(ql_array)

# Temperature distributions:

fuel_temp_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))
gap_temp_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))
clad_temp_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))
coolant_enthalpy_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))
coolant_temp_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))
coolant_dens_array = np.zeros(shape = (n_axial_levels, N*NA, N*NA))

for i in range(N*NA):
    for j in range(N*NA):
        TH_results = TH_feedback(q_array[:,j,i], wo_Gd2O3, height, n_axial_levels, T_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)
        fuel_temp_array[:,j,i] = TH_results[0]
        gap_temp_array[:,j,i] = TH_results[1]
        clad_temp_array[:,j,i] = TH_results[2]
        coolant_temp_array[:,j,i] = TH_results[3]
        coolant_enthalpy_array[:,j,i] = TH_results[4]
        coolant_dens_array[:,j,i] = TH_results[5]

for i in range(NA):
    for j in range(NA):
        if core_map[j, i] != -1:
            h_in = T_to_h(T_in)
            for k in range(n_axial_levels):
                BU = assembly_burnup_array[k, j, i]
                TH_results = node_TH_feedback(q_array[k, j, i]/(n_fuel_rods/n_assemblies), wo_Gd2O3, BU, height, n_axial_levels, h_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)
                fuel_temp_array[k,j,i] = TH_results[0]
                gap_temp_array[k,j,i] = TH_results[1]
                clad_temp_array[k,j,i] = TH_results[2]
                coolant_temp_array[k,j,i] = TH_results[3]
                coolant_enthalpy_array[k,j,i] = TH_results[4]
                coolant_dens_array[k,j,i] = TH_results[-1]
                h_in = TH_results[-2]

# Maximum temperatures:

max_fuel_temp = np.max(a = fuel_temp_array)
max_gap_temp = np.max(a = gap_temp_array)
max_clad_temp = np.max(a = clad_temp_array)
max_coolant_temp = np.max(a = coolant_temp_array)

# Average temperatures:

average_fuel_temp = np.mean(a = fuel_temp_array, where = bool_array)
average_gap_temp = np.mean(a = gap_temp_array, where = bool_array)
average_clad_temp = np.mean(a = clad_temp_array, where = bool_array)
average_coolant_temp = np.mean(a = coolant_temp_array, where = bool_array)

# Axial temperature profile:

TEMP = plt.figure(figsize = (8, 6))
GTEMP = TEMP.add_subplot(111)
GTEMP.set_title('Perfil de temperature axial', math_fontfamily = 'cm', size = 16, pad = 12)
GTEMP.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GTEMP.set_xlabel('Temperatura $(K)$', math_fontfamily = 'cm', size = 12)
GTEMP.plot(fuel_temp_array[:, 70, 70], plot_points, '-', linewidth = 1)

# Coolant output properties:

coolant_output_temp_array = coolant_temp_array[-1,:,:]

coolant_output_enthalpy_array = coolant_enthalpy_array[-1,:,:]

coolant_output_dens_array = coolant_dens_array[-1,:,:]

# Assembly maximum values:

plot_assembly_max(fuel_temp_array, N, NA, core_map, 'Temperatura máxima do combustível de cada EC', ' K')

# Enthalpy rise factor:

input_enthalpy = T_to_h(T_in)

enthalpy_rise_factor_array = coolant_output_enthalpy_array/input_enthalpy

max_enthalpy_rise_factor = np.max(enthalpy_rise_factor_array)

# Find the position of maximum fuel temperature:

fuel_max_temp_pos = np.where(fuel_temp_array == max_fuel_temp)

fuel_max_temp_pos = [fuel_max_temp_pos[0][0], fuel_max_temp_pos[1][0], fuel_max_temp_pos[2][0]]

# Plot the axial and radial temperature profiles in the position of maximum fuel temperature:

z, x, y = fuel_max_temp_pos

TEMP = plt.figure(figsize = (8, 6))
GTEMP = TEMP.add_subplot(111)
GTEMP.set_title('Perfil de temperature axial', math_fontfamily = 'cm', size = 16, pad = 12)
GTEMP.set_ylabel('Posição axial $(cm)$', math_fontfamily = 'cm', size = 12)
GTEMP.set_xlabel('Temperatura $(K)$', math_fontfamily = 'cm', size = 12)

GTEMP.plot(fuel_temp_array[:, x, y], plot_points, color = 'red', label = 'Pastilha.')
GTEMP.plot(gap_temp_array[:, x, y], plot_points, color = 'darkorange', label = 'Gap.')
GTEMP.plot(clad_temp_array[:, x, y], plot_points, color = 'limegreen', label = 'Revestimento.')
GTEMP.plot(coolant_temp_array[:, x, y], plot_points, color = 'steelblue', label = 'Refrigerante.')

GTEMP.legend()

# plot_radial_temp(z, q_array[:, x, y], height, n_axial_levels, T_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel, T_gap, T_clad, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k)

#%%

# Plot detailed assembly values:

plot_intra_assembly(ppf_array, N, NA, 3, 3, 'Fatores de potência no pino')
