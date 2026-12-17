#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import pandas as pd
# import matplotlib.pyplot as plt

# Density of helium as a function of temperature and pressure [g/cm³]:

def helium_density(T, p):
    
    '''
    This function calculates the density of helium using the ideal gas law. It
    takes the temperature in K and the pressure in P and returns the density in
    g/cm3.
    '''
    
    M = 4.002602e-3   # kg/mol
    R = 8.314472      # J/K*mol
    rho = (p*M)/(R*T) # kg/m³
    
    return rho/1000

def UO2_Gd2O3_density(wo_UO2, wo_Gd2O3):
    
    '''
    This function calculates the density of the UO2-Gd2O3 mixture as described at (Freitas, A. C., 2024).
    '''
    
    rho = 1/((wo_UO2/10.96) + (wo_Gd2O3/7.41))
    
    return rho

# Conversion factor from eV to Joule [J/eV]:

eV = 1.602176634*(10**(-19))

# Function to interpolate enthalpy and temperature data:

def water_h_T(data_file_path):
    
    df = pd.read_csv(data_file_path, delimiter = "\t")
    
    enthalpy_array = df["Enthalpy (kJ/kg)"].to_numpy()*1000 # J/kg
    
    temperature_array = df["Temperature (K)"].to_numpy() # K
    
    h_to_T = np.polynomial.Polynomial.fit(enthalpy_array, temperature_array, 8)
    
    T_to_h = np.polynomial.Polynomial.fit(temperature_array, enthalpy_array, 8)
    
    return h_to_T, T_to_h

# Function to interpolate enthalpy and density data:

def water_h_rho(data_file_path):
    
    df = pd.read_csv(data_file_path, delimiter = "\t")
    
    enthalpy_array = df["Enthalpy (kJ/kg)"].to_numpy()*1000 # J/kg
    
    density_array = df["Density (kg/m3)"].to_numpy() # kg/m3
    
    h_to_rho = np.polynomial.Polynomial.fit(enthalpy_array, density_array, 8)
    
    rho_to_h = np.polynomial.Polynomial.fit(density_array, enthalpy_array, 8)
    
    return h_to_rho, rho_to_h

# Function to interpolate enthalpy and viscosity data:

def water_h_mu(data_file_path):
    
    df = pd.read_csv(data_file_path, delimiter = "\t")
    
    enthalpy_array = df["Enthalpy (kJ/kg)"].to_numpy()*1000 # J/kg
    
    viscosity_array = df["Viscosity (Pa*s)"].to_numpy() # Pa*s
    
    h_to_mu = np.polynomial.Polynomial.fit(enthalpy_array, viscosity_array, 8)
    
    mu_to_h = np.polynomial.Polynomial.fit(viscosity_array, enthalpy_array, 8)
    
    return h_to_mu, mu_to_h

# Function to interpolate enthalpy and specific heat data:

def water_h_cp(data_file_path):
    
    df = pd.read_csv(data_file_path, delimiter = "\t")
    
    enthalpy_array = df["Enthalpy (kJ/kg)"].to_numpy()*1000 # J/kg
    
    cp_array = df["Cp (J/g*K)"].to_numpy()*1000 # J/kg*K
    
    h_to_cp = np.polynomial.Polynomial.fit(enthalpy_array, cp_array, 8)
    
    cp_to_h = np.polynomial.Polynomial.fit(cp_array, enthalpy_array, 8)
    
    return h_to_cp, cp_to_h

# Function to interpolate enthalpy and thermal conductivity:

def water_h_k(data_file_path):
    
    df = pd.read_csv(data_file_path, delimiter = "\t")
    
    enthalpy_array = df["Enthalpy (kJ/kg)"].to_numpy()*1000 # J/kg
    
    k_array = df["Therm. Cond. (W/m*K)"].to_numpy() # W/m*K
    
    h_to_k = np.polynomial.Polynomial.fit(enthalpy_array, k_array, 8)
    
    k_to_h = np.polynomial.Polynomial.fit(k_array, enthalpy_array, 8)
    
    return h_to_k, k_to_h

# Function to calculate the tally normalization factor:

def norm_factor(reactor_power, nuclear_heating_tally):
    
    # Estimated total power [W]:
    
    power = (reactor_power*1e6)
    
    # Total heating [J/particle]:
    
    H = nuclear_heating_tally*eV
    
    # Normalization factor [particle/second]:
    
    N_factor = power/H
    
    return N_factor

# Function to calculate the coolant thermal-hydraulic parameters:

# def coolant_feedback(axial_power_values, n_axial_levels, T_in, total_mass_flow, n_channels, T_to_h, h_to_T, h_to_rho):
    
#     # Calculating the channel inlet enthalpy:

#     h_in = T_to_h(T_in) # J/kg
    
#     # List for cell average enthalpy values:
    
#     h_list = []
    
#     # Calculating the axial enthalpy distribution:
    
#     for k in range(n_axial_levels):
#         h_out = h_in + (axial_power_values[k]/(total_mass_flow/n_channels)) # J/kg
#         h_average = (h_out + h_in)/2
#         h_list.append(h_average)
#         h_in = h_out
    
#     h_array = np.array(h_list)
    
#     # Calculating the axial temperature distribution:
    
#     T_array = h_to_T(h_array) # K
    
#     # Calculanting the axial density distribution:
    
#     rho_array = h_to_rho(h_array) # kg/m3
    
#     return h_array, T_array, rho_array

def coolant_feedback(pin_power, h_in, total_mass_flow, n_channels, T_to_h, h_to_T, h_to_rho):
    
    # Calculating the node inlet enthalpy:
    
    # h_in = T_to_h(T_in) # J/kg
    
    # Calculating the node outlet and average enthalpies:
    
    h_out = h_in + (pin_power/(total_mass_flow/n_channels)) # J/kg
    h_ave = (h_out + h_in)/2
    
    # Calculating the node average temperature:
    
    T_ave = h_to_T(h_ave) # K
    
    # Calculanting the node average density:
    
    rho_ave = h_to_rho(h_ave) # kg/m3
    
    return h_ave, T_ave, rho_ave, h_out

# Function to compute the Prandtl number:

def Prandtl(cp_cool, mu_cool, k_cool):
    
    Pr = cp_cool*mu_cool/k_cool
    
    return Pr

# Function to compute the Reynolds number:

def Reynolds(channel_mass_flow, D_h, mu_cool):
    
    Re = channel_mass_flow*D_h/mu_cool
    
    return Re

# Weisman correlation to compute the Nusselt number as a function of coolant enthalpy:

def Nusselt(Re, Pr, pitch_m, fuel_rod_diameter):
    
    Nu = 0.023*(Re**(0.8))*(Pr**(0.4))*((1.826*(pitch_m/fuel_rod_diameter)) - 1.0430)
    
    return Nu

# Presser correlation to compute the Nusselt number:

# def Nusselt(Re, Pr, pitch_m, fuel_rod_diameter):
    
#     Nu = 0.023*(Re**(0.8))*(Pr**(0.4))*(0.9217 + 0.1478*(pitch_m/fuel_rod_diameter) - 0.1130*np.exp(-7*((pitch_m/fuel_rod_diameter) - 1)))
    
#     return Nu

# Function to compute the convective heat transfer coefficient:

def conv_heat_transf_coeff(k_cool, Nu, D_h):
    
    h_s = k_cool*Nu/D_h
    
    return h_s

# Function to compute the cladding outer surface temperature:

def clad_out_temp(ql, fuel_rod_diameter, T_ext, h_s):
    
    qll = (ql*100)/(np.pi*fuel_rod_diameter)
    
    T_clad_out = qll/h_s + T_ext
    
    return T_clad_out

# Thermal conductivity of Zircaloy-4 for T < 2098 K in W/m*K:

def k_zircaloy(T):
    
    k = 7.51 + 2.09*1e-2*T - 1.45*1e-5*(T**2) + 7.67*1e-9*(T**3)

    return k

# Thermal strain of UO2 (FTHEXP with FRAPCON-3.4/FRAPTRAN-1.4 constants, NUREG/CR-7024), T in K:

def UO2_thermal_strain(T):

    k_B = 1.380649e-23 # J/K

    epsilon = 9.8e-6*T - 2.61e-3 + 3.16e-1*np.exp(-1.32e-19/(k_B*T))

    return epsilon

# Diametral thermal strain of Zircaloy for T < 1073 K (CTHEXP of FRAPCON-3.4/FRAPTRAN-1.4, NUREG/CR-7024), T in K:

def zircaloy_thermal_strain(T):

    epsilon = 6.721e-6*T - 2.07e-3

    return epsilon

# Hot fuel outer radius and clad inner radius in m:

def hot_gap_radii(T_fuel_average, T_clad_average, fuel_outer_radius, gap_outer_radius, T_ref = 293.15):

    fuel_outer_radius_hot = fuel_outer_radius*(1 + UO2_thermal_strain(T_fuel_average) - UO2_thermal_strain(T_ref))

    gap_outer_radius_hot = gap_outer_radius*(1 + zircaloy_thermal_strain(T_clad_average) - zircaloy_thermal_strain(T_ref))

    # Minimum gap of 1 um (pellet-clad contact is not modeled):

    fuel_outer_radius_hot = min(fuel_outer_radius_hot, gap_outer_radius_hot - 1e-6)

    return fuel_outer_radius_hot, gap_outer_radius_hot

# Thermal conductivity of E-635 alloy for 400 K < T < 1500 K in W/m*K:

# def k_E635(T):
    
#     k = 10.583 + 348*(T**(-1)) + 1.04*1e-4*T + 8.735*1e-6*(T**2)
    
#     return k

# Average clad temperature:

def clad_feedback(ql, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out):
        
    T_m = T_clad_out + (ql*100/(4*np.pi*k_clad)) - (ql*100/(2*np.pi*k_clad))*(gap_outer_radius**2/((clad_outer_radius**2) - (gap_outer_radius**2)))*np.log(clad_outer_radius/gap_outer_radius)
    
    return T_m

# Clad radial temperature profile:

def clad_radial_temp(r, ql, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out):
    
    T_r = (ql*100/(2*np.pi*k_clad))*np.log(clad_outer_radius/r) + T_clad_out
        
    return T_r

# Stefan-Boltzmann constant:

sigma = 5.670374419*1e-8 # W*m**(-2)*K**(-4)

# Function to calculate the gap conductance in W/m**2*K:

# def gap_conductance(T_fuel_average, T_gap_average, T_fo, T_ci, gap_outer_radius, fuel_outer_radius):
    
#     # k_g = 15.8*1e-6*(T_gap_average**(0.79))*100 # W/m*K ; IAEA
    
#     k_g = 2.531*1e-3*(T_gap_average**(0.7146)) # W/m*K ; FRAPCON
    
#     gap_width = gap_outer_radius - fuel_outer_radius # m
    
#     delta_eff = gap_width + 1e-6 # TODREAS
    
#     d = 0
    
#     emiss_f = 0.78557 + 1.5263*1e-5*T_fuel_average # FRAPCON
    
#     emiss_c = 0.325 + 0.1246*1e6*d # FRAPCON
    
#     # h_g = (k_g/delta_eff) + (sigma/((1/emiss_f) + (1/emiss_c) - 1))*(((T_fo**4) - (T_ci**4))/(T_fo - T_ci)) # TODREAS
    
#     h_irr = sigma*(1/((1/emiss_f) + (fuel_outer_radius/gap_outer_radius)*((1/emiss_c) - 1)))*((T_fo**2) + (T_ci**2))*(T_fo + T_ci) # FRAPCON
    
#     h_cond = k_g/delta_eff # FRAPCON
    
#     return h_irr + h_cond

def gap_conductance(T_fuel_average, T_gap_average, T_fo, T_ci, gap_outer_radius, fuel_outer_radius):
    
    return 5.7*1000 # Todreas & Kazimi

# Function to calculate the gap temperature drop:

def gap_feedback(ql, gap_conductance, T_clad_in, fuel_outer_radius, gap_outer_radius):
    
    gap_mean_radius = (gap_outer_radius + fuel_outer_radius)/2
    
    qll = (ql*100)/(2*np.pi*gap_mean_radius)
    
    T_fuel_out = T_clad_in + qll/gap_conductance
    
    return T_fuel_out

# UO2 thermal conductivity in W/m*K:

def k_UO2_Gd2O3(T, gad, BU):
    
    A = 0.0452
    a = 1.1599
    B = 2.46*1e-4
    E = 3.5*1e9
    F = 16361
    g = 0.038*(BU**(0.28))
    Q = 6380
    h = 1/(1 + 396*np.exp(-Q/T))
    
    k = (1/(A + a*gad + B*T + 0.00187*BU + (1.0 - 0.9*np.exp(-0.04*BU))*g*h)) + (E/(T**2))*np.exp(-F/T)
    
    return k

# Average fuel temperature:

# def fuel_feedback(ql, k_UO2, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out):
    
#     T_m = (ql*100/(8*np.pi*k_UO2)) + T_fuel_out
    
#     return T_m

def fuel_feedback(ql, k_UO2, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out):
    
    T_centre = -(ql*100/(4*np.pi*k_UO2))*((0.0/fuel_outer_radius)**2) + (ql*100/(4*np.pi*k_UO2)) + T_fuel_out
    
    T_m = (4.0/9.0)*T_centre + (5.0/9.0)*T_fuel_out
    
    return T_m

# Fuel radial temperature profile:

def fuel_radial_temp(r, ql, k_UO2, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out):
    
    T_r = -(ql*100/(4*np.pi*k_UO2))*((r/fuel_outer_radius)**2) + (ql*100/(4*np.pi*k_UO2)) + T_fuel_out
    
    return T_r

# def TH_feedback(q_array, wo_gad, BU, height, n_axial_levels, T_in, total_mass_flow, n_channels, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_init, T_gap_init, T_clad_init, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k):
    
#     ql_array = q_array/(height/n_axial_levels)
    
#     h_cool, T_cool, rho_cool = coolant_feedback(q_array, n_axial_levels, T_in, total_mass_flow, n_channels, T_to_h, h_to_T, h_to_rho)
    
#     Pr = Prandtl(h_to_cp(h_cool), h_to_mu(h_cool), h_to_k(h_cool))
    
#     Re = Reynolds(channel_mass_flow, D_h, h_to_mu(h_cool))
    
#     Nu = Nusselt(Re, Pr, pitch_m, 2*clad_outer_radius)
    
#     h_s = conv_heat_transf_coeff(h_to_k(h_cool), Nu, D_h)
    
#     T_clad_out = clad_out_temp(ql_array, 2*clad_outer_radius, T_cool, h_s)
    
#     T_fuel_after = np.zeros(n_axial_levels)
#     T_gap_after = np.zeros(n_axial_levels)
#     T_clad_after = np.zeros(n_axial_levels)
    
#     T_fuel_init = np.array([T_fuel_init]*n_axial_levels)
#     T_gap_init = np.array([T_gap_init]*n_axial_levels)
#     T_clad_init = np.array([T_clad_init]*n_axial_levels)
    
#     delta_T_fuel = np.abs(T_fuel_after - T_fuel_init)
#     delta_T_gap = np.abs(T_gap_after - T_gap_init)
#     delta_T_clad = np.abs(T_clad_after - T_clad_init)
    
#     T_fuel_surface_init = T_fuel_init
    
#     while np.max([delta_T_fuel, delta_T_gap, delta_T_clad]) > 1e-3:
        
#         k_clad = k_zircaloy(T_clad_init)
        
#         T_clad_after = clad_feedback(ql_array, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
        
#         T_clad_in = clad_radial_temp(gap_outer_radius, ql_array, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
        
#         h_gap = gap_conductance(T_fuel_init, T_gap_init, T_fuel_surface_init, T_clad_in, gap_outer_radius, fuel_outer_radius)
        
#         T_fuel_out = gap_feedback(ql_array, h_gap, T_clad_in, fuel_outer_radius, gap_outer_radius)
        
#         T_fuel_surface_after = T_fuel_out
        
#         T_gap_after = (T_fuel_out + T_clad_in)/2
        
#         k_fuel = k_UO2_Gd2O3(T_fuel_init, wo_gad, BU)
        
#         T_fuel_after = fuel_feedback(ql_array, k_fuel, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out)
        
#         delta_T_fuel = np.abs(T_fuel_after - T_fuel_init)
#         delta_T_gap = np.abs(T_gap_after - T_gap_init)
#         delta_T_clad = np.abs(T_clad_after - T_clad_init)
        
#         # print(delta_T_fuel, delta_T_gap, delta_T_clad)
        
#         T_fuel_init = T_fuel_after
#         T_fuel_surface_init = T_fuel_surface_after
#         T_gap_init = T_gap_after
#         T_clad_init = T_clad_after
    
#     return T_fuel_after, T_gap_after, T_clad_after, T_cool, h_cool, rho_cool

def node_TH_feedback(pin_power, wo_gad, BU, height, n_axial_levels, h_in, total_mass_flow, n_channels, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_init, T_gap_init, T_clad_init, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k, fuel_heat_fraction = 1.0):
    
    '''
    This function operates as single pin and axial layer TH calculation. It is supposed to receive the tallied power and the coolant flow of a single pin.
    '''
    
    # Only part of the power is deposited in the fuel; the coolant receives all of it:

    linear_power = fuel_heat_fraction*pin_power/(height/n_axial_levels)

    h_cool, T_cool, rho_cool, h_cool_out = coolant_feedback(pin_power, h_in, total_mass_flow, n_channels, T_to_h, h_to_T, h_to_rho)
    
    Pr = Prandtl(h_to_cp(h_cool), h_to_mu(h_cool), h_to_k(h_cool))
    
    Re = Reynolds(channel_mass_flow, D_h, h_to_mu(h_cool))
    
    Nu = Nusselt(Re, Pr, pitch_m, 2*clad_outer_radius)
    
    h_s = conv_heat_transf_coeff(h_to_k(h_cool), Nu, D_h)
    
    T_clad_out = clad_out_temp(linear_power, 2*clad_outer_radius, T_cool, h_s)
    
    T_fuel_after = 0.0
    T_gap_after = 0.0
    T_clad_after = 0.0
    
    T_fuel_before = T_fuel_init
    T_gap_before = T_gap_init
    T_clad_before = T_clad_init
    
    delta_T_fuel = np.abs(T_fuel_after - T_fuel_before)
    delta_T_gap = np.abs(T_gap_after - T_gap_before)
    delta_T_clad = np.abs(T_clad_after - T_clad_before)
    
    T_fuel_surface_before = T_fuel_init
    
    while np.max([delta_T_fuel, delta_T_gap, delta_T_clad]) > 1e-3:
        
        k_clad = k_zircaloy(T_clad_before)
        
        T_clad_after = clad_feedback(linear_power, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
        
        T_clad_in = clad_radial_temp(gap_outer_radius, linear_power, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
        
        fuel_outer_radius_hot, gap_outer_radius_hot = hot_gap_radii(T_fuel_before, T_clad_before, fuel_outer_radius, gap_outer_radius)

        h_gap = gap_conductance(T_fuel_before, T_gap_before, T_fuel_surface_before, T_clad_in, gap_outer_radius_hot, fuel_outer_radius_hot)

        T_fuel_out = gap_feedback(linear_power, h_gap, T_clad_in, fuel_outer_radius_hot, gap_outer_radius_hot)

        T_fuel_surface_after = T_fuel_out
        
        T_gap_after = (T_fuel_out + T_clad_in)/2
        
        k_fuel = k_UO2_Gd2O3(T_fuel_before, wo_gad, BU)
        
        T_fuel_after = fuel_feedback(linear_power, k_fuel, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out)
        
        delta_T_fuel = np.abs(T_fuel_after - T_fuel_before)
        delta_T_gap = np.abs(T_gap_after - T_gap_before)
        delta_T_clad = np.abs(T_clad_after - T_clad_before)
        
        # print(delta_T_fuel, delta_T_gap, delta_T_clad)
        
        T_fuel_before = T_fuel_after
        T_fuel_surface_before = T_fuel_surface_after
        T_gap_before = T_gap_after
        T_clad_before = T_clad_after
    
    return T_fuel_after, T_gap_after, T_clad_after, T_cool, h_cool, h_cool_out, rho_cool

# def plot_radial_temp(k, q_array, wo_gad, height, n_axial_levels, T_in, total_mass_flow, n_total_rods, D_h, channel_mass_flow, pitch_m, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_init, T_gap_init, T_clad_init, T_to_h, h_to_T, h_to_rho, h_to_cp, h_to_mu, h_to_k):
      
#     h_cool, T_cool, rho_cool = coolant_feedback(q_array, n_axial_levels, T_in, total_mass_flow, n_total_rods, T_to_h, h_to_T, h_to_rho)
      
#     h_cool = h_cool[k]
#     T_cool = T_cool[k]
#     rho_cool = rho_cool[k]
      
#     ql_array = q_array[k]/(height/n_axial_levels)
      
#     Pr = Prandtl(h_to_cp(h_cool), h_to_mu(h_cool), h_to_k(h_cool))
      
#     Re = Reynolds(channel_mass_flow, D_h, h_to_mu(h_cool))
      
#     Nu = Nusselt(Re, Pr, pitch_m, 2*clad_outer_radius)
      
#     h_s = conv_heat_transf_coeff(h_to_k(h_cool), Nu, D_h)
      
#     T_clad_out = clad_out_temp(ql_array, 2*clad_outer_radius, T_cool, h_s)
      
#     T_fuel_after = 0
#     T_gap_after = 0
#     T_clad_after = 0
      
#     delta_T_fuel = np.abs(T_fuel_after - T_fuel_init)
#     delta_T_gap = np.abs(T_gap_after - T_gap_init)
#     delta_T_clad = np.abs(T_clad_after - T_clad_init)
      
#     T_fuel_surface_init = T_fuel_init
      
#     while np.max([delta_T_fuel, delta_T_gap, delta_T_clad]) > 1e-3:
          
#         print(delta_T_fuel, delta_T_gap, delta_T_clad)
          
#         k_clad = k_zircaloy(T_clad_init)
          
#         T_clad_after = clad_feedback(ql_array, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
          
#         T_clad_in = clad_radial_temp(gap_outer_radius, ql_array, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
          
#         h_gap = gap_conductance(T_fuel_init, T_gap_init, T_fuel_surface_init, T_clad_in, gap_outer_radius, fuel_outer_radius)
          
#         T_fuel_out = gap_feedback(ql_array, h_gap, T_clad_in, fuel_outer_radius, gap_outer_radius)
          
#         T_fuel_surface_after = T_fuel_out
          
#         T_gap_after = (T_fuel_out + T_clad_in)/2
          
#         k_fuel = k_UO2_Gd2O3(T_fuel_init, wo_gad)
          
#         T_fuel_after = fuel_feedback(ql_array, k_fuel, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out)
          
#         delta_T_fuel = np.abs(T_fuel_after - T_fuel_init)
#         delta_T_gap = np.abs(T_gap_after - T_gap_init)
#         delta_T_clad = np.abs(T_clad_after - T_clad_init)
          
#         # print(delta_T_fuel, delta_T_gap, delta_T_clad)
          
#         T_fuel_init = T_fuel_after
#         T_fuel_surface_init = T_fuel_surface_after
#         T_gap_init = T_gap_after
#         T_clad_init = T_clad_after
      
#     # Plot the radial temperature profile:
      
#     fuel_domain = np.linspace(0, fuel_outer_radius, 100)
#     # gap_domain = np.linspace(fuel_outer_radius, gap_outer_radius, 100)
#     clad_domain = np.linspace(gap_outer_radius, clad_outer_radius, 100)
      
#     fuel_radial_dist = fuel_radial_temp(fuel_domain, ql_array, k_fuel, h_gap, k_clad, fuel_outer_radius, gap_outer_radius, clad_outer_radius, T_fuel_out)
      
#     # T_gap_final = (T_fuel_out + T_clad_in)/2
      
#     clad_radial_dist = clad_radial_temp(clad_domain, ql_array, k_clad, gap_outer_radius, clad_outer_radius, T_clad_out)
        
#     TEMP = plt.figure(figsize = (8, 6))
#     GTEMP = TEMP.add_subplot(111)
#     GTEMP.set_title('Perfil radial de temperatura', size = 16, pad = 12)
#     GTEMP.set_xlabel('Posição radial $(cm)$', math_fontfamily = 'cm', size = 12)
#     GTEMP.set_ylabel('Temperatura $(K)$', math_fontfamily = 'cm', size = 12)
#     GTEMP.plot(fuel_domain*100, fuel_radial_dist, linestyle = '--', linewidth = 2, color = 'red', label = 'Pastilha.')
#     GTEMP.plot([fuel_outer_radius*100, gap_outer_radius*100], [T_fuel_out, T_clad_in], linestyle = '--', linewidth = 2, color = 'orange', label = 'Gap.')
#     GTEMP.plot(clad_domain*100, clad_radial_dist, linestyle = '--', linewidth = 2, color = 'gold', label = 'Revestimento.')
#     GTEMP.legend()
      
#     return None
