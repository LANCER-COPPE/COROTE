#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import openmc

# Function to build pin cells:

def build_pin(radii_list, materials_list):
    
    surfaces_list = []
    
    for radius in radii_list:
        surface = openmc.ZCylinder(x0 = 0.0, y0 = 0.0, r = radius)
        surfaces_list.append(surface)
        
    regions_list = []
    
    innermost_region = -surfaces_list[0]
    regions_list.append(innermost_region)
    
    for i in range(len(surfaces_list)-1):
        region = +surfaces_list[i] & -surfaces_list[i+1]
        regions_list.append(region)
        
    outermost_region = +surfaces_list[-1]
    regions_list.append(outermost_region)
    
    cell_list = []
    
    for r in range(len(regions_list)):
        cell = openmc.Cell(fill = materials_list[r], region = regions_list[r])
        cell_list.append(cell)
        
    pin_universe = openmc.Universe(cells = cell_list)
    
    return pin_universe

# Function to build pins with grid spacers:

def build_pin_w_grid(radii_list, materials_list, pitch, grid_mat, grid_thickness):
    
    surfaces_list = []
    
    for radius in radii_list:
        surface = openmc.ZCylinder(x0 = 0.0, y0 = 0.0, r = radius)
        surfaces_list.append(surface)
        
    regions_list = []
    
    innermost_region = -surfaces_list[0]
    regions_list.append(innermost_region)
    
    for i in range(len(surfaces_list)-1):
        region = +surfaces_list[i] & -surfaces_list[i+1]
        regions_list.append(region)
        
    grid_surface = openmc.model.RectangularPrism(pitch - 2*grid_thickness, pitch - 2*grid_thickness)
        
    outermost_region = +surfaces_list[-1] & -grid_surface
    regions_list.append(outermost_region)
    
    grid_region = +grid_surface
    regions_list.append(grid_region)
    
    cell_list = []
    
    for r in range(len(regions_list) - 1):
        cell = openmc.Cell(fill = materials_list[r], region = regions_list[r])
        cell_list.append(cell)
        
    grid_cell = openmc.Cell(fill = grid_mat, region = grid_region)
    cell_list.append(grid_cell)
        
    pin_universe = openmc.Universe(cells = cell_list)
    
    return pin_universe

# Function to build assemblies:

# def build_assembly(lattice_mask, pitch, pin_types, N):
    
#     assembly_pin_indexes = np.unique(lattice_mask)
    
#     assembly_materials = []
#     for pin_index in assembly_pin_indexes:
#         pin_type = pin_types[int(pin_index)]
#         for mat in pin_type[1]:
#             if mat not in assembly_materials:
#                 assembly_materials.append(mat)
    
#     unique_assembly_materials = []
#     for mat in assembly_materials:
#         unique_assembly_materials.append(mat.clone())
    
#     pin_list = []
#     for pin_index in assembly_pin_indexes:
#         pin_type = pin_types[int(pin_index)]
#         pin_materials = []
#         for input_mat in pin_type[1]:
#             for assembly_mat in unique_assembly_materials:
#                 if input_mat.name == assembly_mat.name:
#                     pin_materials.append(assembly_mat)
#         pin_list.append(build_pin(pin_type[0], pin_materials))
    
#     lattice = []
    
#     for i in range(N):
#         for j in range(N):
#             pin_list_pos = np.where(assembly_pin_indexes == lattice_mask[i][j])[0][0]
#             lattice.append(pin_list[int(pin_list_pos)])
            
#     lattice = np.array(lattice).reshape(N, N)
    
#     assembly = openmc.RectLattice()
#     assembly.pitch = (pitch, pitch)
#     assembly.lower_left = [-pitch*N/2, -pitch*N/2]
#     assembly.universes = lattice
    
#     assembly_cell = openmc.Cell(fill = assembly, region = None)
    
#     assembly_universe = openmc.Universe(cells = [assembly_cell])
    
#     return assembly_universe

# Function to build assemblies with grid spacers:

def build_assembly(lattice_mask, pitch, pin_types, N, grid_mat, grid_thickness):
    
    assembly_pin_indexes = np.unique(lattice_mask)
    
    assembly_materials = []
    for pin_index in assembly_pin_indexes:
        pin_type = pin_types[int(pin_index)]
        for mat in pin_type[1]:
            if mat not in assembly_materials:
                assembly_materials.append(mat)
    
    unique_assembly_materials = []
    for mat in assembly_materials:
        unique_assembly_materials.append(mat.clone())
    
    pin_list = []
    for pin_index in assembly_pin_indexes:
        pin_type = pin_types[int(pin_index)]
        pin_materials = []
        for input_mat in pin_type[1]:
            for assembly_mat in unique_assembly_materials:
                if input_mat.name == assembly_mat.name:
                    pin_materials.append(assembly_mat)
        if grid_mat == None:
            pin_list.append(build_pin(pin_type[0], pin_materials))
        if grid_mat != None:
            pin_list.append(build_pin_w_grid(pin_type[0], pin_materials, pitch, grid_mat, grid_thickness))
    
    lattice = []
    
    for i in range(N):
        for j in range(N):
            pin_list_pos = np.where(assembly_pin_indexes == lattice_mask[i][j])[0][0]
            lattice.append(pin_list[int(pin_list_pos)])
            
    lattice = np.array(lattice).reshape(N, N)
    
    assembly = openmc.RectLattice()
    assembly.pitch = (pitch, pitch)
    assembly.lower_left = [-pitch*N/2, -pitch*N/2]
    assembly.universes = lattice
    
    assembly_cell = openmc.Cell(fill = assembly, region = None)
    
    assembly_universe = openmc.Universe(cells = [assembly_cell])
    
    return assembly_universe