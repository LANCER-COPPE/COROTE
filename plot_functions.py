#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import numpy as np
import matplotlib.pyplot as plt

def plot_assembly(results_array, NA, core_map, title, sufix):
    
    for i in range(NA):
        for j in range(NA):
            if core_map[i, j] == -1:
                results_array[i, j] = np.nan
            if core_map[i, j] != -1:
                pass
    
    bool_array = np.full((NA, NA), True)
    
    for i in range(NA):
        for j in range(NA):
            if results_array[i, j] > 0.0:
                bool_array[i, j] = True
            else:
                bool_array[i, j] = False
            
    mean = np.mean(a = results_array, where = bool_array)
    std_dev = np.std(a = results_array, where = bool_array)
    
    CORE = plt.figure(figsize = (8, 6))
    GCORE = CORE.add_subplot(111)
    GCORE.set_title(title, size = 16, pad = 12)
    CORE.colorbar(GCORE.imshow(results_array, cmap = 'jet', aspect = 'auto', vmin = mean - 4.5*std_dev, vmax = mean + 2.5*std_dev, interpolation = 'none'))
    
    GCORE.set_xticks(ticks = range(NA), labels = range(NA), minor = False)
    GCORE.set_yticks(ticks = range(NA), labels = range(NA), minor = False)
    
    GCORE.tick_params(axis = 'both', which = 'both', left = False, bottom = False, labeltop = True, labelbottom = False)
    
    GCORE.spines['top'].set_visible(False)
    GCORE.spines['right'].set_visible(False)
    GCORE.spines['bottom'].set_visible(False)
    GCORE.spines['left'].set_visible(False)
    
    for i in range(NA):
        for j in range(NA):
            if results_array[i, j] > 0.0:
                GCORE.hlines(j - 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.hlines(j + 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i - 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i + 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
    
    for i in range(NA):
        for j in range(NA):
            value = results_array[i, j]
            if value >= mean + std_dev:
                GCORE.text(j, i, f'{'{:.2f}'.format(value)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'white')
            if value < mean + std_dev:
                GCORE.text(j, i, f'{'{:.2f}'.format(value)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'black')
    
    CORE.tight_layout()
                
    return None

def plot_assembly_w_discrepancy(results_array, NA, core_map, title, sufix, save_id):
    
    for i in range(NA):
        for j in range(NA):
            if core_map[i, j] == -1:
                results_array[0][i, j] = np.nan
            if core_map[i, j] != -1:
                pass
    
    bool_array = np.full((NA, NA), True)
    
    for i in range(NA):
        for j in range(NA):
            if results_array[0][i, j] > 0.0:
                bool_array[i, j] = True
            else:
                bool_array[i, j] = False
            
    mean = np.mean(a = results_array[0], where = bool_array)
    std_dev = np.std(a = results_array[0], where = bool_array)
    
    CORE = plt.figure(figsize = (8, 6))
    GCORE = CORE.add_subplot(111)
    # GCORE.set_title(title, size = 16, pad = 12)
    CORE.colorbar(GCORE.imshow(results_array[0], cmap = 'jet', aspect = 'auto', vmin = 0.3, vmax = 1.4, interpolation = 'none'))
    
    GCORE.set_xticks(ticks = range(NA), labels = range(NA), minor = False)
    GCORE.set_yticks(ticks = range(NA), labels = range(NA), minor = False)
    
    GCORE.tick_params(axis = 'both', which = 'both', left = False, bottom = False, labeltop = True, labelbottom = False)
    
    GCORE.spines['top'].set_visible(False)
    GCORE.spines['right'].set_visible(False)
    GCORE.spines['bottom'].set_visible(False)
    GCORE.spines['left'].set_visible(False)
    
    for i in range(NA):
        for j in range(NA):
            if results_array[0][i, j] > 0.0:
                GCORE.hlines(j - 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.hlines(j + 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i - 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i + 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
    
    for i in range(NA):
        for j in range(NA):
            value_top = results_array[0][i, j]
            if len(results_array) == 1:
                if value_top >= mean + std_dev:
                    GCORE.text(j, i, f'{'{:.3f}'.format(value_top)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'white')
                if value_top < mean + std_dev:
                    GCORE.text(j, i, f'\,{'{:.3f}'.format(value_top)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'black')
            if len(results_array) == 2:
                value_bottom = results_array[1][i, j]
                if value_top >= mean + std_dev:
                    GCORE.text(j, i, f'{'{:.3f}'.format(value_top)} \n {'{:.2f}'.format(value_bottom)}\%', ha = 'center', va = 'center', fontsize = 7, color = 'white')
                if value_top < mean + std_dev:
                    GCORE.text(j, i, f'{'{:.3f}'.format(value_top)} \n {'{:.2f}'.format(value_bottom)}\%', ha = 'center', va = 'center', fontsize = 7, color = 'black')
    
    CORE.tight_layout()
    
    CORE.savefig(f'radial_power_dist_step_{save_id}.svg', format = 'svg', bbox_inches = 'tight')
                
    return None

def plot_assembly_max(input_array, N, NA, core_map, title, sufix):
    
    results_array = np.full((NA, NA), 0.0)
    
    for i in range(NA):
        for j in range(NA):
            if core_map[i, j] == -1:
                results_array[i, j] = np.nan
            if core_map[i, j] != -1:
                max_value = np.max(input_array[:, i*N:(i+1)*N, j*N:(j+1)*N])
                results_array[i, j] = max_value
    
    bool_array = np.full((NA, NA), True)
    
    for i in range(NA):
        for j in range(NA):
            if core_map[i, j] == -1:
                bool_array[i, j] = False
            else:
                pass
    
    mean = np.mean(a = results_array, where = bool_array)
    std_dev = np.std(a = results_array, where = bool_array)
    
    CORE = plt.figure(figsize = (8, 6))
    GCORE = CORE.add_subplot(111)
    GCORE.set_title(title, size = 16, pad = 12)
    CORE.colorbar(GCORE.imshow(results_array, cmap = 'jet', aspect = 'auto', vmin = mean - 3.0*std_dev, vmax = mean + 1.75*std_dev, interpolation = 'none'))
    
    GCORE.set_xticks(ticks = range(NA), labels = range(NA), minor = False)
    GCORE.set_yticks(ticks = range(NA), labels = range(NA), minor = False)
    
    GCORE.tick_params(axis = 'both', which = 'both', left = False, bottom = False, labeltop = True, labelbottom = False)
    
    GCORE.spines['top'].set_visible(False)
    GCORE.spines['right'].set_visible(False)
    GCORE.spines['bottom'].set_visible(False)
    GCORE.spines['left'].set_visible(False)
    
    for i in range(NA):
        for j in range(NA):
            if results_array[i, j] > 0.0:
                GCORE.hlines(j - 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.hlines(j + 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i - 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
                GCORE.vlines(i + 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
    
    for i in range(NA):
        for j in range(NA):
            value = results_array[i, j]
            if value >= mean + std_dev:
                GCORE.text(j, i, f'{'{:.3f}'.format(value)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'white')
            if value < mean + std_dev:
                GCORE.text(j, i, f'{'{:.3f}'.format(value)}' + sufix, ha = 'center', va = 'center', fontsize = 7, color = 'black')
    
    CORE.tight_layout()
    
    return None

def plot_intra_assembly(input_array, N, NA, x, y, title):
    
    results_array = input_array[x*N:(x+1)*N, y*N:(y+1)*N]
    
    mean = np.mean(a = results_array)
    std_dev = np.std(a = results_array)
    
    CORE = plt.figure(figsize = (8, 6))
    GCORE = CORE.add_subplot(111)
    GCORE.set_title(title, size = 16, pad = 12)
    CORE.colorbar(GCORE.imshow(results_array, cmap = 'jet', aspect = 'auto', interpolation = 'none'))
    
    GCORE.set_xticks(ticks = range(N), labels = range(N), minor = False)
    GCORE.set_yticks(ticks = range(N), labels = range(N), minor = False)
    
    GCORE.tick_params(axis = 'both', which = 'both', left = False, bottom = False, labeltop = True, labelbottom = False)
    
    GCORE.spines['top'].set_visible(False)
    GCORE.spines['right'].set_visible(False)
    GCORE.spines['bottom'].set_visible(False)
    GCORE.spines['left'].set_visible(False)
    
    for i in range(N):
        for j in range(N):
            GCORE.hlines(j - 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
            GCORE.hlines(j + 0.5, i - 0.5, i + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
            GCORE.vlines(i - 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
            GCORE.vlines(i + 0.5, j - 0.5, j + 0.5, colors = 'black', linestyles = 'solid', linewidth = 0.1)
    
    for i in range(N):
        for j in range(N):
            value = results_array[i, j]
            if value >= mean + std_dev:
                GCORE.text(j, i, f'{'{:.2f}'.format(value)}', ha = 'center', va = 'center', fontsize = 6, color = 'white')
            if value < mean + std_dev and value > mean - std_dev:
                GCORE.text(j, i, f'{'{:.2f}'.format(value)}', ha = 'center', va = 'center', fontsize = 6, color = 'black')
            if value <= mean - std_dev:
                GCORE.text(j, i, f'{'{:.2f}'.format(value)}', ha = 'center', va = 'center', fontsize = 6, color = 'white')
    
    CORE.tight_layout()
    
    return None

def plot_pin(input_array, N, NA, title):
    
    bool_array = np.full((NA*N, NA*N), True)
    
    for i in range(N*NA):
        for j in range(N*NA):
            if input_array[i][j] > 0.0:
                bool_array[i][j] = True
            else:
                bool_array[i][j] = False
    
    mean = np.mean(a = input_array, where = bool_array)
    std_dev = np.std(a = input_array, where = bool_array)
    
    CORE = plt.figure(figsize = (8, 6))
    GCORE = CORE.add_subplot(111)
    GCORE.set_title(title, size = 16, pad = 12)
    CBAR = CORE.colorbar(GCORE.imshow(input_array, cmap = 'jet', aspect = 'auto', vmin = mean - 4*std_dev, vmax = mean + 2.5*std_dev, interpolation = 'none'))
    
    GCORE.set_xticks(ticks = N*np.array(range(NA)) + N/2, labels = range(NA), minor = False)
    GCORE.set_yticks(ticks = N*np.array(range(NA)) + N/2, labels = range(NA), minor = False)
    
    GCORE.tick_params(axis = 'both', which = 'both', left = False, bottom = False, labeltop = True, labelbottom = False)
    
    GCORE.spines['top'].set_visible(False)
    GCORE.spines['right'].set_visible(False)
    GCORE.spines['bottom'].set_visible(False)
    GCORE.spines['left'].set_visible(False)
    
    CORE.tight_layout()
    
    return None