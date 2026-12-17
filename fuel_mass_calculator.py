#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import glob
import numpy as np
from inputs import *

lattice_files = sorted(glob.glob(lattice_files_addresses))

assembly_list = [np.load(file) for file in lattice_files]

core_map = np.load(core_map_address)

# Loop to set fuel material volumes:

total_rod_number = 0

for index in range(len(pin_types)):
    if pin_types[index][3] == 'F':
        rod_volume = np.pi*(pin_types[index][0][0]**2)*height
        rod_number = 0
        for i in range(NA):
            for j in range(NA):
                if core_map[i][j] != -1:
                    assembly_map = assembly_list[int(core_map[i][j])]
                    for p in range(N):
                        for q in range(N):
                            if assembly_map[p][q] == index:
                                rod_number = rod_number + 1
        total_volume = rod_volume*rod_number
        total_rod_number = total_rod_number + rod_number
        print(total_volume)
        pin_types[index][1][0].volume = total_volume

# Loop to calculate total uranium mass:

total_U235_mass = 0
total_U238_mass = 0
total_U_mass = 0

for index in range(len(pin_types)):
    if pin_types[index][3] == 'F':
        mat = pin_types[index][1][0]
        U235_mass = mat.get_mass(nuclide = 'U235')
        U238_mass = mat.get_mass(nuclide = 'U238')
        total_U235_mass = total_U235_mass + U235_mass
        total_U238_mass = total_U238_mass + U238_mass
        total_U_mass = total_U_mass + U235_mass + U238_mass
