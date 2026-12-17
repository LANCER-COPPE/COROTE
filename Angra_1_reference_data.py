#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#%% Import libraries:

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import Normalize
import openmc
from inputs import *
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

#%% Reference data:

report_assembly_power = np.array([
    # --- step 0: 0 MWD/MTU, 0 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.713 , 0.902 , 0.713 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.655 , 0.992 , 1.140 , 1.261 , 1.140 , 0.992 , 0.655 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.707 , 1.046 , 1.042 , 1.080 , 1.125 , 1.080 , 1.042 , 1.046 , 0.707 , np.nan, np.nan],  # C
        [np.nan, 0.655 , 1.046 , 1.034 , 1.047 , 1.062 , 1.005 , 1.062 , 1.047 , 1.034 , 1.046 , 0.655 , np.nan],  # D
        [np.nan, 0.992 , 1.042 , 1.047 , 1.062 , 1.052 , 1.066 , 1.052 , 1.062 , 1.047 , 1.042 , 0.992 , np.nan],  # E
        [0.713 , 1.140 , 1.080 , 1.062 , 1.052 , 1.088 , 1.063 , 1.088 , 1.052 , 1.062 , 1.080 , 1.140 , 0.713 ],  # F
        [0.902 , 1.261 , 1.125 , 1.005 , 1.066 , 1.063 , 1.113 , 1.063 , 1.066 , 1.005 , 1.125 , 1.261 , 0.902 ],  # G
        [0.713 , 1.140 , 1.080 , 1.062 , 1.052 , 1.088 , 1.063 , 1.088 , 1.052 , 1.062 , 1.080 , 1.140 , 0.713 ],  # H
        [np.nan, 0.992 , 1.042 , 1.047 , 1.062 , 1.052 , 1.066 , 1.052 , 1.062 , 1.047 , 1.042 , 0.992 , np.nan],  # I
        [np.nan, 0.655 , 1.046 , 1.034 , 1.047 , 1.062 , 1.005 , 1.062 , 1.047 , 1.034 , 1.046 , 0.655 , np.nan],  # J
        [np.nan, np.nan, 0.707 , 1.046 , 1.042 , 1.080 , 1.125 , 1.080 , 1.042 , 1.046 , 0.707 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.655 , 0.992 , 1.140 , 1.261 , 1.140 , 0.992 , 0.655 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.713 , 0.902 , 0.713 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 1: 113 MWD/MTU, 3 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.693 , 0.874 , 0.693 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.642 , 0.969 , 1.117 , 1.234 , 1.117 , 0.969 , 0.642 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.693 , 1.027 , 1.038 , 1.074 , 1.124 , 1.074 , 1.038 , 1.027 , 0.693 , np.nan, np.nan],  # C
        [np.nan, 0.642 , 1.027 , 1.035 , 1.053 , 1.079 , 1.019 , 1.079 , 1.053 , 1.035 , 1.027 , 0.642 , np.nan],  # D
        [np.nan, 0.969 , 1.038 , 1.053 , 1.085 , 1.079 , 1.103 , 1.079 , 1.085 , 1.053 , 1.038 , 0.969 , np.nan],  # E
        [0.693 , 1.117 , 1.074 , 1.079 , 1.079 , 1.134 , 1.113 , 1.134 , 1.079 , 1.079 , 1.074 , 1.117 , 0.693 ],  # F
        [0.874 , 1.234 , 1.124 , 1.019 , 1.103 , 1.113 , 1.171 , 1.113 , 1.103 , 1.019 , 1.124 , 1.234 , 0.874 ],  # G
        [0.693 , 1.117 , 1.074 , 1.079 , 1.079 , 1.134 , 1.113 , 1.134 , 1.079 , 1.079 , 1.074 , 1.117 , 0.693 ],  # H
        [np.nan, 0.969 , 1.038 , 1.053 , 1.085 , 1.079 , 1.103 , 1.079 , 1.085 , 1.053 , 1.038 , 0.969 , np.nan],  # I
        [np.nan, 0.642 , 1.027 , 1.035 , 1.053 , 1.079 , 1.019 , 1.079 , 1.053 , 1.035 , 1.027 , 0.642 , np.nan],  # J
        [np.nan, np.nan, 0.693 , 1.027 , 1.038 , 1.074 , 1.124 , 1.074 , 1.038 , 1.027 , 0.693 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.642 , 0.969 , 1.117 , 1.234 , 1.117 , 0.969 , 0.642 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.693 , 0.874 , 0.693 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 2: 226 MWD/MTU, 6 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.689 , 0.868 , 0.689 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.639 , 0.965 , 1.112 , 1.228 , 1.112 , 0.965 , 0.639 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.691 , 1.024 , 1.037 , 1.074 , 1.124 , 1.074 , 1.037 , 1.024 , 0.691 , np.nan, np.nan],  # C
        [np.nan, 0.639 , 1.024 , 1.035 , 1.056 , 1.083 , 1.024 , 1.083 , 1.056 , 1.035 , 1.024 , 0.639 , np.nan],  # D
        [np.nan, 0.965 , 1.037 , 1.056 , 1.090 , 1.085 , 1.109 , 1.085 , 1.090 , 1.056 , 1.037 , 0.965 , np.nan],  # E
        [0.689 , 1.112 , 1.074 , 1.083 , 1.085 , 1.141 , 1.121 , 1.141 , 1.085 , 1.083 , 1.074 , 1.112 , 0.689 ],  # F
        [0.868 , 1.228 , 1.124 , 1.024 , 1.109 , 1.121 , 1.179 , 1.121 , 1.109 , 1.024 , 1.124 , 1.228 , 0.868 ],  # G
        [0.689 , 1.112 , 1.074 , 1.083 , 1.085 , 1.141 , 1.121 , 1.141 , 1.085 , 1.083 , 1.074 , 1.112 , 0.689 ],  # H
        [np.nan, 0.965 , 1.037 , 1.056 , 1.090 , 1.085 , 1.109 , 1.085 , 1.090 , 1.056 , 1.037 , 0.965 , np.nan],  # I
        [np.nan, 0.639 , 1.024 , 1.035 , 1.056 , 1.083 , 1.024 , 1.083 , 1.056 , 1.035 , 1.024 , 0.639 , np.nan],  # J
        [np.nan, np.nan, 0.691 , 1.024 , 1.037 , 1.074 , 1.124 , 1.074 , 1.037 , 1.024 , 0.691 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.639 , 0.965 , 1.112 , 1.228 , 1.112 , 0.965 , 0.639 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.689 , 0.868 , 0.689 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 3: 755 MWD/MTU, 20 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.665 , 0.836 , 0.665 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.626 , 0.942 , 1.086 , 1.196 , 1.086 , 0.942 , 0.626 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.679 , 1.013 , 1.033 , 1.076 , 1.122 , 1.076 , 1.033 , 1.013 , 0.679 , np.nan, np.nan],  # C
        [np.nan, 0.626 , 1.013 , 1.037 , 1.071 , 1.100 , 1.047 , 1.100 , 1.071 , 1.037 , 1.013 , 0.626 , np.nan],  # D
        [np.nan, 0.942 , 1.033 , 1.071 , 1.112 , 1.116 , 1.138 , 1.116 , 1.112 , 1.071 , 1.033 , 0.942 , np.nan],  # E
        [0.665 , 1.086 , 1.076 , 1.100 , 1.116 , 1.172 , 1.155 , 1.172 , 1.116 , 1.100 , 1.076 , 1.086 , 0.665 ],  # F
        [0.836 , 1.196 , 1.122 , 1.047 , 1.138 , 1.155 , 1.212 , 1.155 , 1.138 , 1.047 , 1.122 , 1.196 , 0.836 ],  # G
        [0.665 , 1.086 , 1.076 , 1.100 , 1.116 , 1.172 , 1.155 , 1.172 , 1.116 , 1.100 , 1.076 , 1.086 , 0.665 ],  # H
        [np.nan, 0.942 , 1.033 , 1.071 , 1.112 , 1.116 , 1.138 , 1.116 , 1.112 , 1.071 , 1.033 , 0.942 , np.nan],  # I
        [np.nan, 0.626 , 1.013 , 1.037 , 1.071 , 1.100 , 1.047 , 1.100 , 1.071 , 1.037 , 1.013 , 0.626 , np.nan],  # J
        [np.nan, np.nan, 0.679 , 1.013 , 1.033 , 1.076 , 1.122 , 1.076 , 1.033 , 1.013 , 0.679 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.626 , 0.942 , 1.086 , 1.196 , 1.086 , 0.942 , 0.626 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.665 , 0.836 , 0.665 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 4: 1509 MWD/MTU, 40 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.644 , 0.806 , 0.644 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.616 , 0.922 , 1.060 , 1.163 , 1.060 , 0.922 , 0.616 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.672 , 1.005 , 1.029 , 1.081 , 1.118 , 1.081 , 1.029 , 1.005 , 0.672 , np.nan, np.nan],  # C
        [np.nan, 0.616 , 1.005 , 1.040 , 1.088 , 1.115 , 1.072 , 1.115 , 1.088 , 1.040 , 1.005 , 0.616 , np.nan],  # D
        [np.nan, 0.922 , 1.029 , 1.088 , 1.131 , 1.144 , 1.160 , 1.144 , 1.131 , 1.088 , 1.029 , 0.922 , np.nan],  # E
        [0.644 , 1.060 , 1.081 , 1.115 , 1.144 , 1.193 , 1.178 , 1.193 , 1.144 , 1.115 , 1.081 , 1.060 , 0.644 ],  # F
        [0.806 , 1.163 , 1.118 , 1.072 , 1.160 , 1.178 , 1.229 , 1.178 , 1.160 , 1.072 , 1.118 , 1.163 , 0.806 ],  # G
        [0.644 , 1.060 , 1.081 , 1.115 , 1.144 , 1.193 , 1.178 , 1.193 , 1.144 , 1.115 , 1.081 , 1.060 , 0.644 ],  # H
        [np.nan, 0.922 , 1.029 , 1.088 , 1.131 , 1.144 , 1.160 , 1.144 , 1.131 , 1.088 , 1.029 , 0.922 , np.nan],  # I
        [np.nan, 0.616 , 1.005 , 1.040 , 1.088 , 1.115 , 1.072 , 1.115 , 1.088 , 1.040 , 1.005 , 0.616 , np.nan],  # J
        [np.nan, np.nan, 0.672 , 1.005 , 1.029 , 1.081 , 1.118 , 1.081 , 1.029 , 1.005 , 0.672 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.616 , 0.922 , 1.060 , 1.163 , 1.060 , 0.922 , 0.616 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.644 , 0.806 , 0.644 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 5: 3018 MWD/MTU, 80 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.618 , 0.770 , 0.618 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.608 , 0.899 , 1.027 , 1.119 , 1.027 , 0.899 , 0.608 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.669 , 1.003 , 1.026 , 1.092 , 1.111 , 1.092 , 1.026 , 1.003 , 0.669 , np.nan, np.nan],  # C
        [np.nan, 0.608 , 1.003 , 1.046 , 1.116 , 1.131 , 1.109 , 1.131 , 1.116 , 1.046 , 1.003 , 0.608 , np.nan],  # D
        [np.nan, 0.899 , 1.026 , 1.116 , 1.150 , 1.180 , 1.177 , 1.180 , 1.150 , 1.116 , 1.026 , 0.899 , np.nan],  # E
        [0.618 , 1.027 , 1.092 , 1.131 , 1.180 , 1.203 , 1.190 , 1.203 , 1.180 , 1.131 , 1.092 , 1.027 , 0.618 ],  # F
        [0.770 , 1.119 , 1.111 , 1.109 , 1.177 , 1.190 , 1.226 , 1.190 , 1.177 , 1.109 , 1.111 , 1.119 , 0.770 ],  # G
        [0.618 , 1.027 , 1.092 , 1.131 , 1.180 , 1.203 , 1.190 , 1.203 , 1.180 , 1.131 , 1.092 , 1.027 , 0.618 ],  # H
        [np.nan, 0.899 , 1.026 , 1.116 , 1.150 , 1.180 , 1.177 , 1.180 , 1.150 , 1.116 , 1.026 , 0.899 , np.nan],  # I
        [np.nan, 0.608 , 1.003 , 1.046 , 1.116 , 1.131 , 1.109 , 1.131 , 1.116 , 1.046 , 1.003 , 0.608 , np.nan],  # J
        [np.nan, np.nan, 0.669 , 1.003 , 1.026 , 1.092 , 1.111 , 1.092 , 1.026 , 1.003 , 0.669 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.608 , 0.899 , 1.027 , 1.119 , 1.027 , 0.899 , 0.608 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.618 , 0.770 , 0.618 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 6: 4527 MWD/MTU, 120 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.608 , 0.753 , 0.608 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.610 , 0.889 , 1.009 , 1.092 , 1.009 , 0.889 , 0.610 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.673 , 1.008 , 1.026 , 1.102 , 1.106 , 1.102 , 1.026 , 1.008 , 0.673 , np.nan, np.nan],  # C
        [np.nan, 0.610 , 1.008 , 1.051 , 1.136 , 1.136 , 1.134 , 1.136 , 1.136 , 1.051 , 1.008 , 0.610 , np.nan],  # D
        [np.nan, 0.889 , 1.026 , 1.136 , 1.155 , 1.195 , 1.174 , 1.195 , 1.155 , 1.136 , 1.026 , 0.889 , np.nan],  # E
        [0.608 , 1.009 , 1.102 , 1.136 , 1.195 , 1.191 , 1.179 , 1.191 , 1.195 , 1.136 , 1.102 , 1.009 , 0.608 ],  # F
        [0.753 , 1.092 , 1.106 , 1.134 , 1.174 , 1.179 , 1.201 , 1.179 , 1.174 , 1.134 , 1.106 , 1.092 , 0.753 ],  # G
        [0.608 , 1.009 , 1.102 , 1.136 , 1.195 , 1.191 , 1.179 , 1.191 , 1.195 , 1.136 , 1.102 , 1.009 , 0.608 ],  # H
        [np.nan, 0.889 , 1.026 , 1.136 , 1.155 , 1.195 , 1.174 , 1.195 , 1.155 , 1.136 , 1.026 , 0.889 , np.nan],  # I
        [np.nan, 0.610 , 1.008 , 1.051 , 1.136 , 1.136 , 1.134 , 1.136 , 1.136 , 1.051 , 1.008 , 0.610 , np.nan],  # J
        [np.nan, np.nan, 0.673 , 1.008 , 1.026 , 1.102 , 1.106 , 1.102 , 1.026 , 1.008 , 0.673 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.610 , 0.889 , 1.009 , 1.092 , 1.009 , 0.889 , 0.610 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.608 , 0.753 , 0.608 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 7: 6036 MWD/MTU, 160 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.601 , 0.741 , 0.601 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.610 , 0.880 , 0.994 , 1.071 , 0.994 , 0.880 , 0.610 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.677 , 1.011 , 1.024 , 1.110 , 1.101 , 1.110 , 1.024 , 1.011 , 0.677 , np.nan, np.nan],  # C
        [np.nan, 0.610 , 1.011 , 1.053 , 1.151 , 1.140 , 1.156 , 1.140 , 1.151 , 1.053 , 1.011 , 0.610 , np.nan],  # D
        [np.nan, 0.880 , 1.024 , 1.151 , 1.159 , 1.209 , 1.174 , 1.209 , 1.159 , 1.151 , 1.024 , 0.880 , np.nan],  # E
        [0.601 , 0.994 , 1.110 , 1.140 , 1.209 , 1.185 , 1.175 , 1.185 , 1.209 , 1.140 , 1.110 , 0.994 , 0.601 ],  # F
        [0.741 , 1.071 , 1.101 , 1.156 , 1.174 , 1.175 , 1.187 , 1.175 , 1.174 , 1.156 , 1.101 , 1.071 , 0.741 ],  # G
        [0.601 , 0.994 , 1.110 , 1.140 , 1.209 , 1.185 , 1.175 , 1.185 , 1.209 , 1.140 , 1.110 , 0.994 , 0.601 ],  # H
        [np.nan, 0.880 , 1.024 , 1.151 , 1.159 , 1.209 , 1.174 , 1.209 , 1.159 , 1.151 , 1.024 , 0.880 , np.nan],  # I
        [np.nan, 0.610 , 1.011 , 1.053 , 1.151 , 1.140 , 1.156 , 1.140 , 1.151 , 1.053 , 1.011 , 0.610 , np.nan],  # J
        [np.nan, np.nan, 0.677 , 1.011 , 1.024 , 1.110 , 1.101 , 1.110 , 1.024 , 1.011 , 0.677 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.610 , 0.880 , 0.994 , 1.071 , 0.994 , 0.880 , 0.610 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.601 , 0.741 , 0.601 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 8: 7545 MWD/MTU, 200 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.596 , 0.732 , 0.596 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.612 , 0.874 , 0.983 , 1.056 , 0.983 , 0.874 , 0.612 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.680 , 1.014 , 1.023 , 1.118 , 1.099 , 1.118 , 1.023 , 1.014 , 0.680 , np.nan, np.nan],  # C
        [np.nan, 0.612 , 1.014 , 1.055 , 1.163 , 1.143 , 1.173 , 1.143 , 1.163 , 1.055 , 1.014 , 0.612 , np.nan],  # D
        [np.nan, 0.874 , 1.023 , 1.163 , 1.160 , 1.218 , 1.171 , 1.218 , 1.160 , 1.163 , 1.023 , 0.874 , np.nan],  # E
        [0.596 , 0.983 , 1.118 , 1.143 , 1.218 , 1.176 , 1.166 , 1.176 , 1.218 , 1.143 , 1.118 , 0.983 , 0.596 ],  # F
        [0.732 , 1.056 , 1.099 , 1.173 , 1.171 , 1.166 , 1.171 , 1.166 , 1.171 , 1.173 , 1.099 , 1.056 , 0.732 ],  # G
        [0.596 , 0.983 , 1.118 , 1.143 , 1.218 , 1.176 , 1.166 , 1.176 , 1.218 , 1.143 , 1.118 , 0.983 , 0.596 ],  # H
        [np.nan, 0.874 , 1.023 , 1.163 , 1.160 , 1.218 , 1.171 , 1.218 , 1.160 , 1.163 , 1.023 , 0.874 , np.nan],  # I
        [np.nan, 0.612 , 1.014 , 1.055 , 1.163 , 1.143 , 1.173 , 1.143 , 1.163 , 1.055 , 1.014 , 0.612 , np.nan],  # J
        [np.nan, np.nan, 0.680 , 1.014 , 1.023 , 1.118 , 1.099 , 1.118 , 1.023 , 1.014 , 0.680 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.612 , 0.874 , 0.983 , 1.056 , 0.983 , 0.874 , 0.612 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.596 , 0.732 , 0.596 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 9: 9054 MWD/MTU, 240 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.596 , 0.729 , 0.596 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.616 , 0.872 , 0.978 , 1.048 , 0.978 , 0.872 , 0.616 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.684 , 1.019 , 1.024 , 1.126 , 1.097 , 1.126 , 1.024 , 1.019 , 0.684 , np.nan, np.nan],  # C
        [np.nan, 0.616 , 1.019 , 1.057 , 1.172 , 1.142 , 1.184 , 1.142 , 1.172 , 1.057 , 1.019 , 0.616 , np.nan],  # D
        [np.nan, 0.872 , 1.024 , 1.172 , 1.156 , 1.220 , 1.164 , 1.220 , 1.156 , 1.172 , 1.024 , 0.872 , np.nan],  # E
        [0.596 , 0.978 , 1.126 , 1.142 , 1.220 , 1.163 , 1.153 , 1.163 , 1.220 , 1.142 , 1.126 , 0.978 , 0.596 ],  # F
        [0.729 , 1.048 , 1.097 , 1.184 , 1.164 , 1.153 , 1.151 , 1.153 , 1.164 , 1.184 , 1.097 , 1.048 , 0.729 ],  # G
        [0.596 , 0.978 , 1.126 , 1.142 , 1.220 , 1.163 , 1.153 , 1.163 , 1.220 , 1.142 , 1.126 , 0.978 , 0.596 ],  # H
        [np.nan, 0.872 , 1.024 , 1.172 , 1.156 , 1.220 , 1.164 , 1.220 , 1.156 , 1.172 , 1.024 , 0.872 , np.nan],  # I
        [np.nan, 0.616 , 1.019 , 1.057 , 1.172 , 1.142 , 1.184 , 1.142 , 1.172 , 1.057 , 1.019 , 0.616 , np.nan],  # J
        [np.nan, np.nan, 0.684 , 1.019 , 1.024 , 1.126 , 1.097 , 1.126 , 1.024 , 1.019 , 0.684 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.616 , 0.872 , 0.978 , 1.048 , 0.978 , 0.872 , 0.616 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.596 , 0.729 , 0.596 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 10: 10562 MWD/MTU, 280 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.600 , 0.731 , 0.600 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.621 , 0.873 , 0.977 , 1.044 , 0.977 , 0.873 , 0.621 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.691 , 1.026 , 1.026 , 1.131 , 1.095 , 1.131 , 1.026 , 1.026 , 0.691 , np.nan, np.nan],  # C
        [np.nan, 0.621 , 1.026 , 1.059 , 1.176 , 1.138 , 1.189 , 1.138 , 1.176 , 1.059 , 1.026 , 0.621 , np.nan],  # D
        [np.nan, 0.873 , 1.026 , 1.176 , 1.150 , 1.216 , 1.153 , 1.216 , 1.150 , 1.176 , 1.026 , 0.873 , np.nan],  # E
        [0.600 , 0.977 , 1.131 , 1.138 , 1.216 , 1.149 , 1.139 , 1.149 , 1.216 , 1.138 , 1.131 , 0.977 , 0.600 ],  # F
        [0.731 , 1.044 , 1.095 , 1.189 , 1.153 , 1.139 , 1.133 , 1.139 , 1.153 , 1.189 , 1.095 , 1.044 , 0.731 ],  # G
        [0.600 , 0.977 , 1.131 , 1.138 , 1.216 , 1.149 , 1.139 , 1.149 , 1.216 , 1.138 , 1.131 , 0.977 , 0.600 ],  # H
        [np.nan, 0.873 , 1.026 , 1.176 , 1.150 , 1.216 , 1.153 , 1.216 , 1.150 , 1.176 , 1.026 , 0.873 , np.nan],  # I
        [np.nan, 0.621 , 1.026 , 1.059 , 1.176 , 1.138 , 1.189 , 1.138 , 1.176 , 1.059 , 1.026 , 0.621 , np.nan],  # J
        [np.nan, np.nan, 0.691 , 1.026 , 1.026 , 1.131 , 1.095 , 1.131 , 1.026 , 1.026 , 0.691 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.621 , 0.873 , 0.977 , 1.044 , 0.977 , 0.873 , 0.621 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.600 , 0.731 , 0.600 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 11: 12071 MWD/MTU, 320 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.605 , 0.735 , 0.605 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.628 , 0.876 , 0.978 , 1.043 , 0.978 , 0.876 , 0.628 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.698 , 1.032 , 1.027 , 1.134 , 1.093 , 1.134 , 1.027 , 1.032 , 0.698 , np.nan, np.nan],  # C
        [np.nan, 0.628 , 1.032 , 1.060 , 1.177 , 1.133 , 1.190 , 1.133 , 1.177 , 1.060 , 1.032 , 0.628 , np.nan],  # D
        [np.nan, 0.876 , 1.027 , 1.177 , 1.143 , 1.210 , 1.144 , 1.210 , 1.143 , 1.177 , 1.027 , 0.876 , np.nan],  # E
        [0.605 , 0.978 , 1.134 , 1.133 , 1.210 , 1.137 , 1.127 , 1.137 , 1.210 , 1.133 , 1.134 , 0.978 , 0.605 ],  # F
        [0.735 , 1.043 , 1.093 , 1.190 , 1.144 , 1.127 , 1.120 , 1.127 , 1.144 , 1.190 , 1.093 , 1.043 , 0.735 ],  # G
        [0.605 , 0.978 , 1.134 , 1.133 , 1.210 , 1.137 , 1.127 , 1.137 , 1.210 , 1.133 , 1.134 , 0.978 , 0.605 ],  # H
        [np.nan, 0.876 , 1.027 , 1.177 , 1.143 , 1.210 , 1.144 , 1.210 , 1.143 , 1.177 , 1.027 , 0.876 , np.nan],  # I
        [np.nan, 0.628 , 1.032 , 1.060 , 1.177 , 1.133 , 1.190 , 1.133 , 1.177 , 1.060 , 1.032 , 0.628 , np.nan],  # J
        [np.nan, np.nan, 0.698 , 1.032 , 1.027 , 1.134 , 1.093 , 1.134 , 1.027 , 1.032 , 0.698 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.628 , 0.876 , 0.978 , 1.043 , 0.978 , 0.876 , 0.628 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.605 , 0.735 , 0.605 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
    # --- step 12: 13700 MWD/MTU, 363.2 DEPP ---
    [
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.611 , 0.741 , 0.611 , np.nan, np.nan, np.nan, np.nan, np.nan],  # A
        [np.nan, np.nan, np.nan, 0.635 , 0.879 , 0.980 , 1.043 , 0.980 , 0.879 , 0.635 , np.nan, np.nan, np.nan],  # B
        [np.nan, np.nan, 0.705 , 1.038 , 1.029 , 1.135 , 1.091 , 1.135 , 1.029 , 1.038 , 0.705 , np.nan, np.nan],  # C
        [np.nan, 0.635 , 1.038 , 1.060 , 1.176 , 1.128 , 1.188 , 1.128 , 1.176 , 1.060 , 1.038 , 0.635 , np.nan],  # D
        [np.nan, 0.879 , 1.029 , 1.176 , 1.136 , 1.203 , 1.135 , 1.203 , 1.136 , 1.176 , 1.029 , 0.879 , np.nan],  # E
        [0.611 , 0.980 , 1.135 , 1.128 , 1.203 , 1.127 , 1.119 , 1.127 , 1.203 , 1.128 , 1.135 , 0.980 , 0.611 ],  # F
        [0.741 , 1.043 , 1.091 , 1.188 , 1.135 , 1.119 , 1.109 , 1.119 , 1.135 , 1.188 , 1.091 , 1.043 , 0.741 ],  # G
        [0.611 , 0.980 , 1.135 , 1.128 , 1.203 , 1.127 , 1.119 , 1.127 , 1.203 , 1.128 , 1.135 , 0.980 , 0.611 ],  # H
        [np.nan, 0.879 , 1.029 , 1.176 , 1.136 , 1.203 , 1.135 , 1.203 , 1.136 , 1.176 , 1.029 , 0.879 , np.nan],  # I
        [np.nan, 0.635 , 1.038 , 1.060 , 1.176 , 1.128 , 1.188 , 1.128 , 1.176 , 1.060 , 1.038 , 0.635 , np.nan],  # J
        [np.nan, np.nan, 0.705 , 1.038 , 1.029 , 1.135 , 1.091 , 1.135 , 1.029 , 1.038 , 0.705 , np.nan, np.nan],  # K
        [np.nan, np.nan, np.nan, 0.635 , 0.879 , 0.980 , 1.043 , 0.980 , 0.879 , 0.635 , np.nan, np.nan, np.nan],  # L
        [np.nan, np.nan, np.nan, np.nan, np.nan, 0.611 , 0.741 , 0.611 , np.nan, np.nan, np.nan, np.nan, np.nan],  # M
    ],
])

#%%

core_map = np.load(core_map_address)

for burnup_step in range(len(time_steps) + 1):
    
    with openmc.StatePoint(f'./statepoint_burnup_step_{burnup_step}.h5') as SP:
    
        assembly_mesh_tally = SP.get_tally(name = 'Assembly mesh tally')
        
        output_mean_array = assembly_mesh_tally.get_values(scores = ['fission-q-recoverable'], filters = [], filter_bins = [], nuclides = [], value = 'mean').reshape((n_axial_levels, NA, NA))
        
        bool_array = np.full((n_axial_levels, NA, NA), True)
        
        for i in range(NA):
            for j in range(NA):
                for k in range(n_axial_levels):
                    if output_mean_array[k, j, i] > 0.0:
                        bool_array[k, j, i] = True
                    else:
                        bool_array[k, j, i] = False
        
        output_mean_array_radial = np.sum(a = output_mean_array, axis = 0)
        
        ppf_array = output_mean_array_radial/np.mean(a = output_mean_array_radial, where = bool_array[0])
        
        discrepancy_array = np.abs((ppf_array.round(3) - report_assembly_power[burnup_step])/report_assembly_power[burnup_step])*100
        
        plot_assembly_w_discrepancy([ppf_array, discrepancy_array], NA, core_map, '', '', burnup_step)
        
        print(f'Burnup step {burnup_step} summary')
        print(f'PPF: {np.max(a = ppf_array, initial = -100, where = bool_array[0]).round(3)}')
        print(f'Max. rel. disc.: {np.max(a = discrepancy_array, initial = -100, where = bool_array[0])}')
        print(f'Mean rel. disc.: {np.mean(a = discrepancy_array, where = bool_array[0])}')
        print('')

#%%

burnup = np.array([0, 113, 226, 755, 1509, 3018, 4527, 6036, 7545, 9054, 10562, 12071, 13700])/1000

boron_reference = np.array([1444, 1108, 1085, 1057, 1038, 969, 848, 715, 580, 443, 301, 158, 3])

boron_by_iter = np.load('boron_ppm_data.npy')[1:]

boron_final = []
for i in range(len(time_steps)):
   bu_step_values = boron_by_iter[0+20*i:19+20*i]
   boron_final.append(bu_step_values[-1])
   
boron_final.append(0.0)

average_boron_disc = np.mean(boron_reference - boron_final)

max_boron_disc = np.max(boron_reference - boron_final)

print(f'Average boron disc.: {average_boron_disc}')
print(f'Max boron disc.: {max_boron_disc}')

BORON = plt.figure(figsize = (8, 6))
GBORON = BORON.add_subplot(111)
#GBORON.set_title('Boron letdown curve', math_fontfamily = 'cm', size = 16, pad = 12)
GBORON.set_ylabel('Boron concentration (ppm)', math_fontfamily = 'cm', size = 12)
GBORON.set_xlabel('Burnup (MWd/kgU)', math_fontfamily = 'cm', size = 12)
GBORON.plot(burnup, boron_final, 'bo', markersize = 3, label = 'COROTE')
GBORON.plot(burnup, boron_reference, 'ro', markersize = 3, label = 'Reference')
GBORON.legend()
BORON.savefig('boron_letdown_curve.svg', format = 'svg', bbox_inches = 'tight')