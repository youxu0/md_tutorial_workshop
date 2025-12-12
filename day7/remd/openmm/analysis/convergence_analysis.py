'''
Date: 2025-12-12 16:07:08
LastEditors: Qian, Runtong
LastEditTime: 2025-12-12 16:07:09
FilePath: /openmm/remd/openmm/analysis/convergence_analysis.py
'''
#!/usr/bin/env python
# -*- coding: utf-8 -*-
################################################################################
# File Name: convergence_analysis.py
# Author: qianrt
# Created time: Sun 20 Jul 2025 04:08:31 AM CST
################################################################################

import sys
import numpy as np
import matplotlib.pyplot as plt

path = '/public/storage/qianrt/project/rest2_benchmark/openmm/aaqaa3_hj'
sysname = sys.argv[1]
walk = np.loadtxt(f'{path}/rest2_{sysname}/280k/walk')[:, 1:]
skip = 5000
mode = 'state'
n_lambda = 12

if mode == 'state':
    fig = plt.figure(figsize=(8, 6), dpi=600)
    gs = fig.add_gridspec(4, 3, hspace=0, wspace=0)
    axes = gs.subplots(sharey='row', sharex='col')
    fig.supxlabel('Time (ns)', size=16)
    fig.supylabel('Replica', size=16)

    for i in np.arange(n_lambda):
        state = i
        rep2time = np.argmax(walk==state, axis=1)
        n_cols = n_lambda // 4
        ax = axes[i // n_cols][i % n_cols]
        ax.scatter(np.arange(skip), rep2time[:skip], c='gray', alpha=0.05, s=.2)
        ax.scatter(np.arange(skip, walk.shape[0]), rep2time[skip:], c='C0', s=.2)
        ax.set_xticks(np.arange(0,20001,2500), np.arange(0,201,25), size=9)
        ax.set_yticks(np.arange(0,n_lambda, 2), np.arange(0,n_lambda, 2), size=9)
        ax.tick_params(axis='both', which='both', direction='in')
        ax.set_xlim(0,20000)
        ax.set_ylim(-0.5,n_lambda-.5)
        ax.text(1000, n_lambda-2, i, ha='center', va='top')

    gs.tight_layout(fig)
    img = plt.gcf()
    img.savefig(f'/public/storage/qianrt/project/rest2_benchmark/figure/convergence_state_{sysname}.png', dpi=600)

else:
    fig = plt.figure(figsize=(6, 14), dpi=600)
    gs = fig.add_gridspec(3, 1, hspace=0, wspace=0)
    axes = gs.subplots(sharey='row')
    # fig1.suptitle('Fraction helix per residue')
    fig.supxlabel('Time (ns)', size=16)
    fig.supylabel(r'$\rm \lambda$', size=16)
    scales = [(1 / np.exp(np.log(2)*(i/(n_lambda - 1)))) for i in range(n_lambda)]
    replicas = [0, 5, 11]

    for i in range(3):
        ax=axes[i]
        ax.scatter(np.arange(skip), walk[:, replicas[i]][:skip], c='gray', alpha=0.1, s=1)
        ax.scatter(np.arange(skip, walk.shape[0]), walk[:, replicas[i]][skip:], c='C0', s=5)
        ax.set_xticks(np.arange(0,20001,1000), np.arange(0,201,10), size=9)
        ax.set_yticks(np.arange(0,12), [f'{s:.3f}' for s in scales], size=9)
        ax.tick_params(axis='both', which='both', direction='in')
        ax.set_xlim(0,20000)
        ax.set_ylim(-.5,11.5)
        ax.set_title(f'r{replicas[i]}')
    gs.tight_layout(fig)
    image = plt.gcf()
    image.savefig(f'/public/storage/project/rest2_benchmark/figure/convergence_{sysname}.png', dpi=600)