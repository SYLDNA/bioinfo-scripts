#!/usr/bin/env python3

import os
import h5py
import numpy as np
import pandas as pd
import re
import matplotlib.pyplot as plt

def plot_compartment_distribution(hdf5_path, output_png_path, project='compartment_zscore', cell_id='bulk', n_cols=5):
    """
    Plot compartment distribution for each chromosome and save as a single PNG.
    
    Parameters:
    - hdf5_path: str, path to the HDF5 file
    - output_png_path: str, path to save the output PNG
    - project: str, project name in HDF5 file (default: 'compartment_zscore')
    - cell_id: str, cell identifier (default: 'bulk')
    """
    
    with h5py.File(hdf5_path, 'r') as f:
        # Get the chromosome information
        chroms = f[f'{project}/bin/chrom'][:]
        starts = f[f'{project}/bin/start'][:]
        ends = f[f'{project}/bin/end'][:]
        
        # Get the compartment scores for the specified cell
        scores = f[f'{project}/{cell_id}'][:]
        
        # Flatten the arrays to 1D
        chroms = np.array(chroms).flatten()
        starts = np.array(starts).flatten()
        ends = np.array(ends).flatten()
        scores = np.array(scores).flatten()
        
        # Get unique chromosomes
        unique_chroms = np.unique(chroms)
        unique_chroms = sorted(unique_chroms, key=lambda x: int(x.decode('utf-8')[3:]))
        
        # Determine the number of subplots needed
        n_chroms = len(unique_chroms) 
        n_rows = (n_chroms + n_cols - 1) // n_cols
        
        # Create figure and axes
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(5*n_cols, 5*n_rows))
        if n_chroms == 1:
            axes = np.array([axes])  # Ensure axes is always 2D array
        axes = axes.flatten()  # Flatten for easy iteration
        
        # Plot each chromosome
        for i, chrom in enumerate(unique_chroms):
            ax = axes[i]
            
            # Get indices for this chromosome
            mask = chroms == chrom
            chrom_starts = starts[mask]
            chrom_ends = ends[mask]
            chrom_scores = scores[mask]
            
            # Create positions (using midpoints of bins)
            positions = (chrom_starts + chrom_ends) / 2
            widths = chrom_ends - chrom_starts
            
            # Create color array based on score sign
            colors = np.where(chrom_scores >= 0, 'red', 'blue')
            
            # Create bar plot
            ax.bar(positions, chrom_scores, 
                   width=widths, 
                   color=colors,
                   alpha=0.7,
                   linewidth=0)
            
            # Add a horizontal line at y=0
            ax.axhline(0, color='black', linestyle='--', linewidth=0.5)
            
            # Set title and labels
            ax.set_title(f'Chromosome {chrom.decode("utf-8")}')
            ax.set_xlabel('Genomic Position')
            ax.set_ylabel('Compartment Score')
            
            # Add legend (only once per plot to avoid repetition)
            if i == 0:
                pos_patch = plt.Rectangle((0,0),1,1,fc='red', alpha=0.7)
                neg_patch = plt.Rectangle((0,0),1,1,fc='blue', alpha=0.7)
                ax.legend([pos_patch, neg_patch], ['Compartment A', 'Compartment B'])
        
        # Hide unused axes
        for j in range(i+1, len(axes)):
            axes[j].axis('off')
        
        # Adjust layout and save
        plt.suptitle(f'Compartment Distribution ({project}/{cell_id})', y=1.02)
        plt.tight_layout()
        plt.savefig(f'{output_png_path}/{cell_id}_{project}.png', bbox_inches='tight', dpi=300)
        plt.close()
        
def plot_scCompartment(hdf5_path, output_png_path, chr='chr1', start = None, end = None):
    
    pass

def natural_sort_key(s):
    """Natural sorting"""
    return [int(text) if text.isdigit() else text.lower() 
            for text in re.split('([0-9]+)', s)]

def hdf5_to_tsv(hdf5_path, output_tsv, group_path='compartment_zscore', cell_name_list=None):
    """
    Convert compartment scores from HDF5 to a TSV matrix format.
    
    Args:
        hdf5_path: Path to the input HDF5 file
        output_tsv: Path to the output TSV file
        group_path: Path to the group containing compartment data (default: 'compartment')
    """
    with h5py.File(hdf5_path, 'r') as f:
        # Get bin information
        chrom = f[f'{group_path}/bin/chrom'][:]
        start = f[f'{group_path}/bin/start'][:]
        end = f[f'{group_path}/bin/end'][:]
        
        # Create bin names (chr_start_end)
        bin_names = [f"{c.decode('utf-8')}_{s}_{e}" for c, s, e in zip(chrom, start, end)]
        
        # Find all cell datasets
        cell_datasets = []
        for key in f[group_path].keys():
            if key.startswith('cell'):
                cell_datasets.append(key)
            
        # Sort cell datasets by name (natural sorting)
        cell_datasets.sort(key=natural_sort_key)
        print(cell_datasets)
        
        # Validate cell_name_list if provided
        if cell_name_list is not None:
            if len(cell_name_list) != len(cell_datasets):
                raise ValueError(f"Length of cell_name_list ({len(cell_name_list)}) does not match "
                               f"number of cell datasets ({len(cell_datasets)})")
        
        # Collect all cell data
        data = {}
        for i, cell in enumerate(cell_datasets):
            if cell_name_list is not None:
                cell_key = cell_name_list[i]
            data[cell_key] = f[f'{group_path}/{cell}'][:]
        
        # Create DataFrame
        df = pd.DataFrame(data, index=bin_names)
        df.index.name = 'bin'
        
        # Save to TSV
        os.makedirs(os.path.dirname(output_tsv), exist_ok=True)
        df.to_csv(output_tsv, sep='\t')
        

