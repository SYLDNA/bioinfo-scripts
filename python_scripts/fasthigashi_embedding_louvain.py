#!/usr/bin/env python

# This script should run in environment: scanpy-v2

import argparse
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

def umap_louvain(input_file, plotting_dir, louvain_dir, n_neighbours, resolution):
    # Load embedding result
    adata = sc.read_csv(input_file, delimiter='\t', first_column_names=True)

    # Check the data
    print(f"Data dimension: {adata.shape} (cells, embedding dimension)")
    print("First 5 cell names:", adata.obs_names[:5])

    # Louvain clustering
    # KNN graph construction
    sc.pp.neighbors(adata, n_neighbors=n_neighbours, use_rep='X')
    # Louvain clustering
    sc.tl.louvain(adata, resolution=resolution, key_added='louvain')
    # Check the clustering distribution
    print(adata.obs['louvain'].value_counts())

    # UMAP visualization
    sc.tl.umap(adata)
    plt.figure(figsize=(8, 6))
    sc.pl.umap(
        adata,
        color='louvain',
        frameon=False,
        title=f'Louvain Clustering (n_neighbors={n_neighbours}, resolution={resolution})',
        show=False
    )

    plt.savefig(plotting_dir, dpi=300, bbox_inches='tight')

    # Save the UMAP coordinates and clustering result
    umap_coords = pd.DataFrame(
        adata.obsm['X_umap'],
        columns=['UMAP1', 'UMAP2'],
        index=adata.obs_names
    )

    clusters = adata.obs['louvain']

    result_df = pd.concat([umap_coords, clusters], axis=1)

    result_df.to_csv(louvain_dir, sep='\t', index=True, index_label='cell_name')
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Accepts fast-higashi embedding result and performs Louvain clustering and UMAP visualization.")
    parser.add_argument('--input', required=True, help='Path to the input file')
    parser.add_argument('--plotout', required=True, help='Path to the directory for saving the UMAP visualization')
    parser.add_argument('--louvainout', required=True, help='Path to the directory for saving the clustering result')
    parser.add_argument('--n_neighbors', type=int, default=20, help='Number of neighbors for KNN graph construction')
    parser.add_argument('--res', type=float, default=1, help='Resolution for Louvain clustering')
    
    args=parser.parse_args()
    
    umap_louvain(args.input, args.plotout, args.louvainout, args.n_neighbors, args.res)