#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jun 25 08:46:15 2026

@author: -
"""
import pandas as pd
from pathlib import Path
import ast
import numpy as np
import h5py
import sys
import os
import matplotlib.pyplot as plt
from math import sqrt
import matplotlib.colors as mcolors
from ete3 import Tree
from scipy import stats
import re

def shannon_entropy(weights, bins='auto', value_range=None):
    counts, _ = np.histogram(weights.flatten(), bins='auto', range=value_range)
    print("Count shape",counts.shape)
    probs = counts / counts.sum()
    probs = probs[probs > 0]  # drop empty bins (log2(0) undefined)
    return -np.sum(probs * np.log2(probs))

def plot_histogram(weights, title,subtitle, out_path, color="lightblue", bins='auto'):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.hist(weights.flatten(), bins=bins, color=color, edgecolor="black",linewidth=0.6)
    ax.text(0.5, 1.13, title, transform=ax.transAxes,
        ha="center", fontsize=11)
    ax.text(0.5, 1.03, subtitle, transform=ax.transAxes,
        ha="center", fontsize=9, color="dimgray")

    ax.set_xlabel("weight value")
    ax.set_ylabel("count")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close(fig)
    
def makeheatmaps(data,n, typ,out_path, title=False,saveto=False):#, gridspec_kw={'width_ratios': [1, 1, 1,1,1, 0.1]}
    fig, ax = plt.subplots(1,data.shape[1],figsize=(30,20), layout='constrained',squeeze=False)
    print(data.shape)
    ax = ax[0]
    weight_mtx=np.zeros((n,n))
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.9))
    if title:
        fig.text(0.5, 0.95, title, transform=fig.transFigure,
            ha="center", fontsize=14)
        fig.text(0.5, 0.91, typ+" weights for each distance pair", transform=fig.transFigure,
            ha="center", fontsize=12, color="dimgray")
    vmax = np.abs(data).max()
    norm = mcolors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    im = None
    for k in range(data.shape[1]):
        z=0
        #print(k)
        for i in range(n-1):
            j=i+1
            while j<n:
                #print(i,j,z)
                weight_mtx[i,j]=data[z,k]
                z+=1
                j+=1
        #weight_mtx[np.isclose(weight_mtx, 0, atol=1)] = 0
        new_arr = np.argwhere((weight_mtx > 1) | (weight_mtx<-1))
        new_set = set([])
        im = ax[k].imshow(weight_mtx, cmap="RdBu", norm=norm)
        # ax[k].text(0.5, -0.3, str(new_arr), 
        #    ha='center', va='top', transform=ax[k].transAxes, fontsize=10)
        ax[k].set_title("output "+str(k))
    if saveto:
        np.save(saveto, weight_mtx)
        
    cax = ax[-1].inset_axes([1.05, 0.05, 0.05, 0.9])
    fig.colorbar(im,cax=cax, label="weight value", location="right", orientation="vertical")
    #plt.tight_layout()
    plt.savefig(out_path.replace("histogram","grid").replace(".png","_"+typ+".png"), dpi=300)
    plt.close(fig)

def wald_test_two_groups(x, y):
    """
    Wald test for difference in means between two independent groups.

    Returns:
        statistic, p_value
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    nx = len(x)
    ny = len(y)

    mean_diff = np.mean(x) - np.mean(y)

    # Standard errors of the two sample means
    se = np.sqrt(
        np.var(x, ddof=1) / nx +
        np.var(y, ddof=1) / ny
    )

    wald_stat = (mean_diff / se) ** 2
    p_value = 2 * stats.norm.sf(abs(wald_stat))

    return wald_stat, p_value


def wald_tests_on_tree(tree, leaf_values,mode):
    """
    Run a Wald test between the leaves of the two children
    of every internal node, including the root.

    Parameters
    ----------
    tree : ete3
        Parsed ete3 tree

    leaf_values : dict
        Mapping from leaf name to numeric value.

    Returns
    -------
    results : list of dict
    """

    results = []
    first=True
    # traverse() includes the root and all internal nodes
    for node in tree.traverse("postorder"):

        # Skip leaves
        if node.is_leaf():
            continue

        children = node.children

        # This assumes a strictly binary tree
        if len(children) != 2:
            raise ValueError(
                f"Node {node.name!r} does not have exactly two children"
            )

        left, right = children

        left_leaves = left.get_leaf_names()
        right_leaves = right.get_leaf_names()

        x = np.array([leaf_values[name] for name in left_leaves])
        y = np.array([leaf_values[name] for name in right_leaves])
        #print("Shapes",x.shape, y.shape)
        if len(x) > 2 and len(y) > 2:
            for i in range(len(x[0])): #iterate over neurons or distance vector (from matrix)
                #print(i)
                statistic, p_value = wald_test_two_groups([x[c,i] for c in range(x.shape[0])], [y[c,i] for c in range(y.shape[0])])
                if mode == "distances":
                        results.append({
                            "node": node.name,
                            #"left_leaves": left_leaves,
                            #"right_leaves": right_leaves,
                            "position_in_vector": i,
                            "n_left": len(x),
                            "n_right": len(y),
                            "wald_statistic": statistic,
                            "p_value": p_value,
                        })
                elif mode == "features":
                        results.append({
                            "node": node.name,
                            #"left_leaves": left_leaves,
                            #"right_leaves": right_leaves,
                            "neuron": i,
                            "n_left": len(x),
                            "n_right": len(y),
                            "p_value": p_value,
                            "wald_statistic": statistic,
                        })
    return results

#weightdir="/data/joscha/output/qtools/TANGO1_sheet_Helix_residues_no_outlier_names_thresh0aa_333_annotatedname/trained_models_test/2026_11_03__06_43_43/weights/"
#outfile_prefix = "/data/joscha/output/qtools/TANGO1_sheet_Helix_residues_no_outlier_names_thresh0aa_333_annotatedname/"

def workflow(weightdir, outfile_prefix, outfile_prefix2, h5_file, epoch, positions):
    out_path= h5_file.replace(".h5", "_histogram.png")

    tree_file= outfile_prefix+'tree_name.ph'
    features_file=weightdir.split("weights")[0]+f"features/epoch_{epoch}.npz"


    vector_file = outfile_prefix+f"vectors.csv"
    data = pd.read_csv(vector_file)
    data['mtxvector'] = data['mtxvector'].apply(ast.literal_eval)
    mtxvectors = np.array(data['mtxvector'].tolist())
    avg_vector = mtxvectors.mean(axis=0)#.tolist()

    with h5py.File(h5_file, "r") as f:
        def load_kernel(name, obj):
            global weights
            if 'dense' in name and 'kernel' in name and isinstance(obj, h5py.Dataset):
                print(f"Layer path: {name}")
                print(f"Weights shape: {obj.shape}")
                weights = obj[:] # This is your numpy weight matrix
                

        f.visititems(load_kernel)
    number_of_bins=100
    print(f"avg_input shape: {avg_vector.shape}  ",f"(must match weights.shape[0] = {weights.shape[0]})")
    features=np.load(features_file)["features"]



    #result = mtxvectors[:, None, :] * weights.T[None, :, :]
    print(mtxvectors.shape)
    tree = Tree(tree_file, format=1)
    leaf_values,leaf_features = dict(),dict()
    leaf_names = sorted(tree.get_leaf_names(),key=lambda x: int(re.search(r"_(\d+)", x).group(1)))
    print(leaf_names)
    print(features.shape)
    for i in range(mtxvectors.shape[0]):
        leaf_values[leaf_names[i]]= mtxvectors[i]
        leaf_features[leaf_names[i]]=features[i]
    wald_on_distances=wald_tests_on_tree(tree,leaf_values, mode="distances")

    wald_on_features=wald_tests_on_tree(tree, leaf_features,mode="features")
    print(wald_on_features)
    np.save(outfile_prefix2+f"wald_on_distances{epoch}.npy", wald_on_distances, allow_pickle=True)
    np.save(outfile_prefix2+f"wald_on_features{epoch}.npy", wald_on_features, allow_pickle=True)

    title="35 Taxa of TANGO1 with 62 gap-free columns"
    entropy=shannon_entropy(weights)
    plot_histogram(weights, title,
    f"weights\n"+
    f"Entropy={entropy:.3f} bits", out_path, bins = number_of_bins)


    norm_weights= weights*avg_vector[:, None]
    print(norm_weights.shape)
    np.save(weightdir+f"/norm_weights{epoch}.npy", norm_weights)

    entropy_norm = shannon_entropy(norm_weights,bins=number_of_bins)
    print(f"Entropy of normalized weights: {entropy_norm:.4f} bits")
    plot_histogram(
        norm_weights,title,
        f"weights, normalized\n"+
        f"Entropy={entropy_norm:.3f} bits",
        out_path.replace(".png","_norm.png"),
        color="chocolate",bins = number_of_bins
    )

    n=int((sqrt(8*len(avg_vector)+1)+1)/2)
    print("n=",n)

    # makeheatmaps(weights,
    #              n, 
    #              "raw",
    #              title=title)
    # makeheatmaps(norm_weights,
    #              n, 
    #              "normalized",
    #              title=title)
    makeheatmaps(np.transpose(np.array([avg_vector])),
                n,
                f"averaged distances",
                out_path,
                title=title,
                saveto=outfile_prefix+"avgdist.npy")
    makeheatmaps(weights*np.transpose(np.array([avg_vector])),
                n,
                f"normalized experiment{epoch}",
                out_path,
                title=title)
    makeheatmaps(weights,
                n, 
                f"raw weights{epoch}",
                out_path,
                title=title)
    command=f"/data/joscha/Skripte/run-make-viewer.sh {outfile_prefix2} {positions} {epoch}"
    print(command)
    os.system(command)

def main():
    weightdir=sys.argv[1]
    positions=sys.argv[2]
    weightdir= re.sub(r"/+", "/", weightdir)
    outfile_prefix = "/".join(weightdir.split("/")[:-4])+"/"
    outfile_prefix2= "/".join(weightdir.split("/")[:-2])+"/"
    print(outfile_prefix) 
    for h5file in Path(weightdir).rglob("*.h5"):
        if m := re.search(r"m(\d+)", h5file.stem):
            epoch = m.group(1)
        workflow(weightdir, outfile_prefix, outfile_prefix2, str(h5file), epoch, positions)


if __name__ == "__main__":
    sys.exit(main())