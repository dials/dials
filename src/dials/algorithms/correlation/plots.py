from __future__ import annotations

import copy
import sys
from collections import OrderedDict

import numpy as np

from dials.algorithms.clustering.plots import scipy_dendrogram_to_plotly_json
from dials.util.plotly_utils import round_for_json


def linkage_matrix_to_dict(linkage_matrix: np.ndarray) -> OrderedDict:
    """
    Convert a linkage matrix to a dictionary.
    Args:
            linkage_matrix(numpy.ndarray): linkage matrix from hierarchy.linkage methods
    Returns:
            link_dict(collections.OrderedDict): linkage matrix converted to dictionary format
    """

    from scipy.cluster import hierarchy

    tree = hierarchy.to_tree(linkage_matrix, rd=False)

    d = {}

    # https://gist.github.com/mdml/7537455

    def add_node(node):
        if node.is_leaf():
            return
        cluster_id = node.get_id() - len(linkage_matrix) - 1
        row = linkage_matrix[cluster_id]
        d[cluster_id + 1] = {
            "datasets": [i + 1 for i in sorted(node.pre_order())],
            "height": row[2],
        }

        # Recursively add the current node's children
        if node.left:
            add_node(node.left)
        if node.right:
            add_node(node.right)

    add_node(tree)

    link_dict = OrderedDict(sorted(d.items()))

    return link_dict


def plot_dims(dims: list, funcs: list, chosen_dim: int) -> dict:
    """
    Prepares a plotly-style plot of the dimension optimisation procedure.
    Args:
        dims(list): list of dimensions tested
        funcs(list): resulting functional when the tested number of dimensions is used in the cos-angle clustering procedure
    Returns:
        d(dict): dimensionality analysis plot saved as a dictionary for future plotting
    """
    d = {
        "dimensions": {
            "data": [
                {
                    "x": dims,
                    "y": funcs,
                    "type": "line",
                    "name": "Residual of rij",
                },
                {
                    "x": [None],
                    "y": [None],
                    "mode": "lines",
                    "line": {"color": "black", "dash": "dash"},
                    "name": f"Chosen dimension = {chosen_dim}",
                    "hoverinfo": "skip",
                },
            ],
            "layout": {
                "title": "Residual for each tested dimension",
                "xaxis": {"title": "Dimension"},
                "yaxis": {"title": "Functional"},
                "legend": {
                    "x": 0.98,
                    "y": 0.98,
                    "xref": "paper",
                    "yref": "paper",
                    "xanchor": "right",
                    "yanchor": "top",
                },
                "shapes": [
                    {
                        "type": "line",
                        "x0": chosen_dim,
                        "x1": chosen_dim,
                        "y0": 0,
                        "y1": 1,
                        "xref": "x",
                        "yref": "paper",
                        "line": {"color": "black", "dash": "dash"},
                    }
                ],
            },
            "help": """\
A line graph showing the residual remaining in the minimisation for
each tested dimension. The chosen number of dimensions occurs when the
residual drops into the level of the noise as determined by an elbow plot
analysis (Zhang et al 2006).
""",
        }
    }
    return d


def plot_reachability(
    nums: np.ndarray, reach: np.ndarray, labels: np.ndarray, all_data: np.ndarray
) -> dict:
    """
    Prepares a plotly-style figure of the reachability plot calculated by OPTICS.
    Args:
        nums (np.ndarray): array of datasets in OPTICS cluster order - NOT the same as dataset IDS
        reach (np.ndarray): reachability value between neighbouring datasets
        labels (np.ndarray): labels for which cluster each point belongs to in OPTICS cluster order
        all_data (np.ndarray): all dataset labels
    Returns:
        d (dict): plotly-style dictionary of reachability plot
    """

    unique_labels = set(labels)
    unique_labels = sorted(unique_labels)
    n_clusters = max(len(unique_labels) - (1 if -1 in unique_labels else 0), 1)

    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    colours = plt.cm.nipy_spectral(np.linspace(0.1, 0.9, n_clusters)).tolist()

    if -1 in unique_labels:
        colours.insert(0, (0, 0, 0, 1))
    data = []
    for k, col in zip(unique_labels, colours):
        isel = np.where(labels == k)[0]
        data.append(
            {
                "x": nums[isel].tolist(),
                "y": reach[isel].tolist(),
                "mode": "markers",
                "type": "bar",
                "marker": {
                    "color": "rgb({:f},{:f},{:f})".format(*tuple(col[:3])),
                },
                "name": "Cluster %i" % k if k >= 0 else "Noise",
                "text": all_data[isel].tolist(),
                "hovertemplate": "Dataset %{text}",
            }
        )

    d = {
        "reachability": {
            "data": data,
            "layout": {
                "title": "OPTICS Reachability",
                "xaxis": {"title": "Cluster-order of Datasets"},
                "yaxis": {"title": "Reachability Distance Between Datasets"},
                "hovermode": "closest",
            },
            "help": """\
Reachability plot from OPTICS analysis (M. Ankerst et al, 1999, ACM SIGMOD). As this is a density-
based method, datasets close together (in the cosym plots) have low reachability values and appear as valleys in the plot.
A deeper valley corresponds to a denser cluster. Cluster boundaries are defined by the 'xi' parameter.
It defines the minimum steepness between two points on the plot for a cluster boundary to exist. This
parameter can be tailored like other dials input parameters. A larger value of xi will be less sensitive to
boundaries (and thus may join more similar clusters), while a smaller value of xi will tend to include
more datasets in clusters that may be better described as noise. NOTE: the dataset numbers on the x-axis
DO NOT correspond with the dataset ids. For more information, see documentation from scikit-learn implementation:
https://scikit-learn.org/stable/modules/generated/sklearn.cluster.OPTICS.html
""",
        }
    }
    return d


def to_plotly_json(
    correlation_matrix: np.ndarray,
    linkage_matrix: np.ndarray,
    labels: list = None,
    matrix_type: str = "correlation",
) -> dict:
    """
    Prepares a plotly-style plot of the heatmap corresponding to the input matrix
    with dendrograms on the top and left sides.
    Args:
        correlation_matrix(numpy.ndarray): pair-wise correlation matrix
        linkage_matrix(numpy.ndarray): linkage matrix describing dendrogram-style clustering of correlation matrix
        labels(list): desired labels for datasets
        matrix_type(str): must be "correlation" or "cos_angle"
    Returns:
        d(dict): heatmap and dendrogram plot expressed as a dictionary for future graphical display
    """

    from scipy.cluster import hierarchy

    if matrix_type not in ("correlation", "cos_angle"):
        sys.exit(
            f"Matrix type input as {matrix_type}, but needs to be 'correlation' or 'cos_angle'"
        )

    ddict = hierarchy.dendrogram(
        linkage_matrix,
        color_threshold=0.05,
        labels=labels,
        show_leaf_counts=False,
        no_plot=True,
    )

    # Converts the dendrogram to plotly json format - y2_dict is the one above the heatmap
    y2_dict = scipy_dendrogram_to_plotly_json(
        ddict, "Dendrogram", xtitle="Individual datasets", ytitle="Ward distance"
    )

    # x2_dict is the same dendrogram but positioned left of the heatmap
    x2_dict = copy.deepcopy(y2_dict)
    for d in y2_dict["data"]:
        d["yaxis"] = "y2"
        d["xaxis"] = "x2"

    # Switches x and y data so that the dendrogram will be rotated 90deg
    # This orientatates it to match with the heatmap
    for d in x2_dict["data"]:
        x = d["x"]
        y = d["y"]
        d["x"] = y
        d["y"] = x
        d["yaxis"] = "y3"
        d["xaxis"] = "x3"

    # Reorders the matrix into the same order as the dendrogram for the plots
    D = correlation_matrix
    index = ddict["leaves"]
    D = D[index, :]
    D = D[:, index]
    ccdict = {
        "data": [
            {
                "name": "%s_matrix" % matrix_type,
                "x": round_for_json(list(range(D.shape[0])), ndigits=4),
                "y": round_for_json(list(range(D.shape[1])), ndigits=4),
                "z": round_for_json(D.tolist(), ndigits=4),
                "type": "heatmap",
                "colorbar": {
                    "title": (
                        "Correlation coefficient"
                        if matrix_type == "correlation"
                        else "cos(angle)"
                    ),
                    "titleside": "right",
                    "xpad": 0,
                },
                "colorscale": "YIOrRd",
                "xaxis": "x",
                "yaxis": "y",
            }
        ],
        "layout": {
            "autosize": False,
            "bargap": 0,
            "height": 1000,
            "hovermode": "closest",
            "margin": {"r": 20, "t": 50, "autoexpand": True, "l": 20},
            "showlegend": False,
            "title": "Dendrogram Heatmap",
            "width": 1000,
            "xaxis": {
                "domain": [0.2, 0.9],
                "mirror": "allticks",
                "showgrid": False,
                "showline": False,
                "showticklabels": True,
                "tickmode": "array",
                "ticks": "",
                "ticktext": y2_dict["layout"]["xaxis"]["ticktext"],
                "tickvals": list(range(len(y2_dict["layout"]["xaxis"]["ticktext"]))),
                "tickangle": 300,
                "title": "",
                "type": "linear",
                "zeroline": False,
            },
            "yaxis": {
                "domain": [0, 0.78],
                "anchor": "x",
                "mirror": "allticks",
                "showgrid": False,
                "showline": False,
                "showticklabels": True,
                "tickmode": "array",
                "ticks": "",
                "ticktext": y2_dict["layout"]["xaxis"]["ticktext"],
                "tickvals": list(range(len(y2_dict["layout"]["xaxis"]["ticktext"]))),
                "title": "",
                "type": "linear",
                "zeroline": False,
            },
            "xaxis2": {
                "domain": [0.2, 0.9],
                "anchor": "y2",
                "showgrid": False,
                "showline": False,
                "showticklabels": False,
                "zeroline": False,
            },
            "yaxis2": {
                "domain": [0.8, 1],
                "anchor": "x2",
                "showgrid": False,
                "showline": False,
                "zeroline": False,
            },
            "xaxis3": {
                "domain": [0.0, 0.1],
                "anchor": "y3",
                "range": [max(max(d["x"]) for d in x2_dict["data"]), 0],
                "showgrid": False,
                "showline": False,
                "tickangle": 300,
                "zeroline": False,
            },
            "yaxis3": {
                "domain": [0, 0.78],
                "anchor": "x3",
                "showgrid": False,
                "showline": False,
                "showticklabels": False,
                "zeroline": False,
            },
        },
    }
    d = ccdict
    d["data"].extend(y2_dict["data"])
    d["data"].extend(x2_dict["data"])

    d["clusters"] = linkage_matrix_to_dict(linkage_matrix)

    return d


def plot_pca_coords(
    pca_coords,
    axes_labels,
    dimensions,
    cluster_labels=None,
    cluster_list=None,
    noise_labels=None,
):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    max_range = max(np.max(pca_coords), 1)
    min_range = min(np.min(pca_coords), -1)

    # Add a buffer for nicer display

    if max_range > 0.98:
        max_range += 0.1

    if min_range < -0.98:
        min_range += -0.1

    data_range = [min_range, max_range]

    graph_data = []

    if cluster_list:
        clusters = []
        unique_labels = sorted(dict.fromkeys(cluster_labels))
        n_clusters = max(len(unique_labels) - (1 if -1 in unique_labels else 0), 1)
        colours = plt.cm.nipy_spectral(np.linspace(0.1, 0.9, n_clusters)).tolist()

        if -1 in unique_labels:
            colours.insert(0, (0, 0, 0, 1))

        for i, col in zip(unique_labels, colours):
            dim_data = []

            for j in dimensions:
                coord_data = []
                for lab, dat in zip(cluster_labels, pca_coords):
                    if lab == i:
                        coord_data.append(dat[j])
                dim_dict = {
                    "label": axes_labels[str(j)],
                    "values": coord_data,
                    "axis": {"matches": True},
                }
                dim_data.append(dim_dict)
                for cluster in cluster_list:
                    if cluster.cluster_id == i:
                        labels = cluster.labels
                if i == -1:
                    labels = noise_labels
            ddict = {
                "name": "Cluster %i" % i if i >= 0 else "Noise",
                "type": "splom",
                "dimensions": dim_data,
                "diagonal": {"visible": False},
                "marker": {
                    "color": "rgb({:f},{:f},{:f})".format(*tuple(col[:3])),
                    "size": 3,
                },
                "text": labels,
                "hovertemplate": "Dataset %{text}",
            }
            clusters.append(ddict)

        graph_data = clusters

    else:
        dim_data = []

        for j in dimensions:
            coord_data = []
            for dat in pca_coords:
                coord_data.append(dat[j])
            dim_dict = {
                "label": axes_labels[str(j)],
                "values": coord_data,
                "axis": {"matches": True},
            }
            dim_data.append(dim_dict)

        graph_data = [
            {
                "name": "Data",
                "type": "splom",
                "dimensions": dim_data,
                "diagonal": {"visible": False},
                "marker": {
                    "color": "rgb(0,0,0)",
                    "size": 3,
                },
            }
        ]

    layout = {}
    for i in dimensions:
        xtitle = "xaxis" + str(i + 1)
        ytitle = "yaxis" + str(i + 1)

        layout[xtitle] = {"range": data_range}
        layout[ytitle] = {"range": data_range}
        layout["hovermode"] = "closest"

    d = {
        "data": graph_data,
        "layout": layout,
        "help": """\
Full principal components analysis of the outcome of the cosym multi-dimensional analysis.
The number of principal components visualised is equal to the number of dimensions identified by the cosym analysis
(or the 6 most significant for simpler visualisation if higher dimensions were used).The percentages reported
on each axis label is equal to the variance in the data explained by each principal component. Each point
corresponds to an individual data set. The lengths of the vectors are inversely related to the amount of random
error in each dataset; however, because each plot is a projection in 2D, the corresponding coordinates are not
always directly representative of the length of the vector in multi-dimensional space (unless the analysis is
2-dimensional). The angular separation between any pair, or groups, of vectors is a measure of the systematic
differences between the data sets (could be the presence of non-isomorphism). Note: the zoom tool may be used to
quickly zoom all axes with the same principal component, and the lasso select and the box select tools may be used
to select subsets of data sets to visualise them through the different plots.
        """,
    }
    return d
