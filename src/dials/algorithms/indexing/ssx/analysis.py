from __future__ import annotations

import logging
import math
import os

import numpy as np
from jinja2 import ChoiceLoader, Environment, PackageLoader

from scitbx.array_family import flex

from dials.algorithms.clustering import plots as cluster_plotter
from dials.algorithms.clustering.unit_cell import (
    Cluster,
    ClusteringResult,
    cluster_unit_cells,
)
from dials.util import tabulate
from dials.util.plotly_utils import round_for_json

logger = logging.getLogger("dials.algorithms.indexing.ssx.analysis")


def generate_html_report(plots: dict, filename: str | os.PathLike) -> None:
    loader = ChoiceLoader(
        [
            PackageLoader("dials", "templates"),
            PackageLoader("dials", "static", encoding="utf-8"),
        ]
    )
    env = Environment(loader=loader)
    template = env.get_template("simple_report.html")
    html = template.render(
        page_title="DIALS SSX indexing report",
        panel_title="Indexing plots",
        graphs=plots,
    )
    with open(filename, "wb") as f:
        f.write(html.encode("utf-8", "xmlcharrefreplace"))


def make_summary_table(results_summary: dict) -> tabulate:
    # make a summary table
    overall_summary_header = [
        "Image",
        "expt_id",
        "n_indexed",
        "RMSD X",
        "RMSD Y",
        "RMSD dPsi",
    ]

    rows = []
    total = 0
    if any(len(v) > 1 for v in results_summary.values()):
        show_lattices = True
        overall_summary_header.insert(1, "lattice")
    else:
        show_lattices = False
    for k in sorted(results_summary.keys()):
        for j, cryst in enumerate(results_summary[k]):
            if not cryst["n_indexed"] or not cryst["n_strong"]:
                continue
            n_idx, n_strong = (cryst["n_indexed"], cryst["n_strong"])
            frac_idx = f"{n_idx}/{n_strong} ({100 * n_idx / n_strong:2.1f}%)"
            row = [
                cryst["Image"],
                str(total),
                frac_idx,
                cryst["RMSD_X"],
                cryst["RMSD_Y"],
                cryst["RMSD_dPsi"],
            ]
            if show_lattices:
                row.insert(1, j + 1)
            rows.append(row)
            total += 1

    summary_table = tabulate(rows, overall_summary_header)
    return summary_table


def combine_results_dicts(results_summaries: list[dict]) -> dict:
    """For a list of dictionaries, each with keys 0..n-1,
    combine into a single dictionary with keys 0..ntot-1"""
    combined_summary = {}
    n_overall = 0
    for d in results_summaries:
        n_this = len(d)
        for i in range(n_this):
            combined_summary[i + n_overall] = d.pop(i)
        n_overall += n_this
    return combined_summary


def make_cluster_plots(large_clusters: list[Cluster]) -> dict:
    cluster_plots = {}
    for n, cluster in enumerate(large_clusters):
        uc_params = [flex.double() for i in range(6)]
        for cs in cluster.crystal_symmetries:
            ucp = cs.unit_cell().parameters()
            for i in range(6):
                uc_params[i].append(ucp[i])
        d_this = cluster_plotter.plot_uc_histograms(uc_params)
        d_this["uc_scatter"]["layout"]["title"] += f" cluster {n + 1}"
        d_this["uc_hist"]["layout"]["title"] += f" cluster {n + 1}"
        if "uc_angle_hist" in d_this:
            d_this["uc_angle_hist"]["layout"]["title"] += f" cluster {n + 1}"
        d_this[f"uc_scatter_{n}"] = d_this.pop("uc_scatter")
        d_this[f"uc_hist_{n}"] = d_this.pop("uc_hist")
        if "uc_angle_hist" in d_this:
            d_this[f"uc_angle_hist_{n}"] = d_this.pop("uc_angle_hist")
        cluster_plots.update(d_this)
    return cluster_plots


def report_on_crystal_clusters(crystal_symmetries, make_plots=True, threshold=5000):
    clustering = cluster_unit_cells(
        crystal_symmetries,
        threshold=threshold,
    )
    cluster_plots = {}
    large_clusters = []
    min_cluster_pc = 5
    if not clustering:  # could happen e.g. if only one unit cell
        large_clusters = [Cluster(crystal_symmetries)]
    else:
        threshold = math.floor((min_cluster_pc / 100) * len(crystal_symmetries))
        large_clusters = [c for c in clustering.clusters if len(c) > threshold]
        large_clusters.sort(key=len, reverse=True)

    if large_clusters:
        logger.info(
            f"""
Unit cell clustering analysis, clusters with >{min_cluster_pc}% of the number of crystals indexed
{ClusteringResult(large_clusters)}
"""
        )
        if make_plots:
            cluster_plots = make_cluster_plots(large_clusters)
    else:
        logger.info(
            f"No clusters found with >{min_cluster_pc}% of the number of crystals."
        )
    return cluster_plots, large_clusters


def generate_plots(summary_data: dict) -> dict:
    """Generate indexing plots from the summary data from index_all_concurrent"""
    # n_indexed_arrays are cumulative n_indexed for nth lattice
    n_indexed_arrays = [np.zeros(len(summary_data))]
    rmsd_x_arrays = [np.zeros(len(summary_data))]
    rmsd_y_arrays = [np.zeros(len(summary_data))]
    rmsd_z_arrays = [np.zeros(len(summary_data))]
    n_total_indexed = np.zeros(len(summary_data))
    n_strong_array = np.zeros(len(summary_data))
    n_lattices = 1

    sorted_keys = sorted(summary_data.keys())
    images = np.array(sorted_keys)

    for i, k in enumerate(sorted_keys):
        n_lattices_this = len(summary_data[k])
        n_strong_array[i] = summary_data[k][0]["n_strong"]
        for j, cryst in enumerate(summary_data[k]):
            if not cryst["n_indexed"]:
                continue
            if n_lattices_this > n_lattices:
                for _ in range(n_lattices_this - n_lattices):
                    n_indexed_arrays.append(np.zeros(len(summary_data)))
                    rmsd_x_arrays.append(np.zeros(len(summary_data)))
                    rmsd_y_arrays.append(np.zeros(len(summary_data)))
                    rmsd_z_arrays.append(np.zeros(len(summary_data)))
                n_lattices = n_lattices_this
            n_indexed_arrays[j][i] = cryst["n_indexed"]
            rmsd_x_arrays[j][i] = cryst["RMSD_X"]
            rmsd_y_arrays[j][i] = cryst["RMSD_Y"]
            rmsd_z_arrays[j][i] = cryst["RMSD_dPsi"]
            n_total_indexed[i] += cryst["n_indexed"]

    n_indexed_data = [
        {
            "x": images.tolist(),
            "y": n_indexed_arrays[0].tolist(),
            "type": "scatter",
            "mode": "markers",
            "name": "N indexed",
        },
    ]
    rmsd_data = [
        {
            "x": images[rmsd_x_arrays[0] > 0].tolist(),
            "y": round_for_json(rmsd_x_arrays[0][rmsd_x_arrays[0] > 0].tolist()),
            "type": "scatter",
            "mode": "markers",
            "name": "RMSD X",
        },
        {
            "x": images[rmsd_y_arrays[0] > 0].tolist(),
            "y": round_for_json(rmsd_y_arrays[0][rmsd_y_arrays[0] > 0].tolist()),
            "type": "scatter",
            "mode": "markers",
            "name": "RMSD Y",
        },
    ]
    rmsdz_data = [
        {
            "x": images[rmsd_z_arrays[0] > 0].tolist(),
            "y": round_for_json(rmsd_z_arrays[0][rmsd_z_arrays[0] > 0].tolist()),
            "type": "scatter",
            "mode": "markers",
            "name": "RMSD dPsi",
        },
    ]
    if not rmsdz_data[0][
        "x"
    ]:  # e.g. if using indexer that doesn't produce an estimate of this quantity
        rmsdz_data = []
    if n_lattices > 1:
        n_indexed_data[0]["name"] += " (lattice 1)"
        rmsd_data[0]["name"] += " (lattice 1)"
        rmsd_data[1]["name"] += " (lattice 1)"
        if rmsdz_data:
            rmsdz_data[0]["name"] += " (lattice 1)"
        for i, arr in enumerate(n_indexed_arrays[1:]):
            sub_images = images[arr > 0]
            sub_data = arr[arr > 0]
            n_indexed_data.append(
                {
                    "x": sub_images.tolist(),
                    "y": sub_data.tolist(),
                    "type": "scatter",
                    "mode": "markers",
                    "name": f"N indexed (lattice {i + 2})",
                }
            )
        for i, arr in enumerate(rmsd_x_arrays[1:]):
            sub_images = images[arr > 0]
            sub_data_x = arr[arr > 0]
            sub_data_y = rmsd_y_arrays[i + 1][arr > 0]
            rmsd_data.append(
                {
                    "x": sub_images.tolist(),
                    "y": round_for_json(sub_data_x.tolist()),
                    "type": "scatter",
                    "mode": "markers",
                    "name": f"RMSD X (lattice {i + 2})",
                },
            )
            rmsd_data.append(
                {
                    "x": sub_images.tolist(),
                    "y": round_for_json(sub_data_y.tolist()),
                    "type": "scatter",
                    "mode": "markers",
                    "name": f"RMSD Y (lattice {i + 2})",
                },
            )
        if rmsdz_data:
            for i, arr in enumerate(rmsd_z_arrays[1:]):
                sub_images = images[arr > 0]
                sub_data = arr[arr > 0]
                rmsdz_data.append(
                    {
                        "x": sub_images.tolist(),
                        "y": round_for_json(sub_data.tolist()),
                        "type": "scatter",
                        "mode": "markers",
                        "name": f"RMSD dPsi (lattice {i + 2})",
                    },
                )
    percent_indexed = np.zeros(shape=(n_total_indexed.size,))
    sel = n_strong_array > 0
    sel_n_tot = n_total_indexed[sel]
    sel_n_strong = n_strong_array[sel]
    percent_indexed[sel] = 100 * sel_n_tot / sel_n_strong
    images = images.tolist()
    n_indexed_data.append(
        {
            "x": images,
            "y": n_strong_array.tolist(),
            "type": "scatter",
            "mode": "markers",
            "name": "N strong",
        },
    )

    percent_bins = np.linspace(0, 100, 51)
    percent_hist = np.histogram(percent_indexed, percent_bins)[0]

    def _generate_hist_data(rmsd_arrays, step=0.01):
        all_rmsd = np.concatenate(rmsd_arrays)
        all_rmsd = all_rmsd[all_rmsd > 0]
        if len(all_rmsd) == 1:
            return (
                np.array([0, 1, 0]),
                np.array([all_rmsd[0] - step, all_rmsd[0], all_rmsd[0] + step]),
            )
        mult = int(1 / 0.01)
        start = math.floor(np.min(all_rmsd) * mult) / mult
        stop = math.ceil(np.max(all_rmsd) * mult) / mult
        nbins = max(1, int((stop - start) / step))
        hist, bin_edges = np.histogram(
            all_rmsd,
            bins=nbins,
            range=(start, stop),
        )
        bin_centers = bin_edges[:-1] + np.diff(bin_edges) / 2
        return hist, bin_centers

    # check whether rmsd data is available, may not have been generated if refinement_protocol.mode=None
    # since in this case xyzcal is not calculated
    rmsd_usable = np.isfinite(rmsd_x_arrays[0]) & (rmsd_x_arrays[0] > 0)
    if np.any(rmsd_usable):
        hist_x, bin_centers_x = _generate_hist_data(rmsd_x_arrays)
        hist_y, bin_centers_y = _generate_hist_data(rmsd_y_arrays)
        if rmsdz_data:
            hist_z, bin_centers_z = _generate_hist_data(rmsd_z_arrays, 0.001)
        else:
            hist_z, bin_centers_z = None, None
    else:
        hist_x, bin_centers_x = None, None
        hist_y, bin_centers_y = None, None
        hist_z, bin_centers_z = None, None

    plots = {
        "n_indexed": {
            "data": n_indexed_data,
            "layout": {
                "title": "Number of indexed reflections per image",
                "xaxis": {"title": "image number"},
                "yaxis": {"title": "N reflections"},
            },
        },
        "percent_indexed": {
            "data": [
                {
                    "x": images,
                    "y": round_for_json(percent_indexed.tolist()),
                    "type": "scatter",
                    "mode": "markers",
                    "name": "Percentage of strong spots indexed",
                }
            ],
            "layout": {
                "title": "Percentage of strong spots indexed per image",
                "xaxis": {"title": "image number"},
                "yaxis": {"title": "Percentage"},
            },
        },
        "percent_indexed_hist": {
            "data": [
                {
                    "x": round_for_json(percent_bins.tolist()),
                    "y": percent_hist.tolist(),
                    "type": "bar",
                }
            ],
            "layout": {
                "title": "Distribution of percentage indexed",
                "xaxis": {"title": "Percentage indexed"},
                "yaxis": {"title": "Number of images"},
                "bargap": 0,
            },
        },
    }  # if no rmsd data is available, plots end here
    # if rmsd data is available, add the rmsd plots to the plots dictionary
    if hist_x is not None and hist_y is not None:
        plots.update(
            {
                "rmsds": {
                    "data": rmsd_data,
                    "layout": {
                        "title": "RMSDs (x, y) per image",
                        "xaxis": {"title": "image number"},
                        "yaxis": {"title": "RMSD (px)"},
                    },
                },
                "rmsdz": (
                    {
                        "data": rmsdz_data,
                        "layout": {
                            "title": "RMSD (dPsi) per image",
                            "xaxis": {"title": "image number"},
                            "yaxis": {"title": "RMSD dPsi (deg)"},
                        },
                    }
                    if rmsdz_data
                    else {}
                ),
                "rmsdxy_hist": {
                    "data": [
                        {
                            "x": round_for_json(bin_centers_x.tolist()),
                            "y": hist_x.tolist(),
                            "type": "bar",
                            "name": "RMSD X",
                            "opacity": 0.6,
                        },
                        {
                            "x": round_for_json(bin_centers_y.tolist()),
                            "y": hist_y.tolist(),
                            "type": "bar",
                            "name": "RMSD Y",
                            "opacity": 0.6,
                        },
                    ],
                    "layout": {
                        "title": "Distribution of RMSDs (x, y)",
                        "xaxis": {"title": "RMSD (px)"},
                        "yaxis": {"title": "Number of images"},
                        "bargap": 0,
                        "barmode": "overlay",
                    },
                },
                "rmsdz_hist": (
                    {
                        "data": [
                            {
                                "x": round_for_json(bin_centers_z.tolist(), ndigits=4),
                                "y": hist_z.tolist(),
                                "type": "bar",
                                "name": "RMSD dPsi",
                            },
                        ],
                        "layout": {
                            "title": "Distribution of RMSDs (dPsi)",
                            "xaxis": {"title": "RMSD dPsi (deg)"},
                            "yaxis": {"title": "Number of images"},
                            "bargap": 0,
                        },
                    }
                    if rmsdz_data
                    else {}
                ),
            }
        )
    return plots
