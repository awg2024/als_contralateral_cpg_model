"""
compare_metrics_across_timepoints_lr_rgmnp.py 

This is the primary evaluation script utilised in the contralateral_als modelling script, to analyse how trials and degeneration 
parameters affects the network. This script will produce all plots utilised for panels and then also all metrics and statistical analysis 
as well. 

How to run the script for motor neurone population 
> (JEEVES) python compare_metrics_across_timepoints_lr_rgmnp.py /mnt/d/Users/ag399/Dissertation/ALS_modelling_contralateral/saved_simulations MNP P0_D1 P45_D1 P63_D1 P112_D1
> (MAC) python compare_metrics_across_timepoints_lr_rgmnp.py /Volumes/Application/V0d-paper/GITHUB/als_contralateral_cpg_model/saved_simulations MNP P0_D1


"""

import os
import csv
import sys
from pathlib import Path
from collections import Counter


import warnings 
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from matplotlib.gridspec import GridSpec

from scipy.stats import shapiro, kruskal, wilcoxon
import scikit_posthocs as sp


from calculate_stability_metrics_all_trials import (
    calculate_avg_peak,
    calculate_burst_duration_crossings,
    calculate_cycle_phases,
    calculate_oscillation_frequency,
)


# Suppress all warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
plt.rcParams['svg.fonttype'] = 'none'

settling_time_ms = 1000.0
exported_start_ms = 50.0

# population schemas (different lookups for different populations we will analyse; default is MNP)
POP_SCHEMAS = {

    "MNP": {
        "files": [
            "_output_mnp1.csv",
            "_output_mnp2.csv"
        ],
        "min_peak_distance": 1000,
        "burst_threshold": 0.4,
        "burst_threshold_raw": 8.5,
        "time_resolution": 0.1,
    },

    "RG": {
        "files": [
            "_output_rg1.csv",
            "_output_rg2.csv"
        ],
        "min_peak_distance": 1000,
        "burst_threshold": 0.4,
        "burst_threshold_raw": 50,
        "time_resolution": 0.1,
    },
}


# global flags for the script 
compare_to_healthy      = 1 
save_as_svg             = 1
sanitycheck_parameters  = 0


# figure style for plotting and for publication 
title_fontsize      = 24
axis_label_fontsize = 20
axis_line_thickness = 2


label_mapping = {
    "1_":  "",
    "2_":  " T2",
    "3_":  " T3",
    "4_":  " T4",
    "5_":  " T5",
    "6_":  " T6",
    "7_":  " T7",
    "8_":  " T8",
    "9_":  " T9",
    "10_": " T10",
    "11_": " T11",
    "12_": " T12",
    "13_": " T13",
}

METRIC_COLUMN_LABELS = [
    "Avg Max Neuron Firing Rate Flx",        # 0
    "Avg Max Neuron Firing Rate Ext",        # 1
    "Avg On-Cycle Neuron Firing Rate Flx",   # 2
    "Avg On-Cycle Neuron Firing Rate Ext",   # 3
    "Avg Off-Cycle Neuron Firing Rate Flx",  # 4
    "Avg Off-Cycle Neuron Firing Rate Ext",  # 5
    "Freq Flx",                              # 6
    "Freq Ext",                              # 7
    "Burst Duration Flx",                    # 8
    "Burst Duration Ext",                    # 9
    "Inter-Phase (Left MNP1 vs Right MNP1)", # 10
]

def circular_cv(angles, degrees=True):
    """Circular standard deviation (Mardia): sigma = sqrt(-2 * ln(R)), where R is mean resultant length."""
   
    angles = np.asarray(angles, dtype=float)
    angles = angles[~np.isnan(angles)]

    if len(angles) == 0:
        return np.nan, np.nan
    rads = np.deg2rad(angles) if degrees else angles

    cos_mean = np.nanmean(np.cos(rads))
    sin_mean = np.nanmean(np.sin(rads))
    R = np.clip(
        np.sqrt(cos_mean**2 + sin_mean**2),
        0.0,
        1.0
    )

    if R > 0:
        cv = np.sqrt(-2 * np.log(R))
    else:
        cv = np.nan


    return cv, R


def circular_summary(angles):

    angles = np.asarray(angles, dtype=float)
    angles = angles[np.isfinite(angles)]

    if len(angles) == 0:
        return np.nan, np.nan, np.nan

    mean_deg = np.rad2deg(
        np.angle(
            np.mean(np.exp(1j * np.deg2rad(angles)))
        )
    )

    sd_rad, resultant_length = circular_cv(angles)

    return (
        float(mean_deg),
        float(np.rad2deg(sd_rad)),
        float(resultant_length)
    )

















def run_statistics_wilcoxon_flx_ext(extracted_values_dict, folders, stats_dir, side, compare_trials):
    """
    Wilcoxon signed-rank test between flexor and extensor at each timepoint separately.
    Returns dict: {folder: {metric_name: p_value}}
    """
    metric_pairs = [
        (0, 1, "Max Firing Rate"),
        (2, 3, "On-Cycle Firing Rate"),
        (4, 5, "Off-Cycle Firing Rate"),
        (6, 7, "Frequency"),
        (8, 9, "Burst Duration"),
    ]

    results = {}
    rows    = []

    for folder in folders:
        label = folder.split('/')[-1].replace('P0', 'Healthy')
        results[folder] = {}
        data = np.array(extracted_values_dict.get(folder, []), dtype=float)


        if data.size == 0:
            data = np.empty((0, len(METRIC_COLUMN_LABELS)))

        for flx_idx, ext_idx, metric_name in metric_pairs:
            flx_vals = data[:, flx_idx]
            ext_vals = data[:, ext_idx]
            # Keep only rows where both are finite
            mask = np.isfinite(flx_vals) & np.isfinite(ext_vals)
            flx_clean = flx_vals[mask]
            ext_clean = ext_vals[mask]

            n, p = paired_wilcoxon(
            pd.Series(flx_clean),
            pd.Series(ext_clean))


            results[folder][metric_name] = p
           
            rows.append([label, metric_name, n, p])

    # Save to CSV
    try:
        csv_path = os.path.join(stats_dir, f"wilcoxon_flx_ext_{side}_{compare_trials}.csv")
        pd.DataFrame(rows, columns=["Condition","Metric","Paired_n","p_value"]).to_csv(csv_path, index=False)
    except Exception:
        pass

    return results


def _section(title, width=80):
    print("\n" + "=" * width)
    print(f"  {title}")
    print("=" * width)

def _subsection(title, width=60):
    print(f"\n  {'─' * width}")
    print(f"  {title}")
    print(f"  {'─' * width}")

def _print_summary_table(label, data_array):
    """
    Print mean ± SD / n for key metrics only.
    """
    if len(data_array) == 0:
        print(f"    {label:<20}  — no data")
        return
    arr  = np.array(data_array, dtype=float)
    n    = arr.shape[0]
    cols_to_show = [
        (0,  "Max FR Flx"),
        (1,  "Max FR Ext"),
        (6,  "Freq Flx (Hz)"),
        (7,  "Freq Ext (Hz)"),
        (8,  "Burst Dur Flx (ms)"),
        (9,  "Burst Dur Ext (ms)"),
    ]
    print(f"    {label}  ({n} trials total)")
    print(f"      {'Metric':<24}  {'n':>4}  {'Mean':>8}  {'SD':>8}")
    for idx, name in cols_to_show:
        col = arr[:, idx]
        col = col[~np.isnan(col)]
        if len(col) == 0:
            print(f"      {name:<24}  {0:>4}  {'NaN':>8}  {'NaN':>8}")
        else:
            print(f"      {name:<24}  {len(col):>4}  {np.mean(col):>8.3f} {np.std(col):>8.3f}")

def _print_pvalue_table(side, folders, significance_results, metric_label_pairs,
                        kruskal_results=None, wilcoxon_flx_ext=None):
    folder_labels = [f.split('/')[-1].replace('P0', 'Healthy') for f in folders]
    sig_map = {'0.001': '***', '0.01': '**', '0.05': '*'}

    # Kruskal-Wallis summary 
    if kruskal_results:
        _subsection(f"KRUSKAL-WALLIS  ▸  {side}")
        print(f"    {'Metric':<34}  {'H':>10}  {'p-value':>12}  {'Sig':>5}")
        print(f"    {'-'*34}  {'-'*10}  {'-'*12}  {'-'*5}")
        for col_label, display_name in metric_label_pairs:
            if col_label not in kruskal_results:
                continue
            H   = kruskal_results[col_label]["H"]
            p   = kruskal_results[col_label]["p"]
            stars = next((s for t, s in sig_map.items()
                          if not np.isnan(p) and p <= float(t)), "ns")
            p_str = f"{p:.4e}" if not np.isnan(p) else "NaN"
            H_str = f"{H:.3f}"  if not np.isnan(H) else "NaN"
            print(f"    {display_name:<34}  {H_str:>10}  {p_str:>12}  {stars:>5}")

    # Dunn post-hoc pairwise 
    _subsection(f"DUNN POST-HOC (Bonferroni)  ▸  {side}")
    print(f"    {'Metric':<28}  {'Comparison':<36}  {'p-value':>12}  {'Sig':>5}")
    print(f"    {'-'*28}  {'-'*36}  {'-'*12}  {'-'*5}")
    for col_label, display_name in metric_label_pairs:
        if col_label not in significance_results:
            continue
        df = significance_results[col_label]
        n  = len(df)
        for i in range(n):
            for j in range(i + 1, n):
                try:
                    p = float(df.iloc[i, j])
                except Exception:
                    p = np.nan
                stars = next((s for t, s in sig_map.items()
                              if not np.isnan(p) and p <= float(t)), "ns")
                comp  = f"{folder_labels[i]} vs {folder_labels[j]}"
                p_str = f"{p:.4e}" if not np.isnan(p) else "NaN"
                print(f"    {display_name:<28}  {comp:<36}  {p_str:>12}  {stars:>5}")

    # Wilcoxon Flx vs Ext per timepoint 
    if wilcoxon_flx_ext:
        _subsection(f"WILCOXON SIGNED-RANK (Flx vs Ext per timepoint)  ▸  {side}")
        print(f"    {'Condition':<20}  {'Metric':<28}  {'p-value':>12}  {'Sig':>5}")
        print(f"    {'-'*20}  {'-'*28}  {'-'*12}  {'-'*5}")
        metric_display = {
            "Max Firing Rate":      "Max Firing Rate",
            "On-Cycle Firing Rate": "On-Cycle FR",
            "Off-Cycle Firing Rate":"Off-Cycle FR",
            "Frequency":            "Frequency",
            "Burst Duration":       "Burst Duration",
        }
        for folder in folders:
            cond_label = folder.split('/')[-1].replace('P0', 'Healthy')
            if folder not in wilcoxon_flx_ext:
                continue
            for metric_name, p in wilcoxon_flx_ext[folder].items():
                stars = next((s for t, s in sig_map.items()
                              if not np.isnan(p) and p <= float(t)), "ns")
                p_str = f"{p:.4e}" if not np.isnan(p) else "NaN"
                disp  = metric_display.get(metric_name, metric_name)
                print(f"    {cond_label:<20}  {disp:<28}  {p_str:>12}  {stars:>5}")

# =========================================
# ANALYSIS FUNCTIONS
# =========================================

def load_analysis_trace(file_path, dt_ms=0.1):

    trace = np.loadtxt(
        file_path,
        delimiter=",",
        dtype=float
    )

    if trace.ndim != 1:
        raise ValueError("Population trace must be one-dimensional.")

    start = max(
        0,
        int(np.ceil(
            (settling_time_ms - exported_start_ms) / dt_ms
        ))
    )

    if trace.size <= start:
        raise ValueError("Trace ends before the analysis settling period.")

    return trace[start:]




def analyze_output(
    flx_file,
    ext_file,
    min_dist,
    peak_threshold
):

    try:

        flx = load_analysis_trace(flx_file)
        ext = load_analysis_trace(ext_file)

        if flx.ndim != 1 or ext.ndim != 1:
            raise ValueError("Population traces must be one-dimensional.")

        if len(flx) != len(ext):
            raise ValueError("Flexor and extensor traces have different lengths.")


        if not np.isfinite(flx).all() or not np.isfinite(ext).all():

            max_fr_flx, max_fr_ext = calculate_avg_peak(
                flx,
                ext,
                peak_threshold,
                min_dist
            )

            frequency_flx = calculate_oscillation_frequency(
                flx,
                peak_threshold,
                min_dist
            )

            frequency_ext = calculate_oscillation_frequency(
                ext,
                peak_threshold,
                min_dist
            )

            return (
                max_fr_flx,
                max_fr_ext,
                np.nan,
                np.nan,
                np.nan,
                np.nan,
                frequency_flx,
                frequency_ext,
                np.nan,
                np.nan,
                np.nan
            )

        # Mean peak firing rates
        max_fr_flx, max_fr_ext = calculate_avg_peak(
            flx,
            ext,
            peak_threshold,
            min_dist
        )

        # Burst duration, firing rates and frequency
        (
            duration_flx,
            duration_ext,
            on_cycle_flx,
            off_cycle_flx,
            on_cycle_ext,
            off_cycle_ext,
            frequency_flx,
            frequency_ext,
            _
        ) = calculate_burst_duration_crossings(
            flx,
            ext,
            min_peak_height=peak_threshold,
            min_dist=min_dist
        )

        return (
            max_fr_flx,
            max_fr_ext,
            on_cycle_flx,
            on_cycle_ext,
            off_cycle_flx,
            off_cycle_ext,
            frequency_flx,
            frequency_ext,
            duration_flx,
            duration_ext,
            np.nan,
        )

    except (OSError, ValueError) as e:

        print(f"[ERROR] Skipping trial: {e}")

        return (np.nan,) * 11



def compute_intra_phase_per_cycle(
    flx_file,
    ext_file,
    pop_type
):

    schema = POP_SCHEMAS[pop_type]

    try:

        dt_ms = schema["time_resolution"]

        flx = load_analysis_trace(flx_file, dt_ms)
        ext = load_analysis_trace(ext_file, dt_ms)

        cycle_phases = calculate_cycle_phases(
            flx,
            ext,
            dt_ms=dt_ms,
            min_peak_distance_ms=(
                schema["min_peak_distance"] * dt_ms
            ),
            min_peak_height=schema["burst_threshold"]
        )

        if len(cycle_phases) == 0:
            return [], np.nan, np.nan

        mean_phase = float(
            np.rad2deg(
                np.angle(
                    np.mean(
                        np.exp(1j * np.deg2rad(cycle_phases))
                    )
                )
            )
        )

        circular_sd, _ = circular_cv(
            cycle_phases,
            degrees=True
        )

        return cycle_phases.tolist(), mean_phase, circular_sd

    except (OSError, ValueError) as e:

        print(f"[INTRA-PHASE ERROR] {e}")

        return [], np.nan, np.nan
    

def plot_intra_phase_hemicord(intra_phase_dict, folders, output_dir, pop_type, stats_dir):
    n_folders     = len(folders)
    sides         = ["LEFT", "RIGHT"]
    side_colors   = {"LEFT": "#4878CF", "RIGHT": "#DD8452"}
    side_labels   = {"LEFT": "Left Hemicord", "RIGHT": "Right Hemicord"}
    sig_map       = {'0.001': '***', '0.01': '**', '0.05': '*'}
    MAX_SCATTER   = 50  # max points shown per group

    folder_labels = [
        f.split('/')[-1].replace('P0', 'Healthy').replace('_D1', '').replace('_D2', '')
        for f in folders
    ]

    # ── Figure: single panel, both sides overlaid ────────────────────────
    fig, ax = plt.subplots(figsize=(10, 6))
    fig.suptitle(
        f"Intra-Phase per Timepoint  —  {pop_type}",
        fontsize=13, fontweight='bold',
    )

    group_spacing = 1.6   # distance between timepoint clusters
    pair_offset   = 0.22  # LEFT/RIGHT offset within cluster

    side_offsets = {"LEFT": -pair_offset, "RIGHT": +pair_offset}

    all_x_centers = []  # for xticks
    y_top_global  = 0

    for tp_idx, (folder, tp_label) in enumerate(zip(folders, folder_labels)):
        x_center = 1 + tp_idx * group_spacing
        all_x_centers.append(x_center)

        for side in sides:
            color  = side_colors[side]
            x_pos  = x_center + side_offsets[side]
            vals   = [v for v in intra_phase_dict.get(side, {}).get(folder, [])
                      if not np.isnan(v)]

            if not vals:
                continue

            # Boxplot
            bp = ax.boxplot(
                [vals],
                positions=[x_pos],
                widths=pair_offset * 1.3,
                patch_artist=True,
                medianprops=dict(color='black', linewidth=1.5),
                whiskerprops=dict(linewidth=1.2),
                capprops=dict(linewidth=1.2),
                flierprops=dict(marker='', markersize=0),  # hide fliers; we draw scatter
            )
            bp['boxes'][0].set_facecolor(color)
            bp['boxes'][0].set_alpha(0.65)

            # Capped scatter — random subsample if too many points
            plot_vals = vals
            if len(vals) > MAX_SCATTER:
                rng       = np.random.default_rng(seed=42)
                plot_vals = rng.choice(vals, MAX_SCATTER, replace=False).tolist()

            jitter = np.random.uniform(-pair_offset * 0.35, pair_offset * 0.35, len(plot_vals))
            ax.scatter(
                np.full(len(plot_vals), x_pos) + jitter,
                plot_vals,
                color=color, edgecolors='black',
                alpha=0.55, s=20, zorder=3,
            )

            y_top_global = max(y_top_global, max(vals))

    # ── KW + Dunn brackets — run per side, stagger bracket height ────────
    bracket_level = 0
    step  = y_top_global * 0.09
    gap   = y_top_global * 0.02

    for side in sides:
        color = side_colors[side]
        groups_vals = []
        groups_xpos = []

        for tp_idx, folder in enumerate(folders):
            x_center = 1 + tp_idx * group_spacing
            x_pos    = x_center + side_offsets[side]
            vals     = [v for v in intra_phase_dict.get(side, {}).get(folder, [])
                        if not np.isnan(v)]
            groups_vals.append(vals)
            groups_xpos.append(x_pos)

        clean_vals = [np.array(d) for d in groups_vals if len(d) >= 3]
        clean_xpos = [xp for d, xp in zip(groups_vals, groups_xpos) if len(d) >= 3]

        if len(clean_vals) < 2:
            continue

        # KW annotation in xlabel area — print to console instead to avoid clutter
        try:
            from scipy.stats import kruskal as _kruskal
            H_kw, p_kw = _kruskal(*clean_vals)
            print(f"  [KW {side}]  H={H_kw:.2f}  p={p_kw:.4f}")
        except Exception:
            pass

        try:
            dunn   = sp.posthoc_dunn(clean_vals, p_adjust='bonferroni')
            n_grps = len(clean_vals)
            for i in range(n_grps):
                for j in range(i + 1, n_grps):
                    try:
                        p = float(dunn.iloc[i, j])
                    except Exception:
                        continue
                    stars = next((s for t, s in sig_map.items() if p <= float(t)), None)
                    if stars is None:
                        continue
                    x1, x2 = clean_xpos[i], clean_xpos[j]
                    y_br   = y_top_global + step * (bracket_level + 1)
                    ax.plot(
                        [x1, x1, x2, x2],
                        [y_br - gap, y_br, y_br, y_br - gap],
                        color=color, linewidth=1.2,
                    )
                    ax.text(
                        (x1 + x2) / 2, y_br + gap * 0.5,
                        stars, ha='center', va='bottom', fontsize=11, color=color,
                    )
                    bracket_level += 1
        except Exception:
            pass

    # axes formatting
    ax.set_xticks(all_x_centers)
    ax.set_xticklabels(folder_labels, rotation=30, ha='right', fontsize=11)
    ax.set_ylabel("Intra-Phase (°)", fontsize=12)
    ax.set_ylim(bottom=0, top=y_top_global + step * (bracket_level + 2))
    ax.tick_params(axis='y', labelsize=10)
    for sp in ax.spines.values():
        sp.set_linewidth(1.5)

    # legend
    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor=side_colors[s], alpha=0.65, edgecolor='black', label=side_labels[s])
        for s in sides
    ]
    ax.legend(handles=legend_handles, fontsize=11, framealpha=0.8, loc='upper right')

    plt.tight_layout()

    # save 
    out_svg = os.path.join(output_dir, f"intra_phase_boxplot_{pop_type}.svg")
    out_png = os.path.join(output_dir, f"intra_phase_boxplot_{pop_type}.png")

    output_path = (
    out_svg if save_as_svg == 1 else out_png
    )

    save_figure(
        fig,
        output_path,
        svg=(save_as_svg == 1)
    )


    plt.close(fig)
 


def compute_inter_phase(
    left_file_1,
    right_file_1,
    pop_type,
    y_line_phase,
    min_dist
):

    dt_ms = POP_SCHEMAS[pop_type]["time_resolution"]

    left_data = load_analysis_trace(left_file_1, dt_ms)
    right_data = load_analysis_trace(right_file_1, dt_ms)

    phases = calculate_cycle_phases(
        left_data,
        right_data,
        dt_ms=dt_ms,
        min_peak_distance_ms=min_dist * dt_ms,
        min_peak_height=y_line_phase
    )

    if len(phases) == 0:
        return np.nan

    mean_phase = np.angle(
        np.mean(np.exp(1j * np.deg2rad(phases)))
    )

    return float(np.rad2deg(mean_phase))



def validate_unique_seeds(trial_ids, folder):

    seeds = [
        Path(trial_id).parts[0].split("_")[0]
        for trial_id in trial_ids
    ]

    counts = Counter(seeds)

    duplicates = {
        seed: count
        for seed, count in counts.items()
        if count > 1
    }

    if duplicates:
        raise ValueError(
            f"Duplicate simulation seeds in {folder}: {duplicates}"
        )

    

def find_population_files(
    folder_containing_data,
    folder,
    pop_type,
    side
):

    root = Path(folder_containing_data) / folder
    suffixes = POP_SCHEMAS[pop_type]["files"]

    results = []

    for first_file in sorted(
        root.rglob(f"{side}{suffixes[0]}")
    ):

        trial_directory = first_file.parent

        files = [
            trial_directory / f"{side}{suffix}"
            for suffix in suffixes
        ]

        if not all(file.is_file() for file in files):
            print(f"[WARNING] Incomplete trial: {trial_directory}")
            continue

        trial_id = str(trial_directory.relative_to(root))

        results.append(
            ([str(file) for file in files], trial_id)
        )

    validate_unique_seeds(
    [trial_id for _, trial_id in results],
    folder)

    return results




def find_inter_phase_file_pairs(
    folder_containing_data,
    folder,
    pop_type
):

    root = Path(folder_containing_data) / folder
    suffix = POP_SCHEMAS[pop_type]["files"][0]

    results = []

    for left_file in sorted(
        root.rglob(f"LEFT{suffix}")
    ):

        right_file = (
            left_file.parent / f"RIGHT{suffix}"
        )

        if not right_file.is_file():
            print(f"[WARNING] Missing right trace: {left_file}")
            continue

        trial_id = str(
            left_file.parent.relative_to(root)
        )

        results.append(
            (str(left_file), str(right_file), trial_id)
        )

    validate_unique_seeds(
    [trial_id for _, _, trial_id in results],
    folder)

    return results



def seed_id(trial_id):

    return Path(trial_id).parts[0].split("_")[0]


def filter_metric(values):

    values = np.asarray(values, dtype=float)

    valid = np.isfinite(values)
    included = valid.copy()

    if valid.any():

        finite = values[valid]

        included[valid] = (
            np.abs(finite - finite.mean())
            <= 3 * finite.std()
        )

    return (
        np.where(included, values, np.nan),
        valid,
        included
    )


def remove_outliers(trial_type, data_array, stats_dir):

    df = pd.DataFrame(
        data_array,
        columns=METRIC_COLUMN_LABELS + ["Trial"]
    )

    seeds = df["Trial"].map(seed_id)

    if seeds.duplicated().any():
        raise ValueError(
            f"Duplicate simulation seeds: {trial_type}"
        )

    raw = df[METRIC_COLUMN_LABELS].astype(float)
    filtered = raw.copy()

    audit = df[["Trial"]].copy()
    audit["Seed"] = seeds

    rows = []

    for metric in METRIC_COLUMN_LABELS[:10]:

        clean, valid, included = filter_metric(raw[metric])

        filtered[metric] = clean

        audit[metric] = raw[metric]

        audit[f"{metric} Included"] = included

        audit[f"{metric} Exclusion_reason"] = np.where(
            ~valid,
            "Undefined",
            np.where(included, "", "3-SD outlier")
        )

        finite = raw[metric].to_numpy()[valid]
        retained = clean[included]

        normality = (
            shapiro(finite).pvalue
            if len(finite) >= 3 and np.ptp(finite) > 0
            else np.nan
        )

        rows.append([
            trial_type,
            metric,
            len(raw),
            int(valid.sum()),
            int((valid & ~included).sum()),
            int(included.sum()),
            retained.mean() if len(retained) else np.nan,
            retained.std() if len(retained) else np.nan,
            normality
        ])

    # Save individual trial inclusion information.
    audit.to_csv(
        os.path.join(
            stats_dir,
            f"{trial_type}_trial_metrics.csv"
        ),
        index=False
    )

    # Save metric-specific summary statistics.
    header = [
        "Condition",
        "Metric",
        "Total_n",
        "Valid_n",
        "Outliers_n",
        "Included_n",
        "Mean",
        "SD",
        "Shapiro_p"
    ]

    path = os.path.join(
        stats_dir,
        "metrics_stats_across_timepoints.csv"
    )

    previous = []

    if os.path.isfile(path):

        with open(path, newline="") as file:

            reader = csv.reader(file)

            if next(reader, None) == header:

                previous = [
                    row for row in reader
                    if row and row[0] != trial_type
                ]

    with open(path, "w", newline="") as file:

        writer = csv.writer(file)

        writer.writerow(header)
        writer.writerows(previous + rows)

    filtered.index = pd.Index(
        seeds,
        name="Seed"
    )

    print(
        f"[QC] {trial_type}: {len(filtered)} trials; "
        f"included n per metric: "
        f"{filtered[METRIC_COLUMN_LABELS[:10]].count().to_dict()}"
    )

    return filtered


# statistics



def kruskal_dunn(groups, labels):

    eligible = [
        i for i, group in enumerate(groups)
        if len(group) >= 3
    ]

    result = pd.DataFrame(
        np.nan,
        index=labels,
        columns=labels
    )

    if len(eligible) < 2:
        return np.nan, np.nan, result

    clean = [groups[i] for i in eligible]

    if np.ptp(np.concatenate(clean)) == 0:

        result.iloc[eligible, eligible] = 1.0

        return 0.0, 1.0, result

    H, p = kruskal(*clean)

    dunn = sp.posthoc_dunn(
        clean,
        p_adjust="bonferroni"
    )

    result.iloc[eligible, eligible] = dunn.to_numpy()

    return H, p, result


def paired_wilcoxon(first, second):

    pairs = pd.concat(
        [first, second],
        axis=1
    ).dropna()

    if len(pairs) < 3:
        return len(pairs), np.nan

    differences = pairs.iloc[:, 0] - pairs.iloc[:, 1]

    if (differences == 0).all():
        return len(pairs), 1.0

    return len(pairs), float(
        wilcoxon(differences).pvalue
    )



def run_statistics(
    extracted_values_dict,
    folders,
    stats_dir,
    side
):

    all_results = {}
    healthy_comparison_results = []
    kruskal_results = {}

    folder_labels = [
        f.split("/")[-1]
        .replace("_", " ")
        .replace("P0", "Healthy")
        for f in folders
    ]

    counts = []

    for metric in METRIC_COLUMN_LABELS[:10]:

        series = [
            extracted_values_dict[f][metric]
            for f in folders
        ]

        groups = [
            col.dropna().to_numpy()
            for col in series
        ]

        counts.append(
            [metric] + [len(group) for group in groups]
        )

        # Two-condition comparison.
        if len(groups) == 2 and compare_to_healthy == 1:

            n, p = paired_wilcoxon(*series)

            healthy_comparison_results.append(
                [metric, n, p]
            )

            matrix = pd.DataFrame(
                np.nan,
                index=folder_labels,
                columns=folder_labels
            )

            matrix.iloc[0, 1] = p
            matrix.iloc[1, 0] = p

            all_results[metric] = matrix

        # Multiple-condition comparison.
        elif len(groups) > 2:

            H, p, matrix = kruskal_dunn(
                groups,
                folder_labels
            )

            kruskal_results[metric] = {
                "H": H,
                "p": p
            }

            all_results[metric] = matrix

    path = os.path.join(
        stats_dir,
        f"statistical_comparison_{side}_{compare_trials}.csv"
    )

    with open(path, "w", newline="") as file:

        writer = csv.writer(file)

        # Sample sizes for each metric.
        writer.writerow(["Metric"] + folder_labels)
        writer.writerows(counts)
        writer.writerow([])

        if healthy_comparison_results:

            writer.writerow([
                "Metric",
                "Paired n",
                "Wilcoxon p-value"
            ])

            writer.writerows(
                healthy_comparison_results
            )

        else:

            writer.writerow(["Kruskal-Wallis results"])

            writer.writerow([
                "Metric",
                "H-statistic",
                "p-value"
            ])

            for metric, test in kruskal_results.items():

                writer.writerow([
                    metric,
                    test["H"],
                    test["p"]
                ])

            for metric, matrix in all_results.items():

                writer.writerow([])

                writer.writerow([
                    f"Dunn's test results for {metric}"
                ])

                writer.writerow(
                    [""] + list(matrix.columns)
                )

                for label, row in matrix.iterrows():

                    writer.writerow(
                        [label] + row.tolist()
                    )

    return (
        all_results,
        [row[2] for row in healthy_comparison_results],
        kruskal_results
    )


def run_statistics_inter_phase(extracted_values_inter, folders, stats_dir, pop_type):

    series = [
        extracted_values_inter[f]
        for f in folders
    ]

    groups = [
        col.dropna().to_numpy()
        for col in series
    ]

    folder_labels = [
        f.split("/")[-1]
        .replace("_", " ")
        .replace("P0", "Healthy")
        for f in folders
    ]

    result = None
    kw_H = np.nan
    kw_p = np.nan
    paired_n = None

    if len(groups) == 2 and compare_to_healthy == 1:

        paired_n, result = paired_wilcoxon(*series)

    elif len(groups) > 2:

        kw_H, kw_p, result = kruskal_dunn(
            groups,
            folder_labels
        )

    csv_path = os.path.join(stats_dir, f"statistical_comparison_inter_phase_{pop_type}.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Condition", "Included n"])

        writer.writerows(zip(folder_labels, map(len, groups)))  
        writer.writerow([])

        writer.writerow(["Kruskal-Wallis (Inter-Phase)"])
        writer.writerow(["H-statistic", "p-value"])
        writer.writerow([
            f"{kw_H:.4f}" if not np.isnan(kw_H) else "NaN",
            f"{kw_p:.4e}" if not np.isnan(kw_p) else "NaN",
        ])
        writer.writerow([])
        if isinstance(result, pd.DataFrame):
            writer.writerow(["Inter-Phase Dunn posthoc (Bonferroni)"])
            writer.writerow([""] + list(result.columns))
            for idx, row in result.iterrows():
                writer.writerow([idx] + row.map(lambda x: f"{x:.2e}").tolist())
        elif result is not None:
            writer.writerow(["Wilcoxon paired n", paired_n])
            writer.writerow(["Wilcoxon p-value", f"{result:.2e}"])

    return result, kw_H, kw_p




# helper functions for annotating significance on the plots 
def annotate_significance(ax, cv_data_flx, cv_data_ext, xtick_positions, metric_indices,
                          significance_results, significance_levels, pairs_to_compare,
                          metric_ymax, folders):
    if metric_indices is None or len(metric_indices) < 2:
        return
    if significance_results is None or len(folders) < 2:
        return
    try:
        metric_flx = METRIC_COLUMN_LABELS[metric_indices[0]]
        metric_ext = METRIC_COLUMN_LABELS[metric_indices[1]]
    except Exception:
        return
    if metric_flx not in significance_results or metric_ext not in significance_results:
        return

    all_values = [value
        for group in cv_data_flx + cv_data_ext
        for value in group
        if np.isfinite(value)]

    data_max = max(all_values, default=1.0)
    base_max = max(data_max, metric_ymax)

    buffer = 0.15 * base_max
    global_y_max = base_max + buffer

    ax.set_ylim(0, global_y_max + buffer)

    for (i, j) in pairs_to_compare:
        try:
            p_flx = float(significance_results[metric_flx].iloc[i, j])
            p_ext = float(significance_results[metric_ext].iloc[i, j])
        except Exception:
            continue

        sig_flx = next((s for t, s in significance_levels.items() if p_flx <= float(t)),
                       f"{p_flx:.3f}")
        
        if np.isfinite(p_flx):
            x1, x2 = xtick_positions[i * 2], xtick_positions[j * 2]
            ax.plot([x1, x1, x2, x2],
                    [global_y_max, global_y_max + 0.025, global_y_max + 0.025, global_y_max],
                    color='black')
            ax.vlines(x1, global_y_max - (global_y_max * .025), global_y_max, color='blue',   linewidth=2)
            ax.vlines(x2, global_y_max - (global_y_max * .025), global_y_max, color='blue',   linewidth=2)
            ax.text(x2, global_y_max + 0.1, sig_flx, ha='center', va='bottom', color='blue')

        sig_ext = next((s for t, s in significance_levels.items() if p_ext <= float(t)),
                       f"{p_ext:.3f}")

        if np.isfinite(p_ext):
            x1, x2 = xtick_positions[i * 2 + 1], xtick_positions[j * 2 + 1]
            ax.plot([x1, x1, x2, x2],
                    [global_y_max, global_y_max + 0.025, global_y_max + 0.025, global_y_max],
                    color='black')
            ax.vlines(x1, global_y_max - (global_y_max * .025), global_y_max, color='orange', linewidth=2)
            ax.vlines(x2, global_y_max - (global_y_max * .025), global_y_max, color='orange', linewidth=2)
            ax.text(x2, global_y_max + 0.1, sig_ext, ha='center', va='bottom', color='orange')


def annotate_inter_phase_significance(ax, cv_data, xtick_positions,
                                      significance_result, significance_levels,
                                      pairs_to_compare, metric_ymax):
    y_max  = 190
    buffer = 0.2 * y_max
    y_max += buffer
    ax.set_ylim([0, y_max + buffer])

    for (i, j) in pairs_to_compare:
        if isinstance(significance_result, float):
            p_value = significance_result
        elif isinstance(significance_result, pd.DataFrame):
            p_value = float(significance_result.iloc[i, j])
        else:
            continue
        sig = next((s for t, s in significance_levels.items() if p_value <= float(t)),
                   f"{p_value:.3f}")
        if np.isfinite(p_value):
            x1, x2 = xtick_positions[i], xtick_positions[j]
            ax.vlines(x1, y_max - (y_max * .05), y_max, color='black', linewidth=2)
            ax.vlines(x2, y_max - (y_max * .05), y_max, color='black', linewidth=2)
            ax.plot([x1, x1, x2, x2], [y_max, y_max + 0.05, y_max + 0.05, y_max], color='black')
            ax.text(x2, y_max + 0.05, sig, ha='center', va='bottom', color='black')


def annotate_significance_flx_ext(
    ax,
    cv_data_flx,
    cv_data_ext,
    xtick_positions,
    metric_indices,
    significance_results,
    significance_levels,
    metric_ymax,
    folders
):

    metric_names = {
        (0, 1): "Max Firing Rate",
        (2, 3): "On-Cycle Firing Rate",
        (4, 5): "Off-Cycle Firing Rate",
        (6, 7): "Frequency",
        (8, 9): "Burst Duration"
    }

    metric_name = metric_names.get(tuple(metric_indices))

    if metric_name is None or not significance_results:
        return

    group_values = [
        value
        for group in cv_data_flx + cv_data_ext
        for value in group
        if np.isfinite(value)
    ]

    data_max = max(group_values, default=1.0)
    base_max = max(data_max, metric_ymax)

    bracket_y = base_max * 1.10
    bracket_height = base_max * 0.025

    ax.set_ylim(0, base_max * 1.30)

    for i, folder in enumerate(folders):

        p = significance_results.get(
            folder, {}
        ).get(metric_name, np.nan)

        if not np.isfinite(p):
            continue

        label = next(
            (
                symbol
                for threshold, symbol in significance_levels.items()
                if p <= float(threshold)
            ),
            "ns"
        )

        x1 = xtick_positions[i * 2]
        x2 = xtick_positions[i * 2 + 1]

        ax.plot(
            [x1, x1, x2, x2],
            [
                bracket_y,
                bracket_y + bracket_height,
                bracket_y + bracket_height,
                bracket_y
            ],
            color="black"
        )

        ax.text(
            (x1 + x2) / 2,
            bracket_y + bracket_height,
            label,
            ha="center",
            va="bottom"
        )



def plot_metric(ax, title, ylabel, metric_ymax, metric_indices, folders, extracted_values_dict,
                scatter_color, group_spacing, pair_offset, significance_results,
                significance_levels, pairs_to_compare, annotation_type):

    cv_data_flx     = []
    cv_data_ext     = []
    xticks_combined = []

    for folder in folders:
        raw_flx = [
            t[metric_indices[0]] for t in extracted_values_dict[folder].to_numpy()
            if not np.isnan(t[metric_indices[0]])
        ]
        raw_ext = [
            t[metric_indices[1]] for t in extracted_values_dict[folder].to_numpy()
            if not np.isnan(t[metric_indices[1]])
        ]

        folder_flx_data = raw_flx
        folder_ext_data = raw_ext

        cv_data_flx.append(folder_flx_data)
        cv_data_ext.append(folder_ext_data)

        test_type   = folder.split('/')[0]
        folder_name = folder.split('/')[-1].replace("_", " ")
        xtick_label = folder_name.replace("D1", "").replace("D2", "").strip()
        for substring, mapped_label in sorted(label_mapping.items(), key=lambda x: -len(x[0])):
            if substring in test_type:
                xtick_label += mapped_label
                break
        xticks_combined.append(xtick_label)

    xticks_combined = [label.replace("P0", "Healthy") for label in xticks_combined]

    cv_data         = []
    xtick_positions = []
    xtick_centers   = []
    x_pos           = 1
    for flx, ext in zip(cv_data_flx, cv_data_ext):
        cv_data.extend([flx, ext])
        xtick_positions.extend([x_pos - pair_offset, x_pos + pair_offset])
        xtick_centers.append(x_pos)
        x_pos += group_spacing

    # ── Boxplot ──────────────────────────────────────────────────────────
    ax.boxplot(
        cv_data,
        positions=np.array(xtick_positions),
        widths=pair_offset * 1.2,
        patch_artist=True,
        boxprops=dict(facecolor='gray'),
        medianprops=dict(color='black'),
    )
    for i, (data, pos) in enumerate(zip(cv_data, xtick_positions)):
        if len(data) == 0:
            continue
        color = scatter_color[i % 2]
        ax.scatter(
            np.ones_like(data) * pos,
            data,
            color=color,
            alpha=0.7,
            edgecolors='black',
            zorder=3,
        )

    # axes formatting 
    ax.set_title(title, fontsize=title_fontsize)
    ax.set_ylabel(ylabel, fontsize=axis_label_fontsize)
    
    flx_ext_labels = []
    for label in xticks_combined:
        flx_ext_labels.extend([f"{label} (Flx)", f"{label} (Ext)"])
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(flx_ext_labels, rotation=45, ha='right', fontsize=axis_label_fontsize)

    all_vals = [v for group in cv_data for v in group if not np.isnan(v)]
    ax.set_ylim(bottom=0, top=max(all_vals) * 1.2 if all_vals else 1)

    for axis in ['top', 'bottom', 'left', 'right']:
        ax.spines[axis].set_linewidth(axis_line_thickness)

    # significance annotations 
    if (annotation_type == 'timepoint' and len(folders) > 2) or \
       (annotation_type == 'timepoint' and compare_to_healthy == 1):
        annotate_significance(ax, cv_data_flx, cv_data_ext, xtick_positions, metric_indices,
                              significance_results, significance_levels, pairs_to_compare,
                              metric_ymax, folders)
    
    elif annotation_type == "flx_ext":

        annotate_significance_flx_ext(
            ax,
            cv_data_flx,
            cv_data_ext,
            xtick_positions,
            metric_indices,
            significance_results,
            significance_levels,
            metric_ymax,
            folders
        )


def plot_inter_phase_metric(ax, title, ylabel, metric_ymax, folders,
                             extracted_values_inter, scatter_color, group_spacing,
                             inter_phase_significance, significance_levels,
                             pairs_to_compare, annotation_type, pop_type):
    cv_data         = []
    xtick_positions = []
    xtick_labels    = []
    x_pos           = 1

    schema    = POP_SCHEMAS.get(pop_type, {})
    pop_file1 = os.path.splitext(schema.get("files", ["pop1"])[0])[0].lstrip('_').upper()

    for folder in folders:
        folder_data = [v for v in extracted_values_inter.get(folder, []) if not np.isnan(v)]
        cv_data.append(folder_data)
        xtick_positions.append(x_pos)
        label = folder.split('/')[-1].replace("_", " ").replace("D1", "").replace("D2", "").strip()
        xtick_labels.append(label.replace("P0", "Healthy"))
        x_pos += group_spacing

    ax.boxplot(cv_data, positions=np.array(xtick_positions), patch_artist=True,
               boxprops=dict(facecolor='gray'), medianprops=dict(color='black'))
    for data, pos in zip(cv_data, xtick_positions):
        ax.scatter(np.ones(len(data)) * pos, data,
                   color=scatter_color[2], alpha=0.35, edgecolors='black', zorder=3)

    schema_files = schema.get("files", ["pop1", "pop2"])
    stem1        = os.path.splitext(schema_files[0])[0].lstrip('_').upper()
    ax.set_title(f"Interhemicord Phase", fontsize=24)
    ax.set_ylabel("Inter-Phase (°)", fontsize=17)
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(xtick_labels, rotation=45, ha='right', fontsize=18)
    ax.tick_params(axis='y', labelsize=18)

    all_vals = [v for group in cv_data for v in group if not np.isnan(v)]
    ax.set_ylim(bottom=0, top=max(all_vals) * 1.2 if all_vals else 1)

    for axis in ['top', 'bottom', 'left', 'right']:
        ax.spines[axis].set_linewidth(axis_line_thickness)

    if inter_phase_significance is not None and (
        (annotation_type == 'timepoint' and len(folders) > 2) or
        (annotation_type == 'timepoint' and compare_to_healthy == 1)
    ):
        annotate_inter_phase_significance(
            ax, cv_data, xtick_positions,
            inter_phase_significance, significance_levels,
            pairs_to_compare, metric_ymax,
        )
    
def summarize_metrics(
    extracted_values_dict,
    folders,
    side,
    stats_dir
):

    summary_rows = []

    for folder in folders:

        label = (
            folder.split("/")[-1]
            .replace("_", " ")
            .replace("P0", "Healthy")
        )

        data = extracted_values_dict[side][folder]

        for metric in METRIC_COLUMN_LABELS[:10]:

            values = data[metric].dropna()

            summary_rows.append([
                label,
                metric,
                len(values),
                values.mean(),
                values.std(ddof=0)
            ])

    pd.DataFrame(
        summary_rows,
        columns=[
            "Condition",
            "Metric",
            "n",
            "Mean",
            "SD"
        ]
    ).to_csv(
        os.path.join(
            stats_dir,
            f"summary_stats_{side}.csv"
        ),
        index=False
    )

def save_figure(fig, output_path, svg=False):

    if svg:

        fig.savefig(
            output_path,
            format="svg",
            bbox_inches="tight",
            transparent=True
        )

    else:

        fig.savefig(
            output_path,
            dpi=300,
            bbox_inches="tight"
        )

    plt.close(fig)

    print(f"Saved {output_path}")



def plot_single_metric(folders, extracted_values_dict, side, metric_index, metric_name,
                       ylabel, ymax, output_dir, pop_type):
    fig, ax    = plt.subplots(figsize=(10, 6))
    data, labels = [], []
    for folder in folders:
        values = [row[metric_index] for row in extracted_values_dict[folder].to_numpy()
                  if not np.isnan(row[metric_index])]
        
        data.append(values)
        labels.append(folder.split("/")[-1].replace("_", " ").replace("P0", "Healthy"))

    ax.boxplot(data, patch_artist=True, boxprops=dict(facecolor="lightgray"))
    for i, vals in enumerate(data):
        ax.scatter(np.ones(len(vals)) * (i + 1), vals, color="black", alpha=0.45, zorder=3)
    ax.set_title(f"{side} – {metric_name}", fontsize=18)
    ax.set_ylabel(ylabel, fontsize=25)
    ax.set_xticklabels(labels, rotation=45, ha="right")
    all_vals = [v for group in data for v in group if not np.isnan(v)]
    ax.set_ylim(bottom=0, top=max(all_vals) * 1.2 if all_vals else 1)
    for spine in ax.spines.values():
        spine.set_linewidth(2)
    plt.tight_layout()
    out_path = os.path.join(output_dir, f"{pop_type}_{side}_{metric_name.replace(' ', '_')}.png")
    save_figure(fig, out_path)


def plot_single_inter_phase(folders, extracted_values_inter, output_dir, pop_type,
                             inter_phase_significance, stats_dir):
    fig, ax             = plt.subplots(figsize=(10, 6))
    significance_levels = {'0.001': '***', '0.01': '**', '0.05': '*'}
    pairs_to_compare    = [(0, i) for i in range(1, len(folders))]
    plot_inter_phase_metric(
        ax=ax, title="", ylabel="Inter-Phase (°)", metric_ymax=200, folders=folders,
        extracted_values_inter=extracted_values_inter,
        scatter_color=['blue', 'orange', 'black'], group_spacing=1.7,
        inter_phase_significance=inter_phase_significance,
        significance_levels=significance_levels,
        pairs_to_compare=pairs_to_compare, annotation_type='timepoint', pop_type=pop_type,
    )
    plt.tight_layout()

    out_path_png = os.path.join(output_dir, f"{pop_type}_inter_phase.png")
    out_path_svg = os.path.join(output_dir, f"{pop_type}_inter_phase.svg")
    
    output_path = (out_path_svg if save_as_svg == 1 else out_path_png)
            
    save_figure(fig,
                    output_path,
                    svg=(save_as_svg == 1)
                )
        
    rows = []
    for folder in folders:
        label  = folder.split("/")[-1].replace("P0", "Healthy")
        values = extracted_values_inter.get(folder, [])
        for seed, v in values.dropna().items():
            rows.append([label, seed, v])
       
    csv_path = os.path.join(stats_dir, f"inter_phase_values_{pop_type}.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Condition", "Trial", "Inter_Phase_degrees"])
        writer.writerows(rows)
    print(f"  Saved inter-phase values → {csv_path}")


def sanity_check_single_trace(file_paths, pop_type):
    schema          = POP_SCHEMAS[pop_type]
    threshold       = schema["burst_threshold_raw"]
    time_resolution = schema["time_resolution"]
    for file_path in file_paths:
        data = pd.read_csv(file_path, header=None).to_numpy().flatten()
    time  = np.arange(len(data)) * time_resolution
    above = data > threshold
    crossings = np.where(np.diff(above.astype(int)) != 0)[0]
    burst_regions, burst_midpoints = [], []
    if len(crossings) >= 2:
        if not above[crossings[0] + 1]:
            crossings = crossings[1:]
        for i in range(0, len(crossings) - 1, 2):
            start, end = crossings[i], crossings[i + 1]
            burst_regions.append((start, end))
            burst_midpoints.append((start + end) / 2)
    plt.figure(figsize=(14, 6))
    plt.plot(time, data, linewidth=1.25)
    plt.axhline(threshold, linestyle="--", color="red", linewidth=2, label="Threshold")
    for i, (start, end) in enumerate(burst_regions):
        plt.axvspan(start * time_resolution, end * time_resolution, alpha=0.25, color="green",
                    label="Burst Region" if i == 0 else "")
    for i, mid in enumerate(burst_midpoints):
        plt.scatter(mid * time_resolution, threshold, color="orange", s=50,
                    label="Burst Midpoint" if i == 0 else "")
    plt.title(f"Sanity Check — {pop_type}")
    plt.xlabel("Time (ms)")
    plt.ylabel("Frequency")
    plt.legend(loc="lower right")
    plt.tight_layout()
    plt.show()


def get_output_dirs(analysis_root, section):

    base = os.path.join(analysis_root, section)

    plots = os.path.join(base, "plots")
    stats = os.path.join(base, "stats")

    os.makedirs(plots, exist_ok=True)
    os.makedirs(stats, exist_ok=True)

    return plots, stats


# combined dispersion plot 
def plot_comparison_cv_with_dispersion(
    folders,
    extracted_values_dict,
    significance_results,
    output_dir,
    side,
    pop_type,
    wilcoxon_flx_ext,
    extracted_values_inter=None,
    inter_phase_significance=None
):

    scatter_color = ["blue", "orange", "black"]
    group_spacing = 1.7
    pair_offset = 0.3

    significance_levels = {
        "0.001": "***",
        "0.01": "**",
        "0.05": "*"
    }

    pairs_to_compare = [
        (0, i) for i in range(1, len(folders))
    ]

    metrics = [
        ("Avg Max Neuron Firing Rate", "Neuron Firing Rate", 150, [0, 1]),
        ("Avg On-Cycle Neuron Firing Rate", "Neuron Firing Rate", 150, [2, 3]),
        ("Avg Off-Cycle Neuron Firing Rate", "Neuron Firing Rate", 150, [4, 5]),
        ("Frequency", "Freq (Hz)", 3.5, [6, 7]),
        ("Burst Duration", "Time (ms)", 350, [8, 9]),
    ]

    figure_configs = [
        (1, significance_results, "timepoint"),
        (2, wilcoxon_flx_ext, "flx_ext")
    ]

    for figure_number, stats_results, annotation_type in figure_configs:

        fig, axes = plt.subplots(
            2, 3, figsize=(24, 18)
        )

        axes = axes.flatten()

        for i, (title, ylabel, ymax, indices) in enumerate(metrics):

            plot_metric(
                ax=axes[i],
                title=title,
                ylabel=ylabel,
                metric_ymax=ymax,
                metric_indices=indices,
                folders=folders,
                extracted_values_dict=extracted_values_dict,
                scatter_color=scatter_color,
                group_spacing=group_spacing,
                pair_offset=pair_offset,
                significance_results=stats_results,
                significance_levels=significance_levels,
                pairs_to_compare=pairs_to_compare,
                annotation_type=annotation_type
            )

        if extracted_values_inter is not None:

            plot_inter_phase_metric(
                ax=axes[5],
                title="",
                ylabel="",
                metric_ymax=200,
                folders=folders,
                extracted_values_inter=extracted_values_inter,
                scatter_color=scatter_color,
                group_spacing=group_spacing,
                inter_phase_significance=inter_phase_significance,
                significance_levels=significance_levels,
                pairs_to_compare=pairs_to_compare,
                annotation_type="timepoint",
                pop_type=pop_type
            )

        else:

            axes[5].set_visible(False)

        out_path = os.path.join(
            output_dir,
            f"{side}_combined_metrics_{figure_number}_{pop_type}.png"
        )

        fig.tight_layout()
        save_figure(fig, out_path)

        print(f"Saved {out_path}")



# collective figures
def _reformat_ax_compact(ax, title, ylabel, title_fs=24, label_fs=20, tick_fs=18, pad=4):
    ax.set_title(title, fontsize=title_fs, fontweight='normal', pad=pad)
    ax.set_ylabel(ylabel, fontsize=label_fs, fontweight='normal')
    ax.set_xlabel("")
    ax.tick_params(axis='both', labelsize=tick_fs, length=3, pad=2)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=tick_fs)
    for txt in ax.texts:
        txt.set_fontsize(tick_fs + 1)
    for sp in ax.spines.values():
        sp.set_linewidth(2)    
    

def plot_collective_figure_1(extracted_values_dict, folders, significance_results_per_side,
                              folder_containing_data, output_dir, pop_type, stats_dir,
                              extracted_values_inter=None, inter_phase_significance=None):
    scatter_color       = ['blue', 'orange', 'black']
    group_spacing       = 0.9
    pair_offset         = 0.2
    significance_levels = {'0.001': '***', '0.01': '**', '0.05': '*'}
    pairs_to_compare    = [(0, i) for i in range(1, len(folders))]

    fig = plt.figure(figsize=(24, 18))
    gs  = GridSpec(
        3, 2,
        height_ratios=[1, 1, 1],
        hspace=0.65,
        wspace=0.30,
        top=0.91,
        bottom=0.10,
        left=0.08,
        right=0.98,
    )
    # ── Column headers ──────────────────────────────────────────────────────
    # x positions are the horizontal midpoints of the two columns in figure coords.
    # With left=0.11, right=0.97, wspace=0.32 and two equal columns the midpoints
    # sit at roughly 0.305 and 0.735.
    for x_mid, label in [(0.305, "LEFT HEMICORD"), (0.735, "RIGHT HEMICORD")]:
        fig.text(
            x_mid, 0.915,           # just above gs top=0.88
            label,
            ha='center', va='bottom',
            fontsize=16, fontweight='bold',
            color='black',
        )

    per_side_metrics = [
        (0, "Avg Max Firing Rate", "Firing rate",   150, [0, 1]),
        (1, "Frequency",           "Freq (Hz)",     3.5, [6, 7]),
        (2, "Burst Duration",      "Duration (ms)", 350, [8, 9]),
    ]

    for row, metric_name, ylabel, metric_ymax, metric_indices in per_side_metrics:
        for col, side in enumerate(["LEFT", "RIGHT"]):
            ax               = fig.add_subplot(gs[row, col])
            analyzed_folders = list(extracted_values_dict[side].keys())
            sig_res          = significance_results_per_side.get(side, {})

            plot_metric(
                ax=ax, title=metric_name, ylabel=ylabel,
                metric_ymax=metric_ymax, metric_indices=metric_indices,
                folders=analyzed_folders,
                extracted_values_dict=extracted_values_dict[side],
                scatter_color=scatter_color,
                group_spacing=group_spacing, pair_offset=pair_offset,
                significance_results=sig_res, significance_levels=significance_levels,
                pairs_to_compare=pairs_to_compare, annotation_type='timepoint',
            )

            if metric_name == "Frequency":
                ax.yaxis.set_minor_locator(plt.MultipleLocator(0.5))

    
    out_path_png = os.path.join(output_dir, f"collective_figure_1_{pop_type}.png")
    out_path_svg = os.path.join(output_dir, f"collective_figure_1_{pop_type}.svg")

    output_path = (out_path_svg if save_as_svg == 1 else out_path_png)

    save_figure(
        fig,
        output_path,
        svg=(save_as_svg == 1)
    )


def plot_collective_figure_2(extracted_values_dict, folders, significance_results_per_side,
                              extracted_values_inter, inter_phase_significance,
                              output_dir, pop_type, stats_dir):
    """
    Inter-phase boxplot + colour-coded p-value table.
    """
    scatter_color       = ['blue', 'orange', 'black']
    group_spacing       = 0.9
    significance_levels = {'0.001': '***', '0.01': '**', '0.05': '*'}
    pairs_to_compare    = [(0, i) for i in range(1, len(folders))]

    schema = POP_SCHEMAS.get(pop_type, {})
    stem1  = os.path.splitext(schema.get("files", ["pop1"])[0])[0].lstrip('_').upper()

    folder_labels = [f.split('/')[-1].replace('_', ' ').replace("P0", "Healthy") for f in folders]

    pval_rows = []
    if isinstance(inter_phase_significance, float):
        p     = inter_phase_significance
        stars = next((s for t, s in significance_levels.items() if p <= float(t)), "ns")
        pval_rows.append((folder_labels[0], folder_labels[1], p, stars))
    elif isinstance(inter_phase_significance, pd.DataFrame):
        df = inter_phase_significance
        n  = len(df)
        for i in range(n):
            for j in range(i + 1, n):
                try:
                    p = float(df.iloc[i, j])
                except Exception:
                    p = np.nan
                stars = next((s for t, s in significance_levels.items()
                              if not np.isnan(p) and p <= float(t)), "ns")
                pval_rows.append((folder_labels[i], folder_labels[j], p, stars))

    n_pval_rows = max(len(pval_rows), 1)
    fig = plt.figure(figsize=(12, 7 + n_pval_rows * 0.35))

    if pval_rows:
        gs = GridSpec(2, 1, height_ratios=[3, max(1, n_pval_rows * 0.55)],
                      hspace=0.55, top=0.90, bottom=0.05, left=0.10, right=0.97)
        ax       = fig.add_subplot(gs[0, 0])
        ax_table = fig.add_subplot(gs[1, 0])
    else:
        gs = GridSpec(1, 1, top=0.88, bottom=0.20, left=0.10, right=0.97)
        ax       = fig.add_subplot(gs[0, 0])
        ax_table = None

    plot_inter_phase_metric(
        ax=ax, title="", ylabel="Phase Difference (°)", metric_ymax=200, folders=folders,
        extracted_values_inter=extracted_values_inter, scatter_color=scatter_color,
        group_spacing=group_spacing, inter_phase_significance=inter_phase_significance,
        significance_levels=significance_levels, pairs_to_compare=pairs_to_compare,
        annotation_type='timepoint', pop_type=pop_type,
    )


    _reformat_ax_compact(ax, f"Inter-Phase — Left {stem1} vs Right {stem1}", "Phase (°)",
                         title_fs=10, label_fs=9, tick_fs=8)

    if ax_table is not None and pval_rows:
        ax_table.axis('off')
        col_headers = ["Comparison", "p-value", "Significance"]
        table_data  = [
            [f"{r[0]}  vs  {r[1]}", f"{r[2]:.4f}" if not np.isnan(r[2]) else "NaN", r[3]]
            for r in pval_rows
        ]
        row_colours = [
            ['#d4edda'] * 3 if r[3] in ('***', '**', '*') else ['#f2f2f2'] * 3
            for r in pval_rows
        ]
        tbl = ax_table.table(
            cellText=table_data, colLabels=col_headers,
            cellColours=row_colours, colColours=['#c8c8c8'] * 3,
            cellLoc='center', loc='center',
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8)
        tbl.scale(1, 1.4)
        for col_idx in range(len(col_headers)):
            tbl[(0, col_idx)].set_text_props(fontweight='bold')
        ax_table.set_title("Inter-Phase Statistical Comparisons",
                           fontsize=9, fontweight='bold', pad=6)

    out_path_png = os.path.join(output_dir, f"collective_figure_2_{pop_type}.png")
    out_path_svg = os.path.join(output_dir, f"collective_figure_2_{pop_type}.svg")

    output_path = (out_path_svg if save_as_svg == 1 else out_path_png)
    
    save_figure(
            fig,
            output_path,
            svg=(save_as_svg == 1)
        )
    
def plot_collective_summary(extracted_values_dict, folders, significance_results_per_side,
                            extracted_values_inter, inter_phase_significance,
                            output_dir, pop_type, stats_dir):
    scatter_color       = ['blue', 'orange', 'black']
    group_spacing       = 0.9
    pair_offset         = 0.2
    significance_levels = {'0.001': '***', '0.01': '**', '0.05': '*'}
    pairs_to_compare    = [(0, i) for i in range(1, len(folders))]

    fig = plt.figure(figsize=(8.27, 11.69))
    gs  = fig.add_gridspec(
        5, 2, height_ratios=[1, 1, 1, 1, 1.1],
        hspace=0.70, wspace=0.38,
        top=0.93, bottom=0.05, left=0.11, right=0.97,
    )

    per_side_metrics = [
        (0, "Avg Max Firing Rate", "Firing rate",   150, [0, 1]),
        (1, "Frequency",           "Freq (Hz)",     3.5, [6, 7]),
        (2, "Burst Duration",      "Duration (ms)", 350, [8, 9]),
    ]

    for row, metric_name, ylabel, metric_ymax, metric_indices in per_side_metrics:
        for col, side in enumerate(["LEFT", "RIGHT"]):
            ax               = fig.add_subplot(gs[row, col])
            analyzed_folders = list(extracted_values_dict[side].keys())
            sig_res          = significance_results_per_side.get(side, {})
            if len(metric_indices) == 1:
                ax.set_visible(False)
                continue
            plot_metric(
                ax=ax, title=metric_name, ylabel=ylabel,
                metric_ymax=metric_ymax, metric_indices=metric_indices,
                folders=analyzed_folders,
                extracted_values_dict=extracted_values_dict[side],
                scatter_color=scatter_color,
                group_spacing=group_spacing, pair_offset=pair_offset,
                significance_results=sig_res, significance_levels=significance_levels,
                pairs_to_compare=pairs_to_compare, annotation_type='timepoint',
            )

            # Override frequency y-axis LAST so nothing else stomps on it
            # if metric_name == "Frequency":
            #     freq_ymin = 0.5
            #     freq_ymax = 4
            #     ax.set_ylim(freq_ymin, freq_ymax)
            #     ax.yaxis.set_minor_locator(plt.MultipleLocator(0.1))

            _reformat_ax_compact(ax, metric_name, ylabel)

    fig.text(0.305, 0.955, "LEFT HEMICORD",
            ha='center', va='bottom', fontsize=13, fontweight='bold')

    fig.text(0.735, 0.955, "RIGHT HEMICORD",
            ha='center', va='bottom', fontsize=13, fontweight='bold')

    fig.add_artist(plt.Line2D([0.535, 0.535], [0.10, 0.82],
                               transform=fig.transFigure, color='lightgray',
                               linewidth=0.6, linestyle='--'))

    out_path_png = os.path.join(output_dir, f"collective_summary_{pop_type}.png")
    out_path_svg = os.path.join(output_dir, f"collective_summmary_{pop_type}.svg")

    output_path = (out_path_svg if save_as_svg == 1 else out_path_png)
        
    save_figure(
                fig,
                output_path,
                svg=(save_as_svg == 1)
            )


# main pipeline runner 
if __name__ == "__main__":

    folder_containing_data = sys.argv[1]
    pop_type = sys.argv[2]
    folders = sys.argv[3:]

    compare_trials = "_vs_".join(
    str(Path(folder)).strip("/").replace("/", "__")
    for folder in folders)

    analysis_root = os.path.join(
        folder_containing_data,
        "ANALYSIS",
        compare_trials,
        pop_type)

    if pop_type not in POP_SCHEMAS:
        raise ValueError(f"Unknown pop_type '{pop_type}'. Options: {list(POP_SCHEMAS.keys())}")

    schema          = POP_SCHEMAS[pop_type]

    analysis_config = {
    "burst_threshold": schema["burst_threshold"],
    "min_peak_distance": schema["min_peak_distance"]}


   
    # data extractions (step 1) 
    extracted_values_dict = {}

    trial_files = {
    side: {
        folder: find_population_files(
            folder_containing_data,
            folder,
            pop_type,
            side
        )
        for folder in folders} for side in ("LEFT", "RIGHT")}

    _section("STEP 1 — DATA EXTRACTION")

    for side in ["LEFT", "RIGHT"]:
        extracted_values_dict[side] = {}
        _, stats_dir = get_output_dirs(analysis_root, side)

        for folder in folders:
            data_array  = []
            file_groups = trial_files[side][folder]

            print(f"[DEBUG] {side} {folder}: "
            f"{len(file_groups)} trials found")


            for file_list, trial_name in file_groups:

                data_row = analyze_output(
                    file_list[0],
                    file_list[1],
                    min_dist=analysis_config["min_peak_distance"],
                    peak_threshold=analysis_config["burst_threshold"]
                )

                if sanitycheck_parameters:
                    sanity_check_single_trace(file_list, pop_type)
                    break

                data_row = list(data_row)
                data_row.append(trial_name)
                data_array.append(data_row)

            trial_type = f"{Path(folder).name}_{side}"

            data_array = remove_outliers(
                trial_type,
                data_array,
                stats_dir
            )

            extracted_values_dict[side][folder] = data_array


    # Compact extraction summary
    _section("extraction summmary of simulation (mean ± SD per condition)")
    for side in ["LEFT", "RIGHT"]:
        _subsection(side)
        for folder in folders:
            label = folder.split('/')[-1].replace('P0', 'Healthy')
            _print_summary_table(label, extracted_values_dict[side][folder])


    # STEP 1b — INTER-PHASE EXTRACTION
    _section("interphase extraction of simulation (LEFT MNP1 vs RIGHT MNP1)")
    extracted_values_inter = {}
    inter_plots_dir, inter_stats_dir = get_output_dirs(analysis_root, "INTER_PHASE")

    for folder in folders:
        pairs      = find_inter_phase_file_pairs(folder_containing_data, folder, pop_type)
        inter_vals = {}

        for left_f, right_f, trial_name in pairs:

            try:

                ip = compute_inter_phase(
                    left_f,
                    right_f,
                    pop_type,
                    y_line_phase=analysis_config[
                        "burst_threshold"
                    ],
                    min_dist=analysis_config[
                        "min_peak_distance"
                    ]
                )

            except (OSError, ValueError) as e:

                print(
                    f"[INTER-PHASE ERROR] "
                    f"{trial_name}: {e}"
                )

                ip = np.nan

            inter_vals[seed_id(trial_name)] = ip

        series = pd.Series(
            inter_vals,
            dtype=float
        )

        clean, valid, included = filter_metric(series)

        extracted_values_inter[folder] = pd.Series(
            clean,
            index=series.index,
            dtype=float
        )

        pd.DataFrame({
            "Raw_phase": series,
            "Included": included,
            "Exclusion_reason": np.where(
                ~valid,
                "Undefined",
                np.where(
                    included,
                    "",
                    "3-SD outlier"
                )
            )
        }).to_csv(
            os.path.join(
                inter_stats_dir,
                f"{Path(folder).name}_inter_phase_audit.csv"
            ),
            index_label="Seed"
        )
        
    # Interhemicord phase summary
    print(
        f"\n{'Condition':<20} {'n':>4} "
        f"{'Mean (°)':>10} {'Circ. SD (°)':>14} {'R':>8}"
    )

    for folder in folders:

        label = Path(folder).name.replace("P0", "Healthy")

        vals = np.asarray(
            extracted_values_inter[folder],
            dtype=float
        )

        vals = vals[np.isfinite(vals)]

        mean_phase, circular_sd, resultant_length = circular_summary(vals)

        print(
            f"{label:<20} {len(vals):>4} "
            f"{mean_phase:>10.3f} "
            f"{circular_sd:>14.3f} "
            f"{resultant_length:>8.5f}"
        )


    _section("intra-phase extraction")
    intra_phase_dict = {
        "LEFT": {},
        "RIGHT": {}}

    for side in ["LEFT", "RIGHT"]:

        for folder in folders:

            file_groups = trial_files[side][folder]

            trial_mean_phases = []

            for file_list, trial_name in file_groups:

                _, mean_phase, _ = compute_intra_phase_per_cycle(
                    file_list[0],
                    file_list[1],
                    pop_type
                )

                if np.isfinite(mean_phase):
                    trial_mean_phases.append(mean_phase)

            intra_phase_dict[side][folder] = trial_mean_phases

            tp_label = (
                Path(folder).name.replace("P0", "Healthy")
            )

            mean_phase, circular_sd, resultant_length = circular_summary(trial_mean_phases)

            print(
                f"{side:<6} {tp_label:<15} "
                f"n={len(trial_mean_phases)} trials | "
                f"mean={mean_phase:.2f}° | "
                f"circular SD={circular_sd:.2f}° | "
                f"R={resultant_length:.5f}"
            )

    # statistics (plots + statistics)
    compare_trials                = "_vs_".join([f.split('/')[-1] for f in folders])
    significance_results_per_side = {}

    _section("running/computing statistics for simulations")

    inter_phase_significance, inter_phase_H, inter_phase_p_kw = run_statistics_inter_phase(
        extracted_values_inter, folders, inter_stats_dir, pop_type
    )

    # Inter-phase p-value table
    sig_map       = {'0.001': '***', '0.01': '**', '0.05': '*'}
    folder_labels = [f.split('/')[-1].replace('P0', 'Healthy') for f in folders]
    
    _subsection("Inter-phase p-values")
    # Print KW H if available (>2 groups)
    if not np.isnan(inter_phase_H):
        print(f"  Kruskal-Wallis:  H = {inter_phase_H:.4f},  p = {inter_phase_p_kw:.4e}")
        print()
    print(f"  {'Comparison':<40}  {'p-value':>10}  {'Sig':>5}")
    print(f"  {'-'*40}  {'-'*10}  {'-'*5}")
    
    if isinstance(inter_phase_significance, float):
        p     = inter_phase_significance
        stars = next((s for t, s in sig_map.items() if p <= float(t)), "ns")
        print(f"  {folder_labels[0]:<18} vs {folder_labels[1]:<18}  {p:>10.4f}  {stars:>5}")
    elif isinstance(inter_phase_significance, pd.DataFrame):
        df = inter_phase_significance
        n  = len(df)
        for i in range(n):
            for j in range(i + 1, n):
                try:
                    p = float(df.iloc[i, j])
                except Exception:
                    p = np.nan
                stars = next((s for t, s in sig_map.items()
                              if not np.isnan(p) and p <= float(t)), "ns")
                p_str = f"{p:.4f}" if not np.isnan(p) else "NaN"
                comp  = f"{folder_labels[i]:<18} vs {folder_labels[j]:<18}"
                print(f"  {comp}  {p_str:>10}  {stars:>5}")

    for side in ["LEFT", "RIGHT"]:
        analyzed_folders = list(extracted_values_dict[side].keys())
        if not analyzed_folders:
            continue

        plots_dir, stats_dir = get_output_dirs(analysis_root, side)

        significance_results, _, kruskal_results = run_statistics(   # ← unpack 3 values now
            extracted_values_dict[side], analyzed_folders, stats_dir=stats_dir, side=side
        )
        significance_results_per_side[side] = significance_results

        wilcoxon_flx_ext = run_statistics_wilcoxon_flx_ext(
            extracted_values_dict[side], analyzed_folders, stats_dir, side, compare_trials
        )

        metric_label_pairs = [
            ("Avg Max Neuron Firing Rate Flx", "Max FR Flx"),
            ("Avg Max Neuron Firing Rate Ext", "Max FR Ext"),
            ("Freq Flx",                       "Freq Flx"),
            ("Freq Ext",                       "Freq Ext"),
            ("Burst Duration Flx",             "Burst Dur Flx"),
            ("Burst Duration Ext",             "Burst Dur Ext"),
        ]


        _print_pvalue_table(
            side, analyzed_folders, significance_results, metric_label_pairs,
            kruskal_results=kruskal_results,
            wilcoxon_flx_ext=wilcoxon_flx_ext,
        )

        plot_comparison_cv_with_dispersion(
            analyzed_folders,
            extracted_values_dict[side],
            significance_results,
            output_dir=plots_dir,
            side=side,
            pop_type=pop_type,
            wilcoxon_flx_ext=wilcoxon_flx_ext,
            extracted_values_inter=(extracted_values_inter if side == "LEFT" else None),
            inter_phase_significance=(inter_phase_significance if side == "LEFT" else None))

        summarize_metrics(extracted_values_dict, analyzed_folders, side, stats_dir)

    # single metric (plots)
    _section("plotting single-metric plots")
    for side in ["LEFT", "RIGHT"]:
        analyzed_folders = list(extracted_values_dict[side].keys())
        if not analyzed_folders:
            continue

        plots_dir, _ = get_output_dirs(analysis_root, side)
        single_metrics = [
            (0, "Avg Max Neuron Firing Rate (Flexor)",   "Rate",      150),
            (1, "Avg Max Neuron Firing Rate (Extensor)",  "Rate",      150),
            (2, "Avg On-Cycle Firing Rate (Flexor)",      "Rate",      150),
            (3, "Avg On-Cycle Firing Rate (Extensor)",    "Rate",      150),
            (4, "Avg Off-Cycle Firing Rate (Flexor)",     "Rate",      150),
            (5, "Avg Off-Cycle Firing Rate (Extensor)",   "Rate",      150),
            (6, "Frequency (Flexor)",                     "Hz",        3.5),
            (7, "Frequency (Extensor)",                   "Hz",        3.5),
            (8, "Burst Duration (Flexor)",                "Time (ms)", 350),
            (9, "Burst Duration (Extensor)",              "Time (ms)", 350),
        ]
        for idx, name, ylabel, ymax in single_metrics:
            plot_single_metric(
                folders=analyzed_folders,
                extracted_values_dict=extracted_values_dict[side],
                side=side, metric_index=idx, metric_name=name,
                ylabel=ylabel, ymax=ymax,
                output_dir=plots_dir, pop_type=pop_type,
            )

    plot_single_inter_phase(
        folders=folders, extracted_values_inter=extracted_values_inter,
        output_dir=inter_plots_dir, pop_type=pop_type,
        inter_phase_significance=inter_phase_significance,
        stats_dir=inter_stats_dir,
    )

    #  collective plot (figures) 
    _section("plotting collective figures")
    _, stats_dir_left = get_output_dirs(
    analysis_root, "LEFT"
    )

    collective_plots = os.path.join(
        analysis_root,
        "COLLECTIVE_FIGURES"
    )

    os.makedirs(collective_plots, exist_ok=True)

    plot_collective_figure_1(
        extracted_values_dict=extracted_values_dict, folders=folders,
        significance_results_per_side=significance_results_per_side,
        folder_containing_data=folder_containing_data,
        output_dir=collective_plots, pop_type=pop_type, stats_dir=stats_dir_left,
        extracted_values_inter=extracted_values_inter,
        inter_phase_significance=inter_phase_significance,
    )

    plot_collective_figure_2(
        extracted_values_dict=extracted_values_dict, folders=folders,
        significance_results_per_side=significance_results_per_side,
        extracted_values_inter=extracted_values_inter,
        inter_phase_significance=inter_phase_significance,
        output_dir=inter_plots_dir, pop_type=pop_type, stats_dir=inter_stats_dir,
    )

    plot_collective_summary(
        extracted_values_dict=extracted_values_dict, folders=folders,
        significance_results_per_side=significance_results_per_side,
        extracted_values_inter=extracted_values_inter,
        inter_phase_significance=inter_phase_significance,
        output_dir=collective_plots, pop_type=pop_type, stats_dir=stats_dir_left,
    )

    plot_intra_phase_hemicord(
        intra_phase_dict=intra_phase_dict,
        folders=folders,
        output_dir=inter_plots_dir,
        pop_type=pop_type,
        stats_dir=inter_stats_dir,
    )

    _section("pipeline completed.")
    print(f"  Output root: {analysis_root}")