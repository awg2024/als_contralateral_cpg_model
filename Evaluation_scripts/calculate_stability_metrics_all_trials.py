#!/usr/bin/env python

import pandas as pd
import matplotlib.pyplot as plt
import sys
import numpy as np
import os
import glob
from scipy.signal import find_peaks
np.set_printoptions(legacy='1.25',suppress=True)

plt.rcParams.update({'font.size': 20})
time_resolution = 0.1
data_array = []  # To store rows of print_data_array_bd and print_data_array_phase for each file 



def analyze_output(
    input_1,
    input_2,
    pop_type,
    y_line_bd,
    y_line_phase,
    min_dist,
    num_motor_neurons
):

    try:

        flx = np.loadtxt(
            input_1, delimiter=",", dtype=float
        )

        ext = np.loadtxt(
            input_2, delimiter=",", dtype=float
        )

        max_fr_flx, max_fr_ext = calculate_avg_peak(
            flx,
            ext,
            y_line_phase,
            min_dist
        )

        (
            duration_flx,
            duration_ext,
            on_flx,
            off_flx,
            on_ext,
            off_ext,
            freq_flx,
            freq_ext,
            intra_phase
        ) = calculate_burst_duration_crossings(
            flx,
            ext,
            min_peak_height=y_line_phase,
            min_dist=min_dist
        )

        return (
            max_fr_flx,
            max_fr_ext,
            on_flx,
            off_flx,
            on_ext,
            off_ext,
            freq_flx,
            freq_ext,
            duration_flx,
            duration_ext,
            intra_phase
        )

    except (OSError, ValueError) as e:

        print(f"Skipping trial: {e}")

        return (np.nan,) * 11


    


def find_csv_files(folder):
    """
    Search for LEFT MNP CSV files within 'Figures' subfolders.
    Returns a list of tuples: (LEFT_mnp1, LEFT_mnp2, trial_subfolder)
    """

    # Find all LEFT MNP files recursively
    left_mnp1_files = glob.glob(os.path.join(folder, '**', 'Figures', 'LEFToutput_mnp1.csv'), recursive=True)
    left_mnp2_files = glob.glob(os.path.join(folder, '**', 'Figures', 'LEFToutput_mnp2.csv'), recursive=True)

    # Pair files by folder
    file_pairs = []
    for l1 in left_mnp1_files:
        folder_path = os.path.dirname(l1)
        trial_subfolder = os.path.relpath(folder_path, folder).split(os.sep)[0]  # first-level folder
        l2 = os.path.join(folder_path, 'LEFToutput_mnp2.csv')

        # Only include if both files exist
        if os.path.exists(l2):
            file_pairs.append((l1, l2, trial_subfolder))

    return file_pairs




def calculate_oscillation_frequency(
    trace,
    min_peak_height=0.4,
    min_dist=1000,
    dt_ms=0.1
):

    trace = np.asarray(trace, dtype=float)

    if trace.ndim != 1 or trace.size < 3:
        return np.nan

    if not np.isfinite(trace).all():
        return np.nan

    amplitude_range = np.ptp(trace)

    if amplitude_range == 0:
        return np.nan

    normalized_trace = (
        trace - trace.min()
    ) / amplitude_range

    peaks, _ = find_peaks(
        normalized_trace,
        height=min_peak_height,
        distance=min_dist,
        prominence=0.1
    )

    if len(peaks) < 2:
        return np.nan

    periods_ms = np.diff(peaks) * dt_ms

    return 1000.0 / np.mean(periods_ms)



def calculate_burst_duration_crossings(
    array1,
    array2,
    min_peak_height=0.4,
    min_dist=1000,
    dt_ms=0.1
):

    flx = np.asarray(array1, dtype=float)
    ext = np.asarray(array2, dtype=float)

    if flx.ndim != 1 or flx.shape != ext.shape:
        raise ValueError(
            "Population traces must be equal-length 1D arrays."
        )

    if not np.isfinite(flx).all() or not np.isfinite(ext).all():
        raise ValueError("Population traces contain non-finite values.")

    # Identify genuine transitions in population dominance.
    difference = flx - ext

    nonzero_indices = np.flatnonzero(difference != 0)

    sign_changes = (
        np.sign(difference[nonzero_indices[:-1]])
        != np.sign(difference[nonzero_indices[1:]])
    )

    crossings = (
        nonzero_indices[:-1][sign_changes]
        + nonzero_indices[1:][sign_changes]
        + 1
    ) // 2

    flx_intervals = []
    ext_intervals = []

    # Analyse complete intervals between successive crossings.
    for start, end in zip(crossings[:-1], crossings[1:]):

        duration = (end - start) * dt_ms

        mean_flx = np.mean(flx[start:end])
        mean_ext = np.mean(ext[start:end])

        if mean_flx > mean_ext:

            flx_intervals.append(
                (duration, mean_flx, mean_ext)
            )

        elif mean_ext > mean_flx:

            ext_intervals.append(
                (duration, mean_flx, mean_ext)
            )

    def summarize_intervals(intervals):

        if len(intervals) == 0:
            return np.nan, np.nan, np.nan

        durations, flx_rates, ext_rates = np.asarray(
            intervals
        ).T

        return (
            np.mean(durations),

            np.average(
                flx_rates,
                weights=durations
            ),

            np.average(
                ext_rates,
                weights=durations
            )
        )

    # Flexor-dominant intervals.
    (
        avg_duration_flx,
        avg_on_cycle_flx,
        avg_off_cycle_ext
    ) = summarize_intervals(flx_intervals)

    # Extensor-dominant intervals.
    (
        avg_duration_ext,
        avg_off_cycle_flx,
        avg_on_cycle_ext
    ) = summarize_intervals(ext_intervals)

    # Independent oscillation frequencies.
    avg_frequency_flx = calculate_oscillation_frequency(
        flx, min_peak_height, min_dist, dt_ms
    )

    avg_frequency_ext = calculate_oscillation_frequency(
        ext, min_peak_height, min_dist, dt_ms
    )

    # Intrahemicord phase.
    phases = calculate_cycle_phases(
        flx,
        ext,
        dt_ms=dt_ms,
        min_peak_distance_ms=min_dist * dt_ms,
        min_peak_height=min_peak_height
    )

    avg_phase = (
        np.rad2deg(
            np.angle(
                np.mean(np.exp(1j * np.deg2rad(phases)))
            )
        )
        if len(phases) > 0 else np.nan
    )

    return (
        avg_duration_flx,
        avg_duration_ext,
        avg_on_cycle_flx,
        avg_off_cycle_flx,
        avg_on_cycle_ext,
        avg_off_cycle_ext,
        avg_frequency_flx,
        avg_frequency_ext,
        avg_phase
    )



def calculate_cycle_phases(
    reference,
    comparison,
    dt_ms=0.1,
    min_peak_distance_ms=100.0,
    min_peak_height=0.4,
):

    reference = np.asarray(reference, dtype=float)
    comparison = np.asarray(comparison, dtype=float)

    if reference.ndim != 1 or reference.shape != comparison.shape:
        raise ValueError("Traces must be equal-length, one-dimensional arrays.")

    if not (
        np.isfinite(reference).all()
        and np.isfinite(comparison).all()
    ):
        raise ValueError("Traces contain non-finite values.")

    # A constant signal has no measurable oscillatory phase.
    if np.ptp(reference) == 0 or np.ptp(comparison) == 0:
        return np.array([])

    reference = (
        reference - reference.min()
    ) / np.ptp(reference)

    comparison = (
        comparison - comparison.min()
    ) / np.ptp(comparison)

    min_distance = max(
        1, round(min_peak_distance_ms / dt_ms)
    )

    reference_peaks, _ = find_peaks(
        reference,
        height=min_peak_height,
        distance=min_distance,
        prominence=0.1
    )

    comparison_peaks, _ = find_peaks(
        comparison,
        height=min_peak_height,
        distance=min_distance,
        prominence=0.1
    )

    phases = []

    for start, end in zip(
        reference_peaks[:-1],
        reference_peaks[1:]
    ):

        period = end - start

        pos = np.searchsorted(comparison_peaks, start)

        candidates = comparison_peaks[
            max(0, pos - 1):pos + 1
        ]

        if len(candidates) == 0:
            continue

        nearest = candidates[
            np.argmin(np.abs(candidates - start))
        ]

        offset = nearest - start

        # Exclude reference cycles without a nearby
        # comparison peak.
        if abs(offset) > period / 2 + 1:
            continue

        phase_deg = 360.0 * offset / period

        # Fold onto 0–180 degrees.
        phase_deg = abs(
            (phase_deg + 180.0) % 360.0 - 180.0
        )

        phases.append(phase_deg)

    return np.asarray(phases)




def calculate_peak_to_peak_phase(spike_bins1, spike_bins2, min_peak_height, min_dist):
    
    pop1_peaks, pop1_properties = find_peaks(spike_bins1, height=min_peak_height, distance=min_dist, prominence=0.1)
    pop2_peaks, pop2_properties = find_peaks(spike_bins2, height=min_peak_height, distance=min_dist, prominence=0.1)

    alternating_peaks1 = []
    alternating_peaks2 = []

    i, j = 0, 0
    last_pop = None

    while i < len(pop1_peaks) and j < len(pop2_peaks):
        if last_pop is None or last_pop == 2:
            if pop1_peaks[i] < pop2_peaks[j]:
                alternating_peaks1.append(pop1_peaks[i])
                last_pop = 1
                i += 1
            else:
                #alternating_peaks2.append(pop2_peaks[j])
                #last_pop = 2
                j += 1
        elif last_pop == 1 and (pop2_peaks[j] < pop1_peaks[i]):
            alternating_peaks2.append(pop2_peaks[j])
            last_pop = 2
            j += 1
        else:
            #alternating_peaks1.append(pop1_peaks[i])
            #last_pop = 1
            i += 1

    # Truncate to the shortest length
    min_length = min(len(alternating_peaks1), len(alternating_peaks2))
    alternating_peaks1 = alternating_peaks1[:min_length]
    alternating_peaks2 = alternating_peaks2[:min_length]

    # Calculate time differences
    time_diff = np.subtract(alternating_peaks2, alternating_peaks1)
    
    period1 = np.nanmean(np.diff(alternating_peaks1)) * time_resolution
    period2 = np.nanmean(np.diff(alternating_peaks2)) * time_resolution

    # Calculate frequency for period1 and period2
    freq1 = 1000 / period1
    freq2 = 1000 / period2

    # Calculate the standard deviation of periods
    std_period1 = np.std(np.diff(alternating_peaks1)) * time_resolution
    std_period2 = np.std(np.diff(alternating_peaks2)) * time_resolution

    # Coefficient of Variation (CV) for periods
    cv_freq1 = std_period1 / period1
    cv_freq2 = std_period2 / period2
    
    avg_period = (period1 + period2) / 2
    avg_freq = 1000 / avg_period

    phase = (avg_period - (time_diff * time_resolution)) / avg_period
    phase_in_deg = phase * 360
    phase_variance = np.var(phase_in_deg)
    coeff_phase_var = (np.std(phase_in_deg) / np.nanmean(phase_in_deg)) 
    avg_phase_in_deg = np.nanmean(phase * 360)
    
    # Normalize the phase to the range [0, 360)
    avg_phase_in_deg = (avg_phase_in_deg + 360) % 360

    return round(avg_phase_in_deg, 2), round(phase_variance, 2), round(coeff_phase_var, 2), freq1, freq2, alternating_peaks1, alternating_peaks2, cv_freq1, cv_freq2

def calculate_avg_peak(
    spike_bins1,
    spike_bins2,
    min_peak_height,
    min_dist
):

    def mean_peak_height(trace):

        trace = np.asarray(trace, dtype=float)

        if trace.size == 0 or not np.isfinite(trace).all():
            return np.nan

        peaks, _ = find_peaks(
            trace,
            height=np.max(trace) * min_peak_height,
            distance=min_dist,
            prominence=0.1
        )

        if len(peaks) == 0:
            return np.nan

        return np.mean(trace[peaks])

    return (
        mean_peak_height(spike_bins1),
        mean_peak_height(spike_bins2)
    )



def plot_cv_boxplots_with_points(data_array_np):
    """
    This function creates 4 subplots of box and whisker plots for the coefficient of variation (CV)
    of the specified variables and overlays individual data points on top.
    
    Subplot grouping:
    - Subplot 1: Frequency (freq_pop1, freq_pop2)
    - Subplot 2: Burst duration (burst_duration1, burst_duration2)
    - Subplot 3: Amplitude/Pop heights (pop1_heights, pop2_heights)
    - Subplot 4: Phase (phase_peak)
    
    :param data_array_np: Numpy array containing data for plotting.
                          Assumed format: [subfolder, burst_duration1, burst_duration2, cv_bd1, cv_bd2, cv_amp1, cv_amp2, avg_freq_peak, phase_peak, cv_phase]
    """
    # Extract the columns for plotting
   
    freq_pop1 = data_array_np[:, 7].astype(float)
    freq_pop2 = data_array_np[:, 8].astype(float)

    burst_duration1 = data_array_np[:, 9].astype(float)
    burst_duration2 = data_array_np[:, 10].astype(float)

    pop1_heights = data_array_np[:, 1].astype(float)
    pop2_heights = data_array_np[:, 2].astype(float)

    phase_peak = data_array_np[:, 11].astype(float)

    # Create a figure with 2x2 subplots
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))  # Adjust figure size as needed
    scatter_color = 'red'  # Color of the scatter points

    # Subplot 1: Frequency (freq_pop1, freq_pop2)
    data_for_plot_1 = [freq_pop1, freq_pop2]
    x_labels_1 = ['Freq Pop1', 'Freq Pop2']
    axs[0, 0].boxplot(data_for_plot_1, patch_artist=True, notch=False)
    for i, data in enumerate(data_for_plot_1):
        axs[0, 0].scatter(np.ones_like(data) * (i + 1), data, color=scatter_color, alpha=0.6, edgecolors='black', zorder=3)
    axs[0, 0].set_xticks(range(1, len(x_labels_1) + 1))
    axs[0, 0].set_xticklabels(x_labels_1, rotation=45, ha='right')

    axs[0, 0].set_ylabel('Frequency (Hz)')
    axs[0, 0].set_title('Oscillation frequency')



    # Subplot 2: Burst duration (burst_duration1, burst_duration2)
    data_for_plot_2 = [burst_duration1, burst_duration2]
    x_labels_2 = ['Burst Duration1', 'Burst Duration2']
    axs[0, 1].boxplot(data_for_plot_2, patch_artist=True, notch=False)
    for i, data in enumerate(data_for_plot_2):
        axs[0, 1].scatter(np.ones_like(data) * (i + 1), data, color=scatter_color, alpha=0.6, edgecolors='black', zorder=3)
    axs[0, 1].set_xticks(range(1, len(x_labels_2) + 1))
    axs[0, 1].set_xticklabels(x_labels_2, rotation=45, ha='right')
    
    axs[0, 1].set_ylabel('Burst duration (ms)')
    axs[0, 1].set_title('Burst duration')

    # Subplot 3: Amplitude/Pop heights (pop1_heights, pop2_heights)
    data_for_plot_3 = [pop1_heights, pop2_heights]
    x_labels_3 = ['Pop1 Heights', 'Pop2 Heights']
    axs[1, 0].boxplot(data_for_plot_3, patch_artist=True, notch=False)
    for i, data in enumerate(data_for_plot_3):
        axs[1, 0].scatter(np.ones_like(data) * (i + 1), data, color=scatter_color, alpha=0.6, edgecolors='black', zorder=3)
    axs[1, 0].set_xticks(range(1, len(x_labels_3) + 1))
    axs[1, 0].set_xticklabels(x_labels_3, rotation=45, ha='right')

    axs[1, 0].set_ylabel('Firing rate (Hz)')
    axs[1, 0].set_title('Mean peak firing rate')

    # Subplot 4: Phase (phase_peak)
    data_for_plot_4 = [phase_peak]
    x_labels_4 = ['Phase Peak']
    axs[1, 1].boxplot(data_for_plot_4, patch_artist=True, notch=False)
    axs[1, 1].scatter(np.ones_like(phase_peak), phase_peak, color=scatter_color, alpha=0.6, edgecolors='black', zorder=3)
    axs[1, 1].set_xticks(range(1, len(x_labels_4) + 1))
    axs[1, 1].set_xticklabels(x_labels_4, rotation=45, ha='right')

    axs[1, 1].set_ylabel('Phase (°)')
    axs[1, 1].set_title('Intrahemicord phase')

    # Adjust layout for better spacing
    plt.tight_layout()    

def main():

    folder_name = sys.argv[1]

    mnp_bd_y_line = 0.4
    mnp_phase_y_line = 0.4
    min_dist_phase_calc = 1000

    print("Running script...")   

    file_pairs = find_csv_files(folder_name)

    if not file_pairs:
        print("No matching csv files found.")
        return

    global data_array  # To store the entire dataset
    
    # Loop through each file pair (output_mnp1.csv, output_mnp2.csv)
    for mnp1_input, mnp2_input, subfolder_name in file_pairs:
        #print(f"Processing files: {mnp1_input}, {mnp2_input}")
        print(f"Processed seed: {subfolder_name}")

        num_motor_neurons = 150 
        
        # Analyze the files and append the results as a row in the data array

        data_row = analyze_output(mnp1_input, mnp2_input, 'MNP', mnp_bd_y_line, mnp_phase_y_line, min_dist_phase_calc, num_motor_neurons)
        data_row = np.round(data_row, 4).astype(object)
        data_array.append(np.insert(data_row, 0, subfolder_name))

    
    # Sort the array based on the subfolder names (assuming numerical subfolder names)
    data_array_sorted = sorted(data_array, key=lambda x: x[0])  # Convert subfolder names to float for numerical sorting
    data_array_np = np.array(data_array_sorted, dtype=object)
    plot_cv_boxplots_with_points(data_array_np)
    
    # Convert to numpy array for further analysis or saving
    #print("Final 2D data array:")
    #print(data_array_np)


    column_names = [
        "SeedID", "PeakAmpFlx", "PeakAmpExt",
        "OnFlx", "OffFlx", "OnExt", "OffExt",
        "FreqFlx", "FreqExt",
        "DurFlx", "DurExt",
        "Phase"
    ]
    output_csv_path = os.path.join(os.getcwd(), "output_metrics.csv")

    df = pd.DataFrame(data_array_np, columns=column_names)
    df.to_csv(output_csv_path, index=False)

    print("CSV successfully saved.")
    print("File path:")
    print(output_csv_path)

if __name__ == '__main__':
    main()