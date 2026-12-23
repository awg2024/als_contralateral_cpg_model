#!/usr/bin/env python

#include <static_connection.h>
import nest
import nest.raster_plot
import numpy as np
import sys
import pylab
import math
import matplotlib.pyplot as plt
import pickle, yaml
import random
import scipy
import scipy.fftpack
from scipy.signal import find_peaks, peak_widths, peak_prominences
import time
import numpy as np
import copy
from set_network_params import neural_network
netparams = neural_network()


class commissural_population:
    def __init__(self):
        
        # defining commissural populations (tonic) 
        self.v0d_tonic = []
        self.v0v_tonic = []
        self.v0c_tonic = []
        self.v3_tonic = []

        # monitors
        self.spike_detectors = []
        self.multimeters = []
        self.noise_generators = []

        self.spike_detector = None
        self.multimeter = None
        self.noise_generator = None

    def create_commissural_population(self, pop_type, self_connection, firing_behavior, pop_size, input_type, side=None):
        """
        side: "L" or "R" - which hemicord this population belongs to. Needed for V0D and V3
        so the P112 intrinsic changes are only applied to the degenerating side(s):
          - asymmetric_onset == 0 (symmetric): both sides
          - asymmetric_onset == 1 (asymmetric): only side == asym_side
        """
        if netparams.asymmetric_onset == 1:
            if pop_type in ("V0D", "V3") and side not in ("L", "R"):
                raise ValueError(f"{pop_type} population needs side='L' or 'R' for asymmetric degeneration")
            side_degenerating = (netparams.asymmetric_onset == 0 or side == netparams.asym_side) # Determine whether this population belongs to an affected hemicord.
        else:
            side_degenerating = True
        
        # create common monitors 
        spike_detector = nest.Create("spike_recorder", pop_size)
        multimeter = nest.Create("multimeter", netparams.mm_params)

        # --- Set input current and neuron params ---
        if firing_behavior == "tonic":

            if input_type == "descending":
                I_e = nest.random.normal(netparams.I_e_tonic_mean, netparams.I_e_tonic_std)

            elif input_type == "descending_inh_R":
                I_e = nest.random.normal(netparams.I_e_tonic_inh_R_mean, netparams.I_e_tonic_inh_R_std)

            elif input_type == "descending_inh_L":
                 I_e = nest.random.normal(netparams.I_e_tonic_inh_L_mean, netparams.I_e_tonic_inh_L_std)

            elif input_type == "sensory_feedback":
                I_e = nest.random.normal(netparams.I_fb_tonic_mean, netparams.I_fb_tonic_std)

            elif input_type == "descending_exc_v3_L":
                I_e = nest.random.normal(netparams.I_e_tonic_v3_L_mean, netparams.I_e_tonic_v3_L_std)

            elif input_type == "descending_exc_v3_R":
                I_e = nest.random.normal(netparams.I_e_tonic_v3_R_mean, netparams.I_e_tonic_v3_R_std)

            
            else: 
                I_e = 0.0

            # intrinsic HEALTHY commissural neuronal parameters (tonic) 
            neuron_params = {
                'C_m': nest.random.normal(netparams.C_m_tonic_mean, netparams.C_m_tonic_std),
                'g_L': 10., 'E_L': -70.,
                'V_th': nest.random.normal(netparams.V_th_mean_tonic, netparams.V_th_std_tonic),
                'Delta_T': 2., 'tau_w': 30., 'a': 3., 'b': 0.,
                'V_reset': -58., 'I_e': I_e,
                't_ref': nest.random.normal(netparams.t_ref_mean, netparams.t_ref_std),
                'V_m': nest.random.normal(netparams.V_m_mean, netparams.V_m_std),
                "tau_syn_rise_I": netparams.tau_syn_i_rise,
                "tau_syn_decay_I": netparams.tau_syn_i_decay,
                "tau_syn_rise_E": netparams.tau_syn_e_rise,
                "tau_syn_decay_E": netparams.tau_syn_e_decay
            }
            noise_params = netparams.noise_params_tonic

         # --- Set input current and neuron params ---
        if firing_behavior == "bursting":

            if input_type == "descending":
                I_e = nest.random.normal(netparams.I_e_tonic_mean, netparams.I_e_tonic_std)

            elif input_type == "descending_inh_R":
                I_e = nest.random.normal(netparams.I_e_tonic_inh_R_mean, netparams.I_e_tonic_inh_R_std)

            elif input_type == "descending_inh_L":
                 I_e = nest.random.normal(netparams.I_e_tonic_inh_L_mean, netparams.I_e_tonic_inh_L_std)

            elif input_type == "sensory_feedback":
                I_e = nest.random.normal(netparams.I_fb_tonic_mean, netparams.I_fb_tonic_std)

            elif input_type == "descending_exc_v3_L":
                I_e = nest.random.normal(netparams.I_e_tonic_v3_L_mean, netparams.I_e_tonic_v3_L_std)

            elif input_type == "descending_exc_v3_R":
                I_e = nest.random.normal(netparams.I_e_tonic_v3_R_mean, netparams.I_e_tonic_v3_R_std)

            else: 
                I_e = 0.0

            tau_rise_E = netparams.tau_syn_e_rise
            tau_decay_E = netparams.tau_syn_e_decay

            # intrinsic HEALTHY commissural neuronal parameters (bursting)
            neuron_params = {
                'C_m': nest.random.normal(netparams.C_m_bursting_mean, netparams.C_m_bursting_std),
                'g_L': 26., 'E_L': -60.,
                'V_th': nest.random.normal(netparams.V_th_mean_bursting, netparams.V_th_std_bursting),
                'Delta_T': 2., 'tau_w': 130., 'a': -11., 'b': 30.,
                'V_reset': -48., 'I_e': I_e,
                't_ref': nest.random.normal(netparams.t_ref_mean, netparams.t_ref_std),
                'V_m': nest.random.normal(netparams.V_m_mean, netparams.V_m_std),
                "tau_syn_rise_I": netparams.tau_syn_i_rise,
                "tau_syn_decay_I": netparams.tau_syn_i_decay,
                "tau_syn_rise_E": tau_rise_E,
                "tau_syn_decay_E": tau_decay_E
            }

 
            # intrinsic V0d commissural changes (if v0d cell loss or synaptic loss)
            if netparams.v0d_commissural_cell_loss == 1 or netparams.v0d_commissural_synaptic_loss == 1:   
                
                if netparams.days == 112 and side_degenerating: # only applied to a degenerating side (could be both) and for p112

                    if pop_type == "V0D":
                      
                        # Raise threshold (harder to recruit)
                        neuron_params['V_th'] = nest.random.normal(
                            netparams.V_th_mean_bursting + 2,
                            netparams.V_th_std_bursting * 0.3)
                        
                        # Increase C_m (slower integration, less responsive)
                        neuron_params['C_m'] = nest.random.normal(
                            netparams.C_m_bursting_mean * 1.15,  # 15% heavier membrane
                            netparams.C_m_bursting_std)
                        
                        # Lengthen refractory period (fires less frequently)
                        neuron_params['t_ref'] = nest.random.normal(
                            netparams.t_ref_mean * 1.2,
                            netparams.t_ref_std)
                        
                        # Moderate adaptation (not too deep, just reliable); here we just randomly select tau_w and b scale 
                        tau_w_scale = float(np.clip(np.random.normal(0.90, 0.03), 0.82, 0.98))
                        b_scale     = float(np.clip(np.random.normal(1.10, 0.03), 1.00, 1.20))
                        
                        neuron_params['tau_w'] = 130. * tau_w_scale   # apply these scales 
                        neuron_params['b']     = 30.  * b_scale

            # intrinsic v3 commissural changes (only for commissural V3 hyperexcitation)
            if netparams.v3_commissural_hyperexcitation == 1: 
                
                if netparams.days == 112 and side_degenerating: # only applied to a degenerating side (could be both) and for p112

                    if pop_type == "V3":
                        
                        # Only very mild threshold reduction
                        neuron_params['V_th'] = nest.random.normal(
                            netparams.V_th_mean_bursting - 1,  # barely changed from baseline
                            netparams.V_th_std_bursting * 0.3)
                        
                        # Keep adaptation LOW so burst is sustained when it fires
                        tau_w_scale = float(np.clip(np.random.normal(0.35, 0.02), 0.30, 0.40))
                        b_scale     = float(np.clip(np.random.normal(0.15, 0.02), 0.10, 0.20))
                        neuron_params['tau_w'] = 130. * tau_w_scale
                        neuron_params['b']     = 30.  * b_scale
        
        noise_params = netparams.noise_params_bursting

        # create neuron population 
        neurons = nest.Create("aeif_cond_beta_aeif_cond_beta_nestml", pop_size, neuron_params)
        noise = nest.Create("noise_generator", noise_params)

        # store population references (ensure we are defining as tonic!)
        if pop_type == "V0D":
            if firing_behavior == "tonic":
                self.v0d_tonic = neurons
         
        elif pop_type == "V0V":
            if firing_behavior == "tonic":
                self.v0v_tonic = neurons
          
        
        elif pop_type == "V0C":
            if firing_behavior == "tonic":
                self.v0c_tonic = neurons
      
        
        elif pop_type == "V3":
            if firing_behavior == "tonic":
                self.v3_tonic = neurons
       
        # self-connections (this is not needed for the contralateral)
        if self_connection in ["inh", "exc"]:
            syn_params = {
                "synapse_model": "static_synapse",
                "weight": nest.random.normal(
                    netparams.w_inh_mean if self_connection == "inh" else netparams.w_exc_mean,
                    netparams.w_inh_std if self_connection == "inh" else netparams.w_exc_std
                ),
                "delay": netparams.synaptic_delay
            }
            nest.Connect(neurons, neurons, "all_to_all", syn_params)


        # connect noise and monitors 
        nest.Connect(noise, neurons, "all_to_all")
        nest.Connect(neurons, spike_detector, "one_to_one")
        # Multimeter not connected: recording V_m from every neuron at 1 ms slows the run and uses a lot of memory, and this trace is never read. Uncomment to record.
        # nest.Connect(multimeter, neurons)

        # append to bookkeeping lists
        self.spike_detectors.append(spike_detector)
        self.spike_detector = spike_detector  # backward-compatible pointer

        self.multimeters.append(multimeter)
        self.multimeter = multimeter

        self.noise_generators.append(noise)
        self.noise_generator = noise

        return neurons