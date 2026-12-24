#!/usr/bin/env python3
"""Validate original MNP left-right phase against an independent local-cycle method.
Usage: python diagnose_mnp_phase.py ROOT --original /path/to/calculate_stability_metrics_all_trials.py
ROOT contains nested Figures/LEFT_output_mnp1.csv and RIGHT_output_mnp1.csv pairs.
Runs synthetic controls, writes per-run comparisons and plots into ROOT/phase_diagnostics.
"""
import argparse,csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

def load(p):
    a=np.genfromtxt(p,delimiter=',',ndmin=2)
    a=a[~np.all(~np.isfinite(a),axis=1)]
    x=np.asarray(a[:,-1],float)
    if len(x)<10 or not np.isfinite(x).all() or np.ptp(x)<=0:raise ValueError(f'invalid trace: {p}')
    return (x-x.min())/np.ptp(x)

def peaks(x,dist,threshold,prominence):
    return find_peaks(x,height=threshold,distance=dist,prominence=prominence)[0]

def independent_phase(left,right,dist,threshold,prominence):
    """For every left cycle, locate closest right peak to its left peak in circular local-cycle time.
    Compute folded per-cycle offsets [0,180] and mean folded offset (not a directional mean).
    Returns mean phase, per-cycle phases, peak arrays, matching-time offsets in samples.
    """
    lp=peaks(left,dist,threshold,prominence)
    rp=peaks(right,dist,threshold,prominence)
    if len(lp)<3 or len(rp)<2: return np.nan,np.array([]),lp,rp,np.array([])
    phases=[];offsets=[]
    for k in range(1,len(lp)-1):
        period=(lp[k+1]-lp[k-1])/2
        if period<=0:continue
        # closest right peak, wrapped across the full oscillator cycle
        diffs=(rp-lp[k]+period/2)%period-period/2
        d=diffs[np.argmin(np.abs(diffs))]
        phases.append(abs(d)*360/period)
        offsets.append(d)
    return (float(np.mean(phases)) if phases else np.nan, np.asarray(phases),lp,rp,np.asarray(offsets))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('root',type=Path)
    ap.add_argument('--original',type=Path,help='Directory containing calculate_stability_metrics_all_trials.py')
    ap.add_argument('--dt',type=float,default=.1)
    ap.add_argument('--threshold',type=float,default=.4)
    ap.add_argument('--min-distance-ms',type=float,default=100)
    ap.add_argument('--prominence',type=float,default=.1)
    args=ap.parse_args();root=args.root.expanduser().resolve();out=root/'phase_diagnostics';out.mkdir(exist_ok=True)
    dist=max(1,round(args.min_distance_ms/args.dt))
    old=None
    if args.original:
        sys.path.insert(0,str(args.original.resolve()))
    try:
        from calculate_stability_metrics_all_trials import calculate_peak_to_peak_phase
        old=calculate_peak_to_peak_phase
    except ImportError:
        print('Original function unavailable: independent analysis only. Supply --original DIRECTORY')
    # synthetic validation: no simulation data needed
    period=300.;t=np.arange(0,6000,args.dt)
    def synth(angle):
        shift=period*angle/360
        d=((t-shift+period/2)%period)-period/2
        return np.exp(-0.5*(d/17)**2)
    print('\nSYNTHETIC CONTROL TESTS')
    synth_rows=[]
    for target in (0,1,10,30,72,90,140,180):
        l,r=synth(0),synth(target)
        independent,_,_,_,_=independent_phase(l,r,dist,args.threshold,args.prominence)
        original=np.nan
        if old:
            try:
                v=old(l,r,args.threshold,dist)[0]
                original=min(v,360-v)
            except Exception as e:print(f'  original error for {target} degrees: {e}')
        print(f'  expected={target:6.1f}°, original={original:7.2f}°, independent={independent:7.2f}°')
        synth_rows.append([target,original,independent])
    with (out/'synthetic_tests.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['expected_deg','original_folded_deg','independent_deg']);w.writerows(synth_rows)
    records=[];folded=[];improved=[]
    for lp in sorted(root.rglob('LEFT_output_mnp1.csv')):
        if lp.parent.name!='Figures':continue
        rp=lp.with_name('RIGHT_output_mnp1.csv')
        if not rp.exists():continue
        try:
            left,right=load(lp),load(rp)
            if len(left)!=len(right): raise ValueError('mismatched lengths')
            new,cycles, lpeaks,rpeaks,offsets=independent_phase(left,right,dist,args.threshold,args.prominence)
            legacy=np.nan
            if old:
                raw=old(left,right,args.threshold,dist)[0]
                legacy=min(raw,360-raw)
            name=str(lp.parent.parent.relative_to(root))
            records.append([name,legacy,new,len(lpeaks),len(rpeaks),len(cycles),new-legacy])
            if np.isfinite(legacy):folded.append(legacy)
            if np.isfinite(new):improved.append(new)
            # per-run proof: raw traces + identified maxima + folded cycle offsets
            if len(records)<=40:
                fig,(ax1,ax2)=plt.subplots(2,1,figsize=(11,6),height_ratios=[2,1])
                sl=slice(0,min(len(left),round(2000/args.dt)))
                tim=np.arange(sl.stop)*args.dt
                ax1.plot(tim,left[sl],label='LEFT',lw=1)
                ax1.plot(tim,right[sl],label='RIGHT',lw=1,alpha=.8)
                ax1.scatter(lpeaks[lpeaks<sl.stop]*args.dt,left[lpeaks[lpeaks<sl.stop]],s=18,marker='o')
                ax1.scatter(rpeaks[rpeaks<sl.stop]*args.dt,right[rpeaks[rpeaks<sl.stop]],s=18,marker='x')
                ax1.set_ylabel('Normalized activity');ax1.legend();ax1.set_title(f'{name}: original={legacy:.1f}°, independent={new:.1f}°')
                ax2.plot(cycles,'o-',markersize=3);ax2.set_ylim(-5,185);ax2.set_ylabel('Per-cycle phase (°)');ax2.set_xlabel('Cycle index')
                fig.tight_layout();fig.savefig(out/f'trace_{len(records):03d}.png',dpi=170);plt.close(fig)
        except Exception as e: print(f'[SKIP] {lp}: {e}')
    with (out/'phase_comparison.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['simulation','original_folded_deg','independent_deg','left_peaks','right_peaks','cycles','independent_minus_original']);w.writerows(records)
    if records:
        fig,axes=plt.subplots(1,2,figsize=(11,5),subplot_kw={'projection':'polar'})
        for ax, vals,title in zip(axes,(folded,improved),('Original algorithm','Independent cycle-wise')):
            if vals:
                bins=np.linspace(0,np.pi,13)
                ax.hist(np.deg2rad(vals),bins=bins,color='#477ba5',alpha=.85,edgecolor='white')
                ax.plot([np.deg2rad(np.mean(vals))]*2,[0,ax.get_ylim()[1]],color='red',lw=2)
            ax.set_theta_zero_location('N');ax.set_theta_direction(-1);ax.set_thetamin(0);ax.set_thetamax(180)
            ax.set_title(f'{title}\nMean of folded phases={np.mean(vals):.1f}°' if vals else title)
        fig.tight_layout();fig.savefig(out/'rose_comparison.png',dpi=240);plt.close(fig)
    print(f'Processed {len(records)} real simulations; outputs: {out}')
if __name__=='__main__':main()
