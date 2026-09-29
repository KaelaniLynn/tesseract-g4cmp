#!/usr/bin/env python3
"""Build grid_tracks.parquet from the x-y-z grid CSVs."""
import os, re, glob, sys
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT  = os.path.join(ROOT, 'grid_tracks.parquet')
GAP, CAP = 0.34, 2500
NQ, PITCH, RFIN = 25, 289.97, 150.0
Y0 = -(0.5*(NQ-1)*PITCH + RFIN)

USE = ['event_id','track_id','parent_id','step_id','particle',
       'pre_t_ns','pre_kinetic_energy_eV','post_t_ns',
       'post_x_mm','post_y_mm','post_z_mm',
       'reflections','process','post_volume','post_channel']

def load(path, xv, yv, zv, run_id):
    df = pd.read_csv(path, usecols=USE, low_memory=False)
    df = df.sort_values(['event_id','track_id','step_id'], kind='stable')
    key = ['event_id','track_id']
    F = df.drop_duplicates(key, keep='first').set_index(key)
    L = df.drop_duplicates(key, keep='last').set_index(key)

    t = pd.DataFrame(index=F.index)
    t['run_id']      = run_id
    t['particle']    = F.particle
    t['parent_id']   = F.parent_id.astype('int64')
    t['E_birth_meV'] = F.pre_kinetic_energy_eV * 1e3
    t['E_end_meV']   = L.pre_kinetic_energy_eV * 1e3
    t['t_birth_us']  = F.pre_t_ns  * 1e-3
    t['t_end_us']    = L.post_t_ns * 1e-3
    t['t_us']        = t.t_end_us - t.t_birth_us
    t['end_x_um']    = L.post_x_mm * 1e3
    t['end_y_um']    = L.post_y_mm * 1e3
    t['end_z_um']    = L.post_z_mm * 1e3
    t['end_proc']    = L.process.astype(str)
    t['end_vol']     = L.post_volume.astype(str)
    t['bounces']     = df.groupby(key).reflections.max().astype('int64')
    t = t.reset_index()

    par = t.loc[t.parent_id > 0, ['event_id','parent_id']].drop_duplicates()
    par.columns = ['event_id','track_id']; par['kid'] = True
    t = t.merge(par, on=['event_id','track_id'], how='left')
    t['is_leaf'] = t.kid.isna(); t = t.drop(columns='kid')

    p = t.end_proc.str.lower(); v = t.end_vol.str.lower()
    t['fate'] = np.where(p.str.contains('pairbreaking'), 'absorbed in Al',
                np.where(p.str.contains('downconversion'), 'downconverted',
                np.where(v.str.contains('world'), 'escaped to world',
                np.where(p.eq('transportation'), 'surface loss', 'other'))))
    absd = t.fate.eq('absorbed in Al')
    t['channel'] = np.where(t.end_vol.str.contains('LeftChannel'),  'left',
                   np.where(t.end_vol.str.contains('RightChannel'), 'right', 'none'))
    t['qet'] = np.where(absd,
        np.clip(np.round((t.end_y_um - Y0 - RFIN)/PITCH), 0, NQ-1), -1).astype('int64')
    t['at_cap'] = t.bounces >= CAP
    t['x_nom'], t['y_nom'], t['z_nom'] = xv, yv, zv
    return t

files = sorted(sum((glob.glob(os.path.join(d, '*TrackSteps.csv'))
                    for d in sorted(glob.glob(os.path.join(ROOT, 'x*/')))), []))
if not files: sys.exit('no x*/ CSVs found')
print(f"{len(files)} grid points")

parts = []
for i, f in enumerate(files):
    m = re.match(r'x([+-]\d+)_y([+-]\d+)_z([+-]\d+)',
                 os.path.basename(os.path.dirname(f)))
    if not m:
        print("  skip (bad name):", f); continue
    xv, yv, zv = (float(g) for g in m.groups())
    t = load(f, xv, yv, zv, i); parts.append(t)

    ev = t.event_id.nunique(); evs = np.sort(t.event_id.unique())
    a  = t[t.fate.eq('absorbed in Al')]
    fe = a.groupby('event_id').E_end_meV.sum().reindex(evs, fill_value=0)/3000.0*100
    fl = (a[a.channel.eq('left')].groupby('event_id').E_end_meV.sum()
            .reindex(evs, fill_value=0)/3000.0*100).mean()
    fr = (a[a.channel.eq('right')].groupby('event_id').E_end_meV.sum()
            .reindex(evs, fill_value=0)/3000.0*100).mean()
    print(f"({xv:+5.0f},{yv:+5.0f},{zv:+5.0f}) {i+1:3d}/{len(files)}: {ev:3d} ev  "
          f"f_E {fe.mean():6.3f}+-{fe.std(ddof=1)/np.sqrt(ev):.3f}  "
          f"L {fl:6.3f}  R {fr:6.3f}  A {100*(fl-fr)/(fl+fr):+7.2f}%", flush=True)

T = pd.concat(parts, ignore_index=True)
if os.path.islink(OUT): os.unlink(OUT)
T.to_parquet(OUT, index=False, compression='snappy')
print(f"\nwrote {OUT}  {len(T):,} tracks  {os.path.getsize(OUT)/1e6:.0f} MB")
print(f"at bounce cap: {int(T.at_cap.sum())}")
