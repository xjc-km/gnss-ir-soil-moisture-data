"""Identify common dual-frequency arcs and save spectra without reference VWC."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from datetime import date, timedelta
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
HEIGHTS = np.arange(0.5, 5.0001, 0.025)
C = 299_792_458.0
MAX_GAP = 180
MIN_POINTS = 35
MIN_ELEVATION_SPAN = 12
MIN_PEAK_RATIO = 2.0
MIN_AMPLITUDE = 1.0


def wavelengths(satellite, channel):
    if satellite.startswith('G'):
        return C / np.array([1575.42e6, 1227.60e6])
    return C / (np.array([1602.0, 1246.0]) * 1e6 + channel * np.array([562500, 437500]))


def cast_phase(x, residual, frequencies):
    """Fit intercept, cosine and sine for each frequency."""
    f = np.atleast_1d(frequencies)
    t = 2 * np.pi * x[:, None] * f[None, :]
    cos = np.cos(t)
    sin = np.sin(t)
    cos -= cos.mean(axis=0)
    sin -= sin.mean(axis=0)
    centered = residual - residual.mean()
    cc = np.sum(cos*cos, axis=0)
    ss = np.sum(sin*sin, axis=0)
    cs = np.sum(cos*sin, axis=0)
    cy = np.einsum('i,ij->j', centered, cos)
    sy = np.einsum('i,ij->j', centered, sin)
    determinant = cc*ss-cs*cs
    a = (ss*cy-cs*sy) / determinant
    b = (cc*sy-cs*cy) / determinant
    return np.hypot(a,b), np.arctan2(-b,a), a*cy+b*sy


def detrend(elevation, snr):
    linear = 10 ** (snr / 20)
    fit = np.polynomial.Polynomial.fit(elevation, linear, 2)
    return linear - fit(elevation)


def segments(t, elevation):
    for block in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t)>MAX_GAP)+1):
        if len(block)<2:
            continue
        turning_point = np.argmax(elevation[block])
        if turning_point:
            yield 'rise', block[:turning_point+1]
        if turning_point < len(block)-1:
            yield 'set', block[turning_point+1:]


def extract(path):
    station, day = path.stem.split('_')
    doy = int(day)
    epoch = pd.read_csv(path)
    records=[]
    arrays=[]
    for sat, g in epoch.groupby('satellite',sort=True):
        g=g.sort_values('utc_second').drop_duplicates('utc_second')
        values=g[['utc_second','azimuth','elevation','s1','s2','glo_fcn','sv_health']].to_numpy()
        for number, (direction, section) in enumerate(segments(values[:,0], values[:,2]),1):
            visible = values[section]
            available = visible[(visible[:,2]>=5)&(visible[:,2]<=30)]
            if len(available)==0:
                continue
            channel_values = np.unique(available[:,5])
            channel = int(channel_values[0])
            common = available[(available[:,3]>0)&(available[:,4]>0)&(available[:,6]==0)]
            az = float(np.mod(np.rad2deg(np.angle(np.mean(np.exp(1j*np.deg2rad(available[:,1]))))),360))
            date_utc = date(2017,1,1)+timedelta(days=doy-1)
            row=dict(station=station.upper(), date=date_utc.isoformat(), doy=doy, satellite=sat,
                     arc_id=f'{station.upper()}_{doy}_{sat}_{direction}_{number}',
                     direction=direction, azimuth_deg=az, az_sector=int(az//90),
                     start_utc_seconds=float(available[0,0]), end_utc_seconds=float(available[-1,0]),
                     n_eligible_geometry=len(available), n_common=len(common),
                     n_l1=int(np.sum(available[:,3]>0)), n_l2=int(np.sum(available[:,4]>0)),
                     ephemeris_fcn=channel if sat.startswith('R') else '',
                     qc='ok')
            if len(common)<MIN_POINTS:
                row['qc']='insufficient_paired_epochs'
            elif np.ptp(common[:,2])<MIN_ELEVATION_SPAN:
                row['qc']='insufficient_elevation_span'
            elif sat.startswith('R') and (len(channel_values)!=1 or not -7<=channel<=6):
                row['qc']='glonass_channel_unavailable_or_changed'
            if row['qc']!='ok':
                records.append(row)
                continue
            assert len(np.unique(common[:,0]))==len(common)
            e=common[:,2]
            x=np.sin(np.deg2rad(e))
            spectra=[]
            for idx, (snr, wave) in enumerate(zip(common[:,3:5].T,wavelengths(sat,channel)),1):
                residual=detrend(e,snr)
                amp, phase, power=cast_phase(x,residual,2*HEIGHTS/wave)
                best=int(np.argmax(amp))
                peak=amp[best]
                ratio=peak/np.mean(amp)
                row.update({f'lambda_l{idx}_m':wave, f'peak_height_l{idx}_m':HEIGHTS[best],
                            f'peak_frequency_l{idx}':2*HEIGHTS[best]/wave,
                            f'peak_amplitude_l{idx}':peak, f'peak_ratio_l{idx}':ratio,
                            f'peak_phase_l{idx}_rad':phase[best]})
                spectra.append(np.vstack((amp,phase,power)))
                if (peak<MIN_AMPLITUDE or ratio<MIN_PEAK_RATIO or best in (0,len(HEIGHTS)-1)):
                    row['qc']='spectral_peak_check_failed'
            if row['qc']=='ok':
                row['spec_id']=len(arrays)
                arrays.append(spectra)
            records.append(row)
    return records, np.asarray(arrays,dtype=np.float32)


def process_files(files, directory):
    if not files:
        raise ValueError('No epoch CSV files to process')
    all_rows=[]
    all_arrays=[]
    offset=0
    with ProcessPoolExecutor(max_workers=6) as pool:
        for i,(records,arrays) in enumerate(pool.map(extract,files),1):
            for row in records:
                if 'spec_id' in row:
                    row['spec_id']+=offset
            offset+=len(arrays)
            all_rows+=records
            if len(arrays): all_arrays.append(arrays)
            if i%20==0 or i==len(files):
                print(f'Extracted arcs from {i}/{len(files)} files',flush=True)
    table=pd.DataFrame(all_rows)
    table.to_csv(directory/'arc_qc.csv',index=False)
    np.save(directory/'spectra.npy',np.concatenate(all_arrays))
    print(table.groupby(['station','qc']).size().to_string())

def run():
    files=sorted((ROOT/'epochs').glob('*.csv'))
    if len(files)!=122:
        raise ValueError(f'Expected 122 station-days, found {len(files)}')
    process_files(files, ROOT)


if __name__=='__main__':
    run()
