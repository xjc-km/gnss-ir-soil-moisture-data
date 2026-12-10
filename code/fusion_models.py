"""Fit shared-arc fusion and models using only each site's training dates."""
from datetime import date
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from scipy import __version__ as scipy_version
from scipy.optimize import minimize
from sklearn import __version__ as sklearn_version
from sklearn.ensemble import RandomForestRegressor
from openpyxl import load_workbook

from arc_phase import HEIGHTS

ROOT=Path(__file__).resolve().parent
S7_CANDIDATES={
    'P031':'G01 G03 G11 G12 G13 G28 R11'.split(),
    'P033':'G05 G12 G18 G25 G27 G29 R20'.split(),
}
DAYS=np.arange(213,274)
WINDOWS=[(214,228,229,233),(214,233,234,238),(214,238,239,243)]
RF=dict(n_estimators=500,max_depth=3,min_samples_leaf=3,
        max_features=1.0,bootstrap=True,random_state=201708,n_jobs=1)
RBF=dict(quantiles=[0.1,0.3,0.5,0.7,0.9],width=1.0,ridge=0.5)
QC=dict(track_train_coverage=0.60,glonass_sector_train_coverage=0.13,track_min_resultant=0.35,phase_near_height_m=0.25,
        min_sats=3,require_gps_and_glonass=True,minimum_gps_count=2,
        satellites_gps=6,satellites_glonass=1,training_max_glonass_weight=0.75,
        training_min_glonass_weight=0.05,minimum_daily_available_weight=0.55)
# Same rule, learned separately in each calibration window. No target values are
# passed to any arc separation, phase alignment or quality check.


def iso(doy):
    return date.fromordinal(date(2017,1,1).toordinal()+int(doy)-1).isoformat()


def reference(site):
    station=site.lower()
    path=ROOT/'inputs'/'reference'/f'{station}_v1.xlsx'
    with path.open('rb') as stream:
        wb=load_workbook(stream,data_only=True,read_only=True)
        records=[]
        for row in wb.active.values:
            t=row[0]
            if not isinstance(t,str) or not t.startswith('2017-'):
                continue
            day=date.fromisoformat(t[:10]).timetuple().tm_yday
            if day in DAYS:
                records.append(dict(station=site, date=t[:10], timestamp=t,doy=day,
                                    vwc=row[19], uncertainty=row[20], snow_depth_m=row[13],
                                    vegetation_index=row[4], nldas_precip_mm=row[8]))
        wb.close()
    result=pd.DataFrame(records).set_index('doy').reindex(DAYS)
    assert result.index.is_unique and result.vwc.count()==(61 if site=='P031' else 58)
    return result


def Pearson(a,b):
    a,b=np.asarray(a),np.asarray(b)
    ok=np.isfinite(a)&np.isfinite(b)
    a,b=a[ok],b[ok]
    if len(a)<3 or np.ptp(a)<1e-14 or np.ptp(b)<1e-14:
        return np.nan
    return float(np.corrcoef(a,b)[0,1])


def angle_z(p):
    return np.angle(np.exp(1j*p))


def prepare_daily(site_arcs, spectra, train_days, split):
    """Derive track height and circular phase reference using training arcs only."""
    reference_tracks=[]
    track_values=[]
    decisions=[]
    by_track=site_arcs[site_arcs.qc.eq('ok')].copy()
    group_cols=['satellite','direction','az_sector']
    # Exclude a track's lower-quality second pass when it shares the same key/day.
    by_track['peak_q']=by_track[['peak_ratio_l1','peak_ratio_l2']].min(axis=1)
    by_track=by_track.sort_values(['doy','peak_q','n_common','arc_id'],
                                  ascending=[True,False,False,True])
    by_track=by_track.drop_duplicates([*group_cols,'doy'])
    for (sat,direction,sector), g in by_track.groupby(group_cols,sort=True):
        g=g.copy()
        train=g.doy.isin(train_days).to_numpy()
        phase=np.full((len(g),2),np.nan)
        resonance=[]
        coverage = QC['glonass_sector_train_coverage'] if sat.startswith('R') else QC['track_train_coverage']
        min_arcs = max(4 if sat.startswith('R') else 6, int(np.ceil(len(train_days)*coverage)))
        if np.sum(train)<min_arcs:
            continue
        for k in (0,1):
            htrain=g.loc[train,f'peak_height_l{k+1}_m'].to_numpy()
            h = float(np.median(htrain))
            height_index=int(np.argmin(np.abs(HEIGHTS-h)))
            resonance.append(float(HEIGHTS[height_index]))
            phase[:,k]=spectra[g.spec_id.astype(int).to_numpy(),k,1,height_index]
        phasors=np.mean(np.exp(1j*phase[train]),axis=0)
        if np.min(np.abs(phasors))<QC['track_min_resultant']:
            continue
        reference_angles=np.angle(phasors)
        centered=angle_z(phase-reference_angles)
        near=np.ones(len(g),dtype=bool)
        for k in (0,1):
            # Reject epochs whose spectral peak moved too far from the fixed height
            # unless the fixed-height oscillation still has strong support.
            amp=spectra[g.spec_id.astype(int).to_numpy(),k,0,int(np.argmin(np.abs(HEIGHTS-resonance[k])))]
            peak=g[f'peak_amplitude_l{k+1}'].to_numpy()
            within=(abs(g[f'peak_height_l{k+1}_m'].to_numpy()-resonance[k])<=QC['phase_near_height_m'])
            near &= within | (amp>=0.70*peak)
        near &= np.max(abs(centered),axis=1)<0.9*np.pi
        ntrain=int(np.sum(near & train))
        if ntrain<min_arcs:
            continue
        raw_meta=dict(split=split, satellite=sat, direction=direction,az_sector=int(sector),
                      training_doy_first=int(train_days[0]), training_doy_last=int(train_days[-1]),
                      n_train_spectrum=int(train.sum()),n_train_pass=ntrain,
                      reflector_height_l1_m=resonance[0],reflector_height_l2_m=resonance[1],
                      phase_reference_l1_rad=float(reference_angles[0]),phase_reference_l2_rad=float(reference_angles[1]),
                      resultant_l1=float(abs(phasors[0])),resultant_l2=float(abs(phasors[1])))
        reference_tracks.append(raw_meta)
        g['phase_l1_rad']=centered[:,0]
        g['phase_l2_rad']=centered[:,1]
        for keep, row in zip(near, g.itertuples()):
            decisions.append(dict(split=split,doy=row.doy,satellite=sat,arc_id=row.arc_id,
                                  direction=row.direction,az_sector=sector, phase_l1_rad=row.phase_l1_rad,
                                  phase_l2_rad=row.phase_l2_rad, reference_height_l1_m=resonance[0],
                                  reference_height_l2_m=resonance[1],
                                  fit_frequency_l1=2*resonance[0]/row.lambda_l1_m,
                                  fit_frequency_l2=2*resonance[1]/row.lambda_l2_m,
                                  training_track_qc='ok' if keep else 'fixed_height_or_phase_qc'))
        track_values.append(g.loc[near,['doy','satellite','phase_l1_rad','phase_l2_rad']])
    if not track_values:
        raise RuntimeError(f'No accepted tracks in {split}')
    stacked=pd.concat(track_values,ignore_index=True)
    daily=stacked.groupby(['doy','satellite'])[['phase_l1_rad','phase_l2_rad']].mean().reset_index()
    counts=stacked.groupby(['doy','satellite']).size().rename('n_arcs').reset_index()
    return daily.merge(counts,validate='one_to_one'), reference_tracks, decisions


def rank_satellites(daily, train, y, eligible):
    scores=[]
    for sat,g in daily.groupby('satellite'):
        if eligible is not None and sat not in eligible:
            continue
        train_data=g.set_index('doy').reindex(train).dropna(subset=['phase_l1_rad','phase_l2_rad'])
        coverage = 0.40 if sat.startswith('R') else QC['track_train_coverage']
        if len(train_data)<max(5,int(np.ceil(coverage*len(train)))):
            continue
        corr=Pearson(train_data[['phase_l1_rad','phase_l2_rad']].mean(axis=1),
                     y.reindex(train_data.index))
        if np.isfinite(corr):
            scores.append((sat,abs(corr),len(train_data),corr))
    return sorted(scores,key=lambda t:(-t[1],-t[2],t[0]))


def entropy_weights(x, y):
    bounds=[]
    d=[]
    for k in (0,1):
        okay=np.isfinite(x[:,k])&np.isfinite(y)
        a=x[okay,k]
        if len(a)<3:
            raise ValueError('Too few points for entropy weight')
        corr=Pearson(a,y[okay])
        lo, hi = float(a.min()),float(a.max())
        bounds.append((lo,hi,corr,int(okay.sum())))
        if hi-lo<1e-12:
            d.append(0.0)
            continue
        u=(a-lo)/(hi-lo)
        if np.isfinite(corr) and corr<0:
            u=1-u
        p=u/u.sum()
        positive=p[p>0]
        d.append(max(0,1+np.sum(positive*np.log(positive))/np.log(len(a))))
    return np.array(d)/sum(d) if sum(d)>1e-14 else np.array([0.5,0.5]), bounds


def aggregate(f, w, is_glonass, dual=True, check_weight=True):
    valid=np.isfinite(f)
    available=f.shape[1]
    if dual:
        support=(valid[:,~is_glonass].sum(axis=1)>=QC['minimum_gps_count']) & (valid[:,is_glonass].sum(axis=1)>=1)
    else:
        support=valid.sum(axis=1)>=min(3,available)
    support &= (valid.sum(axis=1)>=min(available,QC['min_sats']))
    weighted=(valid*w).sum(axis=1)
    if check_weight:
        support &= weighted>=QC['minimum_daily_available_weight']
    result=np.full(len(f),np.nan)
    use=support&(weighted>0)
    result[use]=-(np.where(valid,f,0)@w)[use]/weighted[use]
    return result


def intersat(f_train, y_train, is_glonass, dual=True):
    anchor=np.full(f_train.shape[1],1/f_train.shape[1])
    use=np.isfinite(aggregate(f_train,anchor,is_glonass,dual,check_weight=False))&np.isfinite(y_train)
    if use.sum()<5:
        raise RuntimeError('Fewer than five training dates with both constellations')
    f,y=f_train[use],y_train[use]
    def loss(w):
        z=aggregate(f,w,is_glonass,dual,check_weight=False)
        val=Pearson(z,y)
        return 2.0 if not np.isfinite(val) else -val
    constraints=[{'type':'eq','fun':lambda w: w.sum()-1}]
    if dual:
        constraints.extend([
            {'type':'ineq','fun':lambda w:w[is_glonass].sum()-QC['training_min_glonass_weight']},
            {'type':'ineq','fun':lambda w:QC['training_max_glonass_weight']-w[is_glonass].sum()}])
    solved=minimize(loss,anchor,method='SLSQP',bounds=[(0.01,1)]*len(anchor),
                    constraints=constraints,options={'ftol':1e-10,'maxiter':250})
    success=bool(solved.success)
    w=solved.x if success else anchor
    return w/w.sum(),success,int(use.sum())


def feature_pair(daily, y, train, sats, split, site, days=DAYS):
    x=np.stack([daily.pivot(index='doy',columns='satellite',values=f'phase_l{k}_rad')
                .reindex(index=days,columns=sats).to_numpy() for k in (1,2)],axis=-1)
    idx=np.isin(days,train)
    ytrain=y.reindex(train).to_numpy(dtype=float)
    sat_glonass=np.array([s.startswith('R') for s in sats])
    equal=np.mean(x,axis=2)
    weighted=np.full(equal.shape,np.nan)
    params=[]
    for i,sat in enumerate(sats):
        weight,bounds=entropy_weights(x[idx,i],ytrain)
        weighted[:,i]=x[:,i]@weight
        for band in (0,1):
            lo,hi,r,n=bounds[band]
            params.append(dict(station=site,split=split,satellite=sat,frequency=f'L{band+1}',
                               training_doy_first=int(train[0]),training_doy_last=int(train[-1]),
                               n_entropy=n,phase_min_rad=lo,phase_max_rad=hi,
                               reference_direction='negative' if np.isfinite(r) and r<0 else 'positive',
                               correlation=r, equal_weight=0.5,entropy_weight=weight[band]))
    coef,opt_ok,nopt=intersat(equal[idx],ytrain,sat_glonass)
    for p in params:
        s=sats.index(p['satellite'])
        p['intersat_coefficient']=coef[s]
        p['intersat_optimizer_converged']=opt_ok
        p['n_for_intersat']=nopt
    n_sats=np.isfinite(equal).sum(axis=1)
    n_glonass=np.isfinite(equal[:,sat_glonass]).sum(axis=1)
    n_arcs=daily[daily.satellite.isin(sats)].groupby('doy').n_arcs.sum().reindex(days,fill_value=0)
    paired=pd.DataFrame(dict(doy=days,S7=aggregate(equal,coef,sat_glonass),
                             S8=aggregate(weighted,coef,sat_glonass),
                             n_sats=n_sats,n_glonass=n_glonass,n_arcs=n_arcs.to_numpy(),
                             available_weight=np.isfinite(equal)@coef))
    assert paired.S7.notna().equals(paired.S8.notna())
    return paired,params


def fit_models(training_x,training_y):
    vectors={}
    lr=np.linalg.lstsq(np.column_stack([np.ones(len(training_x)),training_x]),training_y,rcond=None)[0]
    vectors['LR']=((lambda x: lr[0]+lr[1]*x),{'intercept':lr[0],'slope':lr[1]})
    mean=training_x.mean()
    std=max(training_x.std(),1e-12)
    centers=np.quantile((training_x-mean)/std,RBF['quantiles'])
    def basis(x):
        x=(x-mean)/std
        return np.column_stack([np.ones(len(x)),np.exp(-((x[:,None]-centers[None,:])**2)/(2*RBF['width']**2))])
    design=basis(training_x)
    weights=np.linalg.solve(design.T@design+np.diag([0]+[RBF['ridge']]*len(centers)), design.T@training_y)
    vectors['RBF']=((lambda x:basis(x)@weights),
                    {'train_mean':mean,'train_std':std,'centers':centers.tolist(),
                     'width':RBF['width'],'ridge':RBF['ridge'],'weights':weights.tolist()})
    rf=RandomForestRegressor(**RF).fit(training_x[:,None],training_y)
    vectors['RF']=((lambda x:rf.predict(x[:,None])),RF)
    return vectors


def score(frame, split, station, role):
    rows=[]
    for (scheme, model), group in frame.groupby(['scheme','model'],sort=False):
        pred=group.predicted.to_numpy()
        y=group.reference.to_numpy()
        ok=np.isfinite(pred)&np.isfinite(y)
        error=pred[ok]-y[ok]
        rows.append(dict(station=station,split=split,role=role,scheme=scheme,model=model,
                         n_dates=len(group),n_predicted=int(np.isfinite(pred).sum()),
                         n_reference=int(np.isfinite(y).sum()),n_common=int(ok.sum()),
                         first_doy=group.doy.min(),last_doy=group.doy.max(),
                         bias=float(error.mean()) if len(error) else np.nan,
                         rmse=float(np.sqrt(np.mean(error**2))) if len(error) else np.nan,
                         r=Pearson(pred,y),feature_r=Pearson(group.feature.to_numpy(),y)))
    return rows


def site_runs(site, arcs, spectra):
    ref=reference(site)
    outputs=[]; all_metrics=[]; weights=[]; tracks=[]; decisions=[]; configurations=[]
    arc_rows=arcs[arcs.station.eq(site)]
    ref_y=ref.vwc
    for name,train,test,mode in [
        ('Exp1_August_paired',np.arange(214,244),np.arange(214,244),'fit'),
        *[(f'Exp2_block_{i}',np.arange(a,b+1),np.arange(c,d+1),'forward')
          for i,(a,b,c,d) in enumerate(WINDOWS,1)],
        ('Exp3_September',np.arange(214,244),np.arange(244,274),'out_of_month_fixed'),
        ('Exp3_September_train_ranked',np.arange(214,244),np.arange(244,274),'out_of_month_ranked')]:
        daily, phase_config, selection=prepare_daily(arc_rows,spectra,train,name)
        if mode in ('fit','out_of_month_fixed'):
            sats=[s for s,_,_,_ in rank_satellites(daily,train,ref_y,S7_CANDIDATES[site])]
            sats=[s for s in S7_CANDIDATES[site] if s in sats]
            if not any(s.startswith('R') for s in sats):
                ranked_glo=[r for r in rank_satellites(daily,train,ref_y,None) if r[0].startswith('R')]
                if ranked_glo:
                    sats.append(sorted(ranked_glo,key=lambda t:(-t[2],-t[1],t[0]))[0][0])
        else:
            ranked=rank_satellites(daily,train,ref_y,None)
            gps=[r[0] for r in ranked if r[0].startswith('G')][:QC['satellites_gps']]
            glo=[r[0] for r in ranked if r[0].startswith('R')][:QC['satellites_glonass']]
            sats=gps+glo
        if len(sats)<3 or not any(s.startswith('R') for s in sats):
            raise RuntimeError(f'{site} {name}: insufficient paired satellite candidates {sats}')
        paired, w = feature_pair(daily,ref_y,train,sats,name,site)
        weights.extend(w)
        tracks.extend([dict(station=site,**r) for r in phase_config if r['satellite'] in sats])
        decisions.extend([dict(station=site,**r) for r in selection if r['satellite'] in sats])
        training=paired[paired.doy.isin(train)].copy()
        training['reference']=ref_y.reindex(training.doy).to_numpy(dtype=float)
        train_ok=training.S7.notna() & training.reference.notna()
        if train_ok.sum()<5:
            raise RuntimeError(f'{site} {name} only {train_ok.sum()} common training dates')
        configurations.append(dict(station=site,split=name,training_first=iso(train[0]),
                                   training_last=iso(train[-1]),test_first=iso(test[0]),test_last=iso(test[-1]),
                                   satellites=sats,n_training_effective=int(train_ok.sum()),
                                   min_training_vwc=training.loc[train_ok,'reference'].min(),
                                   max_training_vwc=training.loc[train_ok,'reference'].max(),
                                   n_selected_tracks=len([r for r in phase_config if r['satellite'] in sats])))
        target=np.sort(np.unique(np.r_[train,test,213] if mode=='fit' else np.r_[train,test]))
        for scheme in ('S7','S8'):
            models=fit_models(training.loc[train_ok,scheme].to_numpy(),training.loc[train_ok,'reference'].to_numpy())
            for model,(predict, params) in models.items():
                frozen=paired.loc[paired.doy.isin(target),['doy',scheme,'n_sats','n_glonass','n_arcs','available_weight']]
                out=frozen.rename(columns={scheme:'feature'}).copy()
                mask=out.feature.notna()
                out['predicted']=np.nan
                if mask.any(): out.loc[mask,'predicted']=predict(out.loc[mask,'feature'].to_numpy())
                out['reference']=ref_y.reindex(out.doy).to_numpy(dtype=float)
                out['ref_above_train_max']=out.reference>training.loc[train_ok,'reference'].max()
                out['error']=out.predicted-out.reference
                out['station']=site
                out['split']=name
                out['role']=np.where(out.doy.isin(train),'fit','test')
                if mode=='fit': out.loc[out.doy.eq(213),'role']='overview'
                out['model']=model
                out['scheme']=scheme
                out['date']=[iso(d) for d in out.doy]
                outputs.append(out)
                configurations[-1][f'{scheme}_{model}']=params
    outputs=pd.concat(outputs,ignore_index=True)
    for (name,role), group in outputs.groupby(['split','role'],sort=False):
        if role!='overview':
            all_metrics.extend(score(group,name,site,role))
        if name.startswith('Exp3_September') and role=='test':
            wet=group[group.ref_above_train_max]
            all_metrics.extend(score(wet,name+'_wet_subset',site,role))
    held=outputs[outputs.split.str.startswith('Exp2') & outputs.role.eq('test')]
    assert not held.duplicated(['scheme','model','doy']).any()
    all_metrics.extend(score(held,'Exp2_pooled',site,'test'))
    return outputs,all_metrics,weights,tracks,decisions,configurations,ref


def historical():
    manuscript=(ROOT/'manuscript.txt').read_text(encoding='utf-8')
    source=ROOT/'inputs'/'old_configuration_data.json'
    workbooks=json.loads(source.read_text(encoding='utf-8'))
    records=[]
    published={
       'P031': {'LR':(0.0056,0.0055),'RBF':(0.0048,0.0050),'RF':(0.0031,0.0033)},
       'P033': {'LR':(0.0054,0.0049),'RBF':(0.0044,0.0043),'RF':(0.0047,0.0038)}}
    for site in S7_CANDIDATES:
        by_site={p:wb for p,wb in workbooks.items() if site.lower() in p}
        old_combined=next(wb for p,wb in by_site.items() if p.endswith('整合.xlsx'))
        rows=next(table for sheet,table in old_combined.items() if sheet.endswith('_P'))[1:]
        a=np.asarray(rows,float)
        assert np.array_equal(a[:,-1],np.arange(213,244))
        for i,scheme in enumerate(('S7','S8')):
            feature=a[:,7+i]
            y=a[:,0]
            old=np.linalg.lstsq(np.c_[np.ones(30),feature[1:]],y[1:],rcond=None)[0]
            reproduced=float(np.sqrt(np.mean((old[0]+old[1]*feature[1:]-y[1:])**2)))
            assert round(reproduced,4)==published[site]['LR'][i]
            kind='均值融合' if scheme=='S7' else '熵值融合'
            wb=next(wb for p,wb in by_site.items() if p.endswith('最佳组合.xlsx') and kind in p)
            table_sheet=next(s for s in wb if s.endswith('R'))
            coef=wb[table_sheet][1][:-1]
            sats=[table_sheet[j:j+3] for j in range(0,21,3)]
            assert all(s in manuscript for s in sats)
            for model,values in published[site].items():
                records.append(dict(station=site,scheme=scheme,model=model,tracks=' '.join(sats),
                                    intersat_weights=' '.join(f'{a:.9f}' for a in coef),
                                    feature_r_31d=Pearson(feature,y),
                                    feature_r_30d=Pearson(feature[1:],y[1:]),n_fit=30,
                                    original_fit_rmse=values[i],
                                    recomputed_old_lr_rmse=reproduced if model=='LR' else np.nan,
                                    evidence='reproduced_from_old_features' if model=='LR' else 'reported_in_manuscript'))
    return pd.DataFrame(records)


def run():
    out=ROOT/'experiment_results'
    out.mkdir(exist_ok=True)
    arcs=pd.read_csv(ROOT/'arc_qc.csv')
    spectra=np.load(ROOT/'spectra.npy',mmap_mode='r')
    result=[site_runs(site,arcs,spectra) for site in S7_CANDIDATES]
    preds=pd.concat([r[0] for r in result],ignore_index=True)
    metrics=pd.DataFrame(result[0][1]+result[1][1])
    delta=metrics.pivot(index=['station','split','role','model'],columns='scheme',values=['rmse','n_common'])
    assert (delta[('n_common','S7')]==delta[('n_common','S8')]).all()
    delta.columns=['_'.join(c) for c in delta.columns]
    delta['delta_rmse_S8_minus_S7']=delta.rmse_S8-delta.rmse_S7
    h=historical()
    h.to_csv(out/'original_configurations.csv',index=False)
    preds.to_csv(out/'daily_predictions.csv',index=False)
    metrics.to_csv(out/'metrics.csv',index=False)
    delta.reset_index().to_csv(out/'paired_delta.csv',index=False)
    pd.DataFrame(result[0][2]+result[1][2]).to_csv(out/'frequency_and_satellite_weights.csv',index=False)
    pd.DataFrame(result[0][3]+result[1][3]).to_csv(out/'training_track_parameters.csv',index=False)
    pd.DataFrame(result[0][4]+result[1][4]).to_csv(out/'selected_arc_phases.csv',index=False)
    pd.concat([r[6] for r in result]).reset_index().to_csv(out/'reference_vwc.csv',index=False)
    settings=dict(python=platform.python_version(),np=np.__version__,pd=pd.__version__,scipy=scipy_version,
                  sklearn=sklearn_version,rf=RF,rbf=RBF,qc=QC,
                  configuration=result[0][5]+result[1][5])
    (out/'run_configuration.json').write_text(json.dumps(settings,indent=2),encoding='utf-8')
    print(metrics.loc[metrics.split.isin(['Exp1_August_paired','Exp2_pooled','Exp3_September']),
                      ['station','split','role','scheme','model','n_common','rmse','bias','r','feature_r']].to_string(index=False))


if __name__=='__main__':
    run()
