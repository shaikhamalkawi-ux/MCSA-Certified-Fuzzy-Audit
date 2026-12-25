import json,sys
from pathlib import Path
from statistics import mean,median
root=Path(sys.argv[1]);out=Path(sys.argv[2]);pub=Path(sys.argv[3])
def read(p):return json.loads(p.read_text())
def put(n,t):(out/(n+'.tex')).write_text(t+'\n')
def esc(s):return str(s).replace('_',r'\_')
def fmt(x):return f'{x:,}'
def num(x):return f'{x:.5g}'
def pct(x):return f'{100*x:.3f}'
def tab(head,rows,label=None,caption=None,large=False):
 e='longtable' if large else 'tabular';a='l'+'r'*(len(head)-1)
 t=[r'\begin{'+e+'}{'+a+'}',r'\toprule',' & '.join(head)+r' \\',r'\midrule']
 if large:t+=[r'\endhead']
 t+=[' & '.join(map(str,r))+r' \\' for r in rows]+[r'\bottomrule',r'\end{'+e+'}']
 if label:t=[r'\begin{table}[t]\centering\footnotesize',r'\caption{'+caption+'}',r'\label{'+label+'}']+t+[r'\end{table}']
 return '\n'.join(t)
p=read(root/'repo/docs/c07_summary.json')['rows'];mid=[r for r in p if r['eps']==.05]
fams=['NASA','DaRUS','Lyon','EMPS','Silverbox']
n=lambda a,k:sum(r[k]=='NONEMPTY' for r in a)
put('data_table',tab(['Source','Audits','Strata','Grid rows','Full rows'],[[f,len(rr:=[r for r in mid if r['family']==f]),sum(r['strata'] for r in rr),fmt(sum(r['sparse_rows'] for r in rr)),fmt(sum(r['full_rows'] for r in rr))] for f in fams]+[['Total',22,45,'5,760','2,846,045']],label='tab:data',caption='Primary audit sizes. Rows counted once across budgets.'))
put('primary_table',tab(['Source','Cases','Grid','Full','Recal.'],[[f,len(rr:=[r for r in p if r['family']==f]),n(rr,'sparse'),n(rr,'full'),n(rr,'recal')] for f in fams]+[['Overall',66,50,30,54]],label='tab:primary',caption='Feasible audit counts over the three budgets.'))
st=lambda s:{'EMPTY':'E','NONEMPTY':'F','UNRESOLVED':'U'}[s]
put('supp_primary',r'F = verified nonempty, E = certified empty, U = unresolved. Grid/full/recalibrated.'+'\n'+tab(['Audit','Rows','$.01$','$.05$','$.10$','$\tau$','$\tau^+$'],[[esc(r['fold']),fmt(r['full_rows'])]+['/'.join(st(x[k]) for k in ['sparse','full','recal']) for x in p if x['fold']==r['fold']]+[num(r['tau']),num(r['dense_tau'])] for r in mid],large=True))
put('supp_prob',r'R = nominal misses; B = individually excluded rows; O = upper bound on minimum row omissions; D = 95\% mandatory-row hit sample per stratum. Probabilities in percent; exact fractions in private records.'+'\n'+tab(['Audit','R','B','O','D','Random','Shift'],[[esc(r['fold']),fmt(r['nominal']),fmt(r['mandatory']),fmt(r['witness_hi']),fmt(r['sample95']) if r['sample95'] else '--',pct(r['srs_lo'])+'--'+pct(r['srs_hi']),pct(r['phase_lo'])+'--'+pct(r['phase_hi'])] for r in mid],large=True))
reps=[read(x) for x in (root/'repeat_results').glob('*.json')];repmap={r['fold']:r for r in reps};inc=[r for r in mid if r['full']=='EMPTY' and r['fold'] in repmap]
counts={k:sum(repmap[r['fold']]['stats'][k].get('NONEMPTY',0) for r in inc) for k in ['random','shift']}
put('repeat_text',f'For incompatible primary records, {counts["random"]} random subsets and {counts["shift"]} shifted grids were feasible among {12*len(inc)} samples per design. These finite-run illustrations have per-record counts in the supplement.')
put('supp_repeat',r'Twelve repetitions/design/record. Feasible/empty/unresolved counts; deterministic seeds; no independent physical samples.'+'\n'+tab(['Audit','Random F/E/U','Shift F/E/U'],[[esc(r['fold'])]+['/'.join(str(r['stats'][k].get(s,0)) for s in ['NONEMPTY','EMPTY','UNRESOLVED']) for k in ['random','shift']] for r in sorted(reps,key=lambda r:r['fold'])],large=True))
old=[read(root/'extension_results'/f'N4_{i}.json') for i in range(6)]
ext=[read(root/'extension_results'/f'N5_{i}.json') for i in range(6)]
rob=[read(q) for q in [root/'extension_results'/'R0.json',root/'extension_results'/'RH0.json'] if q.exists()]
raw=next((r for r in rob if r['name']=='RH0'),None);r0=rob[0]
sg=lambda a,k:'/'.join(str(sum(s[k]==x for s in a['signs'])) for x in ['PROTECTED','REVERSIBLE','WITHHELD','UNRESOLVED'])
st3=lambda a:'/'.join(st(a['gates'][1][k]['state']) for k in ['sparse','full','calibrated'])
cf=lambda a:sum(g['full']['state']=='NONEMPTY' for g in a['gates'])
m4=mean(d['scores']['tsk'] for d in old);m5=mean(d['scores']['tsk'] for d in ext)
better=sum(b['scores']['tsk']<a['scores']['tsk'] for a,b in zip(old,ext))
rawadd=''
if raw:
 rawadd=f' The separate 250-Hz audit uses {fmt(sum(raw["lens"]))} eligible test rows, with {cf(raw)}/3 feasible full-record gates. At .05 its grid/full/recalibrated states are {st3(raw)}; the full record has {sum(raw["gates"][1]["stats"]["mandatory"]["k"])} individually excluded rows. Nominal TSK and linear ridge RMSE are {raw["scores"]["tsk"]:.4f} and {raw["scores"]["linear"]:.4f} training SD. Both robot analyses use the same equipment but different feature mappings and processing; their differences cannot be attributed to sampling density alone.'
put('raw_method','We also recover the complete native 250-Hz archive. The publisher processing script identifies the last sorted file for test; eleven earlier files are used for estimation. Use joint-1 secondary-encoder position and velocity, backward acceleration and contemporaneous torque. This raw mapping differs from the publisher filtered/time-shifted design; discard the first derivative row within each file.' if raw else 'The high-frequency archive was recovered; no completed raw analysis is reported.')
put('raw_supp','High-frequency archive length and contiguous ranges were verified, and the RAR integrity was checked during extraction. Source MATLAB grouping script identifies the last sorted filename for test. Each recording passed validity and strictly increasing time checks. Native analysis uses jointly measured secondary encoder position/velocity and backward acceleration, with same-row torque. File-level SHA-256 values, eligibility and exclusions are in robot\\_raw\\_manifest.json.' if raw else 'High-frequency archive downloaded; the raw analysis did not complete.')
put('transfer_results',f'NASA five-input TSK mean held-out chord RMSE is {m5:.4f} versus {m4:.4f} for four inputs (equal fold weights), improving {better}/6 folds. The five-input full-record result is {sum(cf(d) for d in ext)}/18 feasible cells versus 12/18 for four inputs. Changing features changes the model and calibration. Table~\\ref{{tab:nasa}} separates nominal prediction errors. The prepared robot yields {cf(r0)}/3 feasible full gates; TSK and linear ridge RMSE are {r0["scores"]["tsk"]:.4f} and {r0["scores"]["linear"]:.4f} training SD. The compatible record is a negative replication of the hidden-conflict hypothesis.'+rawadd+'\n'+tab(['Test chord','TSK 4','TSK 5','Ridge 4','Ridge 5'],[[d['test'][0],f"{d['scores']['tsk']:.3f}",f"{e['scores']['tsk']:.3f}",f"{d['scores']['linear']:.3f}",f"{e['scores']['linear']:.3f}"] for d,e in zip(old,ext)],label='tab:nasa',caption='Prediction RMSE (training SD) on the held-out chord.'))
put('supp_transfer',r'F/E/U = feasible, empty, or unresolved. At central budget: P/R/W/U = protected, reversible, withheld, or unresolved. NASA nominal prediction uses untouched test chord; robot nominal prediction diagnostics use the reserved audit record.'+'\n'+tab(['Audit','Test $n$','TSK','Ridge','$\tau$','$\tau^+$','Grid/full/recal','Full P/R/W/U'],[[esc(r['name']),fmt(r['scores']['test_rows']),num(r['scores']['tsk']),num(r['scores']['linear']),num(r['tau']),num(r['td']),st3(r) if 'gates'in r else '--',sg(r,'full') if 'signs'in r else '--'] for r in old+ext+rob],large=True))
ex=[read(q) for q in (root/'exchange_results').glob('exchange_*.json')];dmap={r['fold']:r for r in [read(q) for q in (root/'exchange_results').glob('direct_*.json')]}
comp={q.stem:len(read(q)['rows']) for q in (root/'compressed').glob('*.json')}
pairs=[(r,dmap[r['fold']]) for r in ex if dmap.get(r['fold'],{}).get('success')]
match=sum(r['lower']-1e-6<=d['objective']<=r['upper']+1e-6 for r,d in pairs);closed=sum(r['gap']<=1e-4 for r in ex);dec=sum(r['status']!='UNRESOLVED' for r in ex)
ratio=[r['seconds']/d['seconds'] for r,d in pairs if d['seconds']>0];emap={r['fold']:r for r in ex};sel=[emap[k] for k in ['A1','E0','E1','S0','D0','k2254_v42','R0','RH0'] if k in emap]
ds=lambda r:f"{dmap[r['fold']]['seconds']:.1f}" if dmap.get(r['fold'],{}).get('success') else '--'
report=f'Exchange brackets {len(ex)} central thresholds; {closed} gaps are at most $10^{{-4}}$ and {dec} gates resolve. Compressed dual-side certificates replayed for {len(comp)} thresholds'
if comp:report+=f', with {min(comp.values())}--{max(comp.values())} retained audit-row bundles'
report+=f'. Of {len(pairs)} successful direct numerical comparisons, {match} objectives lie within the certified interval enlarged by $10^{{-6}}$.'
if ratio:report+=f' Median exchange/direct elapsed-time ratio is {median(ratio):.2f}. Direct solution can be faster on small problems, and no speedup is extrapolated beyond the direct comparisons.'
put('exchange_results',report+'\n'+tab(['Audit','Full rows','Used','Gap','Exch. s','Direct s'],[[esc(r['fold']),fmt(r['n']),fmt(r['final_rows']),f"{r['gap']:.2g}",f"{r['seconds']:.1f}",ds(r)] for r in sel],label='tab:compute',caption='Selected threshold comparisons. Used is the final solved restricted row count. -- denotes no completed successful direct solve.'))
put('supp_exchange',r'Time includes solve/validation and excludes source loading. Concurrent tasks share resources. Process peak RSS includes interpreter, array transport and input allocation; it is not the method-only allocation.'+'\n'+tab(['Audit','Full $n$','Used','Proof','Lower','Upper','Ex s','Dir s'],[[esc(r['fold']),fmt(r['n']),fmt(r['final_rows']),comp.get(r['fold'],'--'),num(r['lower']),num(r['upper']),f"{r['seconds']:.1f}",ds(r)] for r in sorted(ex,key=lambda r:r['fold'])],large=True)+'\n'+tab(['Audit','Direct objective','Verified upper','RSS Ex MiB','RSS dir MiB','Flag'],[[esc(r['fold']),num(dmap[r['fold']]['objective']) if 'objective' in dmap.get(r['fold'],{}) else '--',num(dmap[r['fold']]['verified_upper']) if 'verified_upper' in dmap.get(r['fold'],{}) else '--',f"{r['peak_rss_mb']:.0f}",f"{dmap[r['fold']]['peak_rss_mb']:.0f}" if 'peak_rss_mb' in dmap.get(r['fold'],{}) else '--','success' if dmap.get(r['fold'],{}).get('success') else 'skipped' if dmap.get(r['fold'],{}).get('method')=='SKIPPED' else 'incomplete'] for r in sorted(ex,key=lambda r:r['fold'])],large=True))
ev=sum(d.get('verification',{}).get('decisions',0) for d in ext+rob)
put('abstract_extra',f'The matched feature and robot studies add {ev} replayed decisions; {dec} of {len(ex)} computed full threshold brackets resolve compatibility.')
put('supp_checks',f'Primary replay completed 198 gate decisions, 66 finite-design checks, 216 paired sign checks, 156 sign-certificate checks, 26 threshold-certificate checks and 16 portfolio candidates. The feature and robot studies added {ev} gate checks. The exchange replay compressed {len(comp)} certificates. The private legacy arrays fix the represented model while the public replay refits from raw data.')
aggregate={'version':'C07-extension','computed':len(ex),'resolved':dec,'close':closed,'primary_exchange':[{k:r[k] for k in ['fold','n','initial_rows','final_rows','lower','upper','gap','status','tau','margin_lower','margin_upper','seconds','peak_rss_mb','trace']}|{'proof_rows':comp.get(r['fold']),'direct':{k:v for k,v in dmap.get(r['fold'],{}).items() if k in ['method','success','objective','verified_upper','seconds','peak_rss_mb']}} for r in ex],'features':[{'fold':i,'test_chord':d['test'][0],'four':d['scores'],'five':e['scores'],'four_tau':d['tau'],'five_tau':e['tau'],'five_full':cf(e)} for i,(d,e) in enumerate(zip(old,ext))],'robot':[{'name':r['name'],'family':r['family'],'rows':sum(r['lens']),'scores':r['scores'],'tau':r['tau'],'dense_tau':r['td'],'gates':[{'eps':g['eps'],'grid':g['sparse']['state'],'full':g['full']['state'],'recal':g['calibrated']['state'],'mandatory':sum(g['stats']['mandatory']['k'])} for g in r['gates']],'signs':{'grid':sg(r,'sparse'),'full':sg(r,'full')}} for r in rob],'repeat':[{'fold':r['fold'],'stats':r['stats']} for r in reps]}
(pub/'c07_extension.json').write_text(json.dumps(aggregate,indent=1))
print('report',len(reps),len(ex),len(pairs),'closed',closed,'resolved',dec,'support',len(comp),'extensions',ev,'raw',bool(raw),'NASA scores',m4,m5,'better',better)

