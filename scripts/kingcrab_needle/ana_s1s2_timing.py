# S1/S2 photons at the scoring plane (PMT disc or II photocathode) and hit timing, fields-on runs.
# usage: python3 ana_s1s2_timing.py <dir> <out.json>   (alpha at t=0; S1: t < CUT, S2: t >= CUT)
import h5py, numpy as np, glob, json, sys, os
CUT = 150.  # us; with 1 mm/us drift nothing arrives between ~20 us and ~400 us
ms = lambda x: (lambda a: [float(a.mean()), float(a.std(ddof=1)/np.sqrt(len(a))), float(a.std(ddof=1))])(np.asarray(x, float)) if len(x) > 1 else None
R = {k: [] for k in 'S1g S2g S1r S2r t1 t2 s1w s1sp s1first s1mean s2first s2last s2w s2sp s2mean dfirst dmean dmed'.split()}
ndec = 0
for fn in sorted(glob.glob(os.path.join(sys.argv[1], '*.h5'))):
    with h5py.File(fn, 'r') as f:
        s = f['DEBUG/steps'].fields(['event_id', 'particle_id', 'time'])[:]
        p = f['MC/particles'][:]
    k = s['event_id'].astype(np.int64) * 10**9 + s['particle_id']; _, i = np.unique(k, return_index=True); s = s[i]
    a = p[p['particle_name'] == b'alpha']; nev = int(p['event_id'].max()) + 1; ndec += nev
    T = s['time'] / 1000.; E = s['event_id']
    n1 = np.bincount(E[T < CUT], minlength=nev); n2 = np.bincount(E[T >= CUT], minlength=nev)
    g = a['final_volume'] == b'ACTIVE'; eg = a['event_id'][g]; er = a['event_id'][~g]
    R['S1g'] += n1[eg].tolist(); R['S2g'] += n2[eg].tolist(); R['S1r'] += n1[er].tolist(); R['S2r'] += n2[er].tolist()
    for e in eg:
        t = np.sort(T[E == e]); t1 = t[t < CUT]; t2 = t[t >= CUT]
        R['t1'] += t1.tolist(); R['t2'] += t2.tolist()
        if len(t1) >= 2: R['s1w'].append(t1[-1] - t1[0]); R['s1sp'] += np.diff(t1).tolist()
        if len(t1): R['s1first'].append(t1[0]); R['s1mean'].append(t1.mean())
        if len(t2) >= 2:
            R['s2first'].append(t2[0]); R['s2last'].append(t2[-1]); R['s2mean'].append(t2.mean())
            R['s2w'].append(np.percentile(t2, 99) - np.percentile(t2, 1)); R['s2sp'] += np.diff(t2).tolist()
            if len(t1): R['dfirst'].append(t2[0] - t1[0]); R['dmean'].append(t2.mean() - t1.mean()); R['dmed'].append(np.median(t2) - np.median(t1))
pc = lambda x, q: np.percentile(x, q).round(4).tolist() if len(x) else None
S1g, S2g = np.array(R['S1g']), np.array(R['S2g'])
o = dict(decays=ndec, alpha_gas=len(S1g), alpha_rod=len(R['S1r']), cut_us=CUT,
  photons_total_all_decays=int(S1g.sum() + S2g.sum() + sum(R['S1r']) + sum(R['S2r'])),
  photons_S1_total_gas=int(S1g.sum()), photons_S2_total_gas=int(S2g.sum()),
  per_gas_alpha_mean_sem_std=dict(S1=ms(S1g), S2=ms(S2g), total=ms(S1g + S2g)),
  per_rod_alpha_mean_sem_std=dict(S1=ms(R['S1r']), S2=ms(R['S2r'])),
  per_decay_total=float((S1g.sum() + S2g.sum() + sum(R['S1r']) + sum(R['S2r'])) / ndec),
  S1_hit_time_us_pct_1_10_50_90_99=pc(R['t1'], [1, 10, 50, 90, 99]),
  S1_event_width_first_to_last_us_mean_median=[float(np.mean(R['s1w'])), float(np.median(R['s1w']))] if R['s1w'] else None,
  S1_consecutive_hit_dt_us_mean_median=[float(np.mean(R['s1sp'])), float(np.median(R['s1sp']))] if R['s1sp'] else None,
  S2_hit_time_us_pct_0p1_1_50_99_99p9=pc(R['t2'], [0.1, 1, 50, 99, 99.9]),
  S2_event_first_hit_us_mean_median=[float(np.mean(R['s2first'])), float(np.median(R['s2first']))] if R['s2first'] else None,
  S2_event_width_1to99pct_us_mean_median=[float(np.mean(R['s2w'])), float(np.median(R['s2w']))] if R['s2w'] else None,
  S2_event_width_first_to_last_us_median=float(np.median(np.array(R['s2last']) - np.array(R['s2first']))) if R['s2first'] else None,
  S2_consecutive_hit_dt_us_mean_median=[float(np.mean(R['s2sp'])), float(np.median(R['s2sp']))] if R['s2sp'] else None,
  S1_to_S2_first_hit_dt_us=ms(R['dfirst']), S1_to_S2_mean_time_dt_us=ms(R['dmean']), S1_to_S2_median_time_dt_us=ms(R['dmed']))
json.dump(o, open(sys.argv[2], 'w'), indent=1); np.savez_compressed(sys.argv[2].replace('.json', '_times.npz'), t1=R['t1'], t2=R['t2'], dmean=R['dmean'])
print(json.dumps(o, indent=1))
