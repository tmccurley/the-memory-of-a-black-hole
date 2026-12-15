"""Direct-image flux held fixed. Vary the static transfer, never score new measured lags."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.fft import rfftfreq
from scipy.linalg import eigvalsh
from time_test import get, O, setup, clock
from limit import cov, info
from exact_power import cumulative_table


def response(freq, tab):
    # Direct, exterior, and additional trajectories. No extra image in the vacuum.
    ang = -2j * np.pi * freq
    z = [sum(row.rel * np.exp(ang * row.delay_s)
             for row in tab.itertuples() if (row.branch == "return") == keep_extra)
         for keep_extra in (False, True)]
    assert min(abs(z[0])) > 0.85
    return z


def run():
    images = pd.read_csv(O / 'images.csv')
    radii = (6, 9, 12)
    tabs = {r: images.query('radius == @r and angle == 90') for r in radii}
    for tab in tabs.values():
        assert len(tab) == 21 and tab.order.max() == 8
        assert tab.iloc[0].rel == 1 and tab.iloc[0].delay_s == 0
    summary, spectra = [], []
    old = pd.read_csv(O / 'grid_check.csv')
    old_lam = pd.read_csv(O / 'eigenvalues.csv')
    data = get()
    for sub in (3, 6):
        laws = ('local_M32', 'local_OU')
        store = {(k,r): [] for k in laws for r in radii}
        for day, x in data.groupby('day'):
            mask = x.S.notna().to_numpy()
            for law in laws:
                m, idx, _, scale, err, z0, dz, _, _, _ = setup(x, law, sub=sub)
                freq = rfftfreq(m, clock(x,'sw_mid_s')[0]/sub)
                ref, extra = response(freq, tabs[9])
                direct = z0 / ref
                np.testing.assert_allclose(direct * extra, dz, rtol=2e-10, atol=1e-12)
                for r in radii:
                    base, new = response(freq, tabs[r])
                    # Recombine the common direct filter with the appropriate propagation.
                    c0 = cov(direct * base, scale, idx[mask], err[mask], m)
                    c1 = cov(direct * (base + new), scale, idx[mask], err[mask], m)
                    lam = eigvalsh(c1, c0, check_finite=True)
                    assert min(lam) > 0
                    if r == 9 and sub == 3:
                        prior = old_lam.query('day == @day and scenario == @law').eigenvalue
                        np.testing.assert_allclose(lam, prior, rtol=1e-8, atol=1e-9)
                    store[law, r].append(lam)
                    spectra.append(pd.DataFrame(dict(radius=r, sub=sub, law=law,
                                                     day=day, eigenvalue=lam)))
            print('Finished', day, 'at grid', sub, flush=True)
        for r in radii:
            tab = tabs[r].query("branch == 'return'")
            pair = tab.query("order == 3")
            assert len(pair)==2
            d = {law: np.concatenate(store[law,r]) for law in laws}
            d['separate'] = np.concatenate(list(d.values()))
            for key, lam in d.items():
                cut, size, power, tail = cumulative_table(lam, n=1400, T=70)(1)
                check = cumulative_table(lam, n=3200, T=80)(1)
                assert abs(power-check[2])<1e-8 and abs(cut-check[0])<1e-7
                assert abs(size-.05) < 1e-9 and tail < 1e-12
                if r==9:
                    p = old.query('scenario==@key and samples_per_step==@sub').power.item()
                    assert abs(power-p)<1e-8
                rec = dict(radius=r, sub=sub, law=key, delay1=pair.delay_s.min(),
                           delay2=pair.delay_s.max(), pair=pair.rel.sum(), extra=tab.rel.sum(),
                           cut=cut, size=size, power=power, tail=tail,
                           quad_difference=power-check[2], **info(lam))
                assert power <= rec['power_cap']+1e-9
                summary.append(rec)
                print(r,sub,key,power,flush=True)
    out = pd.DataFrame(summary)
    out.to_csv(O / "radius_power.csv",index=False)
    pd.concat(spectra, ignore_index=True).to_csv(O / "radius_modes.csv",index=False)
    g = out.pivot(index=['radius','law'],columns='sub',values='power')
    print('Largest temporal refinement change:', abs(g[6]-g[3]).max())


if __name__ == '__main__':
    run()
