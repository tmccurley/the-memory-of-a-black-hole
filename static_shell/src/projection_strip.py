"""Fixed-template projections and geometric support for a simultaneous strip.
No new timing scores or changes to the original injected-flare decisions.
"""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.special import ndtri
from rays import O, images, tc


def projections():
    profiles = pd.read_csv(O / "flare_profiles.csv")
    base = pd.read_csv(O / "flare_blocks.csv").query("key=='S'").set_index(["day", "block"])
    rows = []
    for (day, block), z in profiles.loc[profiles.keep].groupby(["day", "block"]):
        t = z.local_s.to_numpy()
        t = (t - t.mean()) / np.ptp(t)
        f = z[["vacuum", "shell"]].to_numpy()
        assert len(t) == base.loc[(day, block), "n"]
        last = np.inf
        for degree in (-1, 0, 1, 2):
            # Degree -1 denotes no fitted additive terms.
            rank = degree + 1
            v = f
            if rank:
                design = np.vander(t, rank, increasing=True)
                assert np.linalg.matrix_rank(design) == rank
                v = f - design @ (np.linalg.pinv(design) @ f)
                np.testing.assert_allclose(design.T @ v, 0, atol=1e-9)
            length = np.linalg.norm(v, axis=0)
            u = v / length
            delta = u[:, 1] - u[:, 0]
            half_sine = np.linalg.norm(delta) / 2
            q = delta / np.linalg.norm(delta)
            angle = np.rad2deg(2 * np.arcsin(half_sine))
            margin = length * half_sine
            np.testing.assert_allclose(q @ f, [-margin[0], margin[1]], atol=1e-9, rtol=1e-9)
            delta_norm = np.linalg.norm(v[:, 1] - v[:, 0])
            assert delta_norm <= last + 1.e-11
            last = delta_norm
            if degree == 2:
                prior = base.loc[(day, block)]
                np.testing.assert_allclose([angle, *margin],
                    prior[["angle","margin0","margin1"]].to_numpy(float), atol=1e-8, rtol=0)
            # Independent N(0,sigma^2) errors only. Templates have a 100 microJy direct peak.
            rows.append(dict(day=day, block=block, n=len(t), degree=degree, retained_dim=len(t)-rank,
                norm0_uJy=length[0], norm1_uJy=length[1], diff_norm_uJy=delta_norm, theta_deg=angle,
                margin0_uJy=margin[0], margin1_uJy=margin[1],
                peak_sigma_95=100 * ndtri(.95) / margin.min()))
    table = pd.DataFrame(rows)
    assert len(table)==96
    table.to_csv(O / "projection.csv", index=False)
    print(table.groupby("degree").median(numeric_only=True).to_string())


@lru_cache(None)
def paths(beta_deg, nodes):
    """Direct ray and order-three returns on the same radial reference clock."""
    z = images(Rs=9, deg=beta_deg, n=nodes, limit=3)
    direct = z[z.order == 0]
    extra = z.query("branch=='return' and order==3").sort_values("b")
    assert len(direct)==1 and list(extra.side)==["inner", "outer"]
    sel = pd.concat([direct, extra], ignore_index=True)
    assert max(abs(sel.fermat)) < 1e-5
    # delay_s in the original images table subtracts a different direct time at
    # every angle. T instead subtracts the radial flight at fixed source radius.
    return sel["T"].to_numpy()*tc, sel.b.to_numpy()*tc


def spans():
    x, w = np.polynomial.legendre.leggauss(8)
    rows = []
    for half in (0,1,5,10):
        lo, hi = 90-half, 90+half
        t0, _ = paths(90, 96)
        def endpoints(n):
            left, _ = paths(lo, n)
            right, _ = paths(hi, n)
            return np.array([left, right]) - t0[0]
        edge = endpoints(96)
        ref = endpoints(180)
        err = np.max(abs(edge-ref))
        assert err < 1e-6
        # phi_0=beta, phi_3=4*pi-beta and dT/dphi=b. Check endpoint
        # differences by Gaussian integration of the impact parameters.
        integ = np.deg2rad(half) * w @ np.array([paths(90+half*q, 96)[1] for q in x])
        width = (edge[1]-edge[0]) * np.array([1,-1,-1])
        deriv_err = np.max(abs(integ-width))
        assert deriv_err < 1e-6
        assert np.all(edge[:,2]>edge[:,1])
        first = edge[1,1]
        last = edge[0,2]
        rows.append(dict(center_deg=90, half_deg=half, direct_span_s=width[0],
            inner_start_s=first, inner_end_s=edge[0,1], outer_start_s=edge[1,2], outer_end_s=last,
            inner_span_s=width[1], outer_span_s=width[2], pair_span_s=last-first,
            edge_check_s=err, derivative_check_s=deriv_err))
    df = pd.DataFrame(rows)
    df.to_csv(O / "strip_times.csv",index=False)
    print(df.to_string(index=False))


if __name__=='__main__':
    projections()
    spans()
