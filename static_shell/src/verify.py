"""Reference and physical checks. Run with the saved and regenerated result directories."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

a, b = map(Path, sys.argv[1:3])
files = sorted(v.name for v in a.glob("*.csv"))
assert len(files) == 33 and files == sorted(v.name for v in b.glob("*.csv"))
for f in files:
    x, y = [pd.read_csv(d / f) for d in (a, b)]
    pd.testing.assert_frame_equal(x, y, rtol=1.0e-6, atol=2.0e-7, check_dtype=False)


def read(key):
    return pd.read_csv(b / (key + ".csv"))


z = read("images").query("radius==9 and angle==90")
assert len(z) == 21 and np.max(np.abs(z[z.rel > 1.0e-5].fermat)) < 1.0e-5
r = z.query("branch=='return' and order==3")
assert abs(r.rel.sum() - 0.010320858) < 1.0e-8 and abs(r.delay_s.mean() - 1252.22) < 0.01
assert abs(z.query("order==1").delay_s.item() - 520.515) < 0.001
d = read("measurements").query("key=='S'")
assert d.n.sum() == 4834 and d.nD.sum() == 4722
assert abs(d["return"].mean() - 0.02543727) < 1.0e-7
q = read("grid_check")
v = q.pivot(index="scenario", columns="samples_per_step", values="power")
assert (v[3] - v[6]).abs().max() < 2e-5
p = read("power_curve").query("copies==1")
assert np.max(abs(p["size"] - 0.05)) < 1.0e-9
assert np.max(abs(p.power - p.sim_power).dropna()) < 0.01
assert np.all(p.power_grid_difference.abs() < 1.0e-8)
u = read("april7").query("key=='ratio'").iloc[0]
assert u.invalid == 5 and np.allclose(
    [u.estimate, u.low, u.high], [0.407769, 0.348936, 0.579020], atol=1.0e-6
)
g = read("flare_blocks")
both = (g.base < g.margin0) & (g.base > -g.margin1)
assert np.allclose(0.5 + 0.5 * both, g.correct)
assert both[g.key == "S"].sum() == 0 and both[g.key == "T"].sum() == 17

# Equal weights apply to dates, not to all blocks pooled together.
g = g.assign(both=both)
by_date = g.groupby(["key","day"]).agg({"both":"sum","correct":"mean","n":"sum"})
assert list(by_date.loc["S","both"]) == [0,0,0]
assert list(by_date.loc["T","both"]) == [4,7,6]
np.testing.assert_allclose(by_date.groupby(level=0).correct.mean(), [.5,23/27])
assert (by_date.groupby(level=0).n.sum()==4506).all()
geo = read('scales').iloc[0]
assert abs((1-(geo.bi/geo.bo)**2)-0.128293) < 1.e-6
tbl = read("radius_power")
spec = read("radius_modes")
curves = tbl.pivot(index=["radius","law"],columns="sub",values="power")
assert len(curves)==9 and (curves[6]-curves[3]).abs().max()<4e-5
assert (tbl.quad_difference.abs()<1.e-8).all() and (abs(tbl["size"]-.05)<1.e-9).all()
for (rad, sub), chunk in tbl.groupby(["radius","sub"]):
    subset = spec[(spec.radius==rad)&(spec["sub"]==sub)]
    assert len(subset)==9668 and subset.eigenvalue.min()>0
    sample = chunk.set_index("law")
    for law, row in sample.iterrows():
        modes = subset if law=="separate" else subset[subset.law==law]
        eig = modes.eigenvalue.to_numpy()
        assert len(eig)==row.n and len(modes.day.unique())==3
        assert abs(row.KL - .5*sum(eig-1-np.log(eig))) < 1.e-9
    assert sample.loc["separate","power"] > sample.drop("separate").power.max()
    assert abs(sample.loc["separate","KL"]-sample.drop("separate").KL.sum()) < 1.e-9
primary = tbl[tbl["sub"]==3].pivot(index="radius",columns="law",values="power")
np.testing.assert_allclose(primary[["local_M32","local_OU","separate"]]*100,
    [[23.94,29.66,42.37],[13.76,16.51,21.91],[10.46,11.97,15.00]],rtol=0,atol=.005)
proj = read("projection")
assert len(proj)==96 and (proj.retained_dim==proj.n-proj.degree-1).all()
pm = proj.groupby("degree").median(numeric_only=True).loc[[-1,2]]
np.testing.assert_allclose(pm.theta_deg,[.592973,.658916],rtol=0,atol=1e-6)
np.testing.assert_allclose(pm.margin1_uJy,[1.249331,1.146309],rtol=0,atol=1e-6)
np.testing.assert_allclose(pm.peak_sigma_95,[131.666291,143.508374],rtol=0,atol=1e-5)
st = read("strip_times")
np.testing.assert_allclose(st.pair_span_s,[1.376961,5.059833,19.800745,38.248339],rtol=0,atol=1e-6)
assert max(st.edge_check_s.max(),st.derivative_check_s.max())<1e-6
assert (st.inner_end_s[1:]>st.outer_start_s[1:]).all()
assert abs(read("fold").query("radius==9").inclination_at_first_crossing.item()-29.69)<.001
print(len(files),"CSV files compared. Geometry, timing, likelihood, transfer, paired-flare, radius, projection and strip checks passed.")
print("Maximum absolute probability change on temporal refinement:",(curves[6]-curves[3]).abs().max())
