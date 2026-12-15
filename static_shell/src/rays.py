"""Transparent static spacetime, exact spherical lens equation for a point flash.
All internal radii, times and impact parameters in CENTRAL geometrical masses."""

import numpy as np, pandas as pd
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from numpy.polynomial.legendre import leggauss
from functools import lru_cache

P = Path(__file__).resolve().parents[1]
O = P / "results"
O.mkdir(exist_ok=True)
GMs = 4.92549094764e-6
mass = 4297000


def static(step=0.003, tol=3e-13):
    x, w = leggauss(5)

    def deriv(r, y):
        m, h = y
        a = 4 / r
        d = max(h - a, 0) / 2
        p = a + (1 + x) * d
        c = 10 * np.pi**2 * r * d * w * (1 - p / h) * (p**2 - a * a)
        rho = c @ (p**2)
        pr = c @ (p**2 - a * a) / 4
        return 4 * np.pi * r * r * rho, -h * (m + 4 * np.pi * r**3 * pr) / (r * (r - 2 * m))

    def end(r, y):
        return y[1] - 4 / r

    end.terminal = True
    end.direction = -1
    z = solve_ivp(
        deriv,
        [4, 6],
        [1, 1],
        rtol=tol,
        atol=2.0e-15,
        max_step=step,
        method="DOP853",
        dense_output=True,
        events=end,
    )
    R = z.t_events[0][0]
    m, h = z.y_events[0][0]
    E = h * np.sqrt(1 - 2 * m / R)
    return R, m, E, z.sol


R, M, E, sol = static()
k = E * np.sqrt(2)
bi = 3 * np.sqrt(3) / k
bo = 3 * np.sqrt(3) * M
tc = mass * GMs / M


def met(r):
    x, h = sol(r)
    A = (E / h) ** 2
    return A, np.sqrt(A / (1 - 2 * x / r))


@lru_cache(None)
def quad(n):
    x, w = leggauss(n)
    u = (1 + x) / 2
    y = 4 + u * (R - 4)
    a, b = met(y)
    return u, 0.5 * w, y, a, b


def ray(imp, branch, rs, n=96):
    u, w, y, A, B = quad(n)
    # All use outward leg from rs to infinity. Its time relative to radial flight.
    # x=rs/r=1-u^2 to regularize near tangency.
    x = 1 - u**2
    h = np.sqrt(1 - (1 - 2 * M * x / rs) * (imp * x / rs) ** 2)
    phi = (w @ (2 * u / h)) * imp / rs
    dt = (w @ (2 * u / (h * (1 + h)))) * imp**2 / rs
    if branch == "direct":
        return phi, dt

    def turn(mu, C, top):
        # vacuum time lapse C sqrt(F); outer turning root by depressed cubic.
        a = imp * C
        r0 = 2 * a / np.sqrt(3) * np.cos(np.arccos(-3 * np.sqrt(3) * mu / a) / 3)
        r = r0 + (top - r0) * u**2
        g = 2 * np.sqrt((top - r0) * r**3 / (r * r + r * r0 + r0 * r0 - a * a))
        return C * imp * (w @ (g / r**2)), w @ (g / (C * (1 - 2 * mu / r)))

    if branch == "outer":
        ph, t = turn(M, 1, rs)
        return phi + 2 * ph, dt + 2 * t
    assert branch == "return" and bi < imp < bo
    ph, t = turn(1, k, 4)
    gg = (R - 4) * B / np.sqrt(1 - A * (imp / y) ** 2)
    ph += imp * (w @ (gg / y**2))
    t += w @ (gg / A)
    # Resolve the outer barrier on both sides with a sinh transform.
    rc = 3 * M
    scale = rc * np.sqrt((1 - (imp / bo) ** 2) / 3)
    for edge in [R, rs]:
        q = np.arcsinh((edge - rc) / scale)
        r = rc + scale * np.sinh(q * u)
        f = 1 - 2 * M / r
        # 1-27M^2 F/r^2=(r-3M)^2(r+6M)/r^3
        den = np.sqrt((1 - (imp / bo) ** 2) + (imp / bo) ** 2 * (r - rc) ** 2 * (r + 6 * M) / r**3)
        g = abs(q) * scale * np.cosh(q * u) / den
        ph += imp * (w @ (g / r**2))
        t += w @ (g / f)
    return phi + 2 * ph, dt + 2 * t


def images(Rs=9, deg=90, n=96, limit=8):
    rs = Rs * M
    a = deg * np.pi / 180
    maxb = rs / np.sqrt(1 - 2 * M / rs)

    def ang(b, j):
        return ray(b, j, rs, n)[0]

    split = minimize_scalar(
        lambda b: ang(b, "return"), bounds=(bi, bo), method="bounded", options=dict(xatol=1.0e-11)
    )
    tang = ang(maxb, "direct")
    roots = []

    # impact parameter, distance to endpoints for local 5-point derivative
    def add(branch, lo, hi, side, index, psi):
        ff = lambda b: ang(b, branch) - psi
        if ff(lo) * ff(hi) > 0:
            return
        v = brentq(ff, lo, hi, xtol=2.0e-14)
        p, t = ray(v, branch, rs, n)
        step = min(1.0e-4 * v, 0.003 * min(v - lo, hi - v))
        (d, dt) = (
            np.array(ray(v - 2 * step, branch, rs, n))
            - 8 * np.array(ray(v - step, branch, rs, n))
            + 8 * np.array(ray(v + step, branch, rs, n))
            - np.array(ray(v + 2 * step, branch, rs, n))
        ) / (12 * step)
        jac = v / (maxb**2 * np.sqrt(1 - (v / maxb) ** 2) * np.sin(a) * abs(d))
        roots.append(
            dict(
                radius=Rs,
                angle=deg,
                order=index,
                branch=branch,
                side=side,
                b=v,
                b_over_adm=v / M,
                phi=p,
                error_rad=p - psi,
                T=t,
                weight=jac,
                dphi_db=d,
                fermat=dt / d / v - 1,
                minimum=split.fun,
                bmin=split.x,
            )
        )

    for j in range(limit + 1):
        psi = j * np.pi + (a if j % 2 == 0 else np.pi - a)
        edge = maxb * (1 - 1.0e-12)
        if psi < tang:
            add("direct", 1.0e-8, edge, "out", j, psi)
        else:
            add("outer", bo + 1e-12, edge, "in", j, psi)
        if psi > split.fun:
            add("return", bi + 1.0e-12, split.x, "inner", j, psi)
            add("return", split.x, bo - 1.0e-12, "outer", j, psi)
    z = pd.DataFrame(roots)
    z["delay_s"] = (z["T"] - z["T"].iloc[0]) * tc
    z["rel"] = z.weight / z.weight.iloc[0]
    return z


def main():
    q = images()
    print(R, M, E, k, bi, bo, tc, bi / bo - 1)
    print(
        q[
            ["branch", "side", "order", "b", "phi", "delay_s", "rel", "error_rad", "fermat"]
        ].to_string(index=False)
    )
    print("minimum phi", q.minimum.iloc[0])
    alt = images(n=180)
    assert len(q) == len(alt)
    z = pd.concat([q, images(6), images(12), images(9, 60), images(9, 120)], ignore_index=True)
    z.to_csv(O / "images.csv", index=False)
    check = q[["order", "side", "branch"]].copy()
    check["delay_err_s"] = abs(q.delay_s - alt.delay_s)
    check["weight_err"] = abs(q.rel - alt.rel)
    check.to_csv(O / "rays_check.csv", index=False)
    print(check[["delay_err_s", "weight_err"]].max())
    print(z[z.branch == "return"].groupby(["radius", "angle"]).rel.sum())
    uu = np.linspace(2.001, 8 * M, 2200)
    aa = np.where(uu < 4, k * k * (1 - 2 / uu), 1 - 2 * M / uu)
    sel = (uu >= 4) & (uu <= R)
    aa[sel] = met(uu[sel])[0]
    pd.DataFrame(dict(r=uu, A=aa, barrier=aa / uu**2)).to_csv(O / "metric.csv", index=False)
    pd.DataFrame(
        [
            dict(
                outer=R,
                adm=M,
                E0=E,
                k=k,
                bi=bi,
                bo=bo,
                shift=bi / bo - 1,
                theta_inner_diam=2 * bi / M * 5.125,
                theta_outer_diam=2 * bo / M * 5.125,
                central_s=tc,
                total_s=tc * M,
                central_solar=mass / M,
                shell_solar=mass * (1 - 1 / M),
            )
        ]
    ).to_csv(O / "scales.csv", index=False)


if __name__ == "__main__":
    main()
