"""Shared pure-Python/NumPy/mpmath solvers for the 1D p-Laplacian on [0, L] and [0, inf).

Zero SciPy dependency: uses a precomputed regular p-sine table (via Gauss-Legendre
quadrature), a fixed-step 4th-order Runge-Kutta integrator in (theta, log_r), and a
safeguarded secant/bisection root finder.
"""

import math
import numpy as np
import mpmath as mp


def pi_p(p: float) -> float:
    """Half-period pi_p = 2 * pi / (p * sin(pi / p)) of the unit p-sine S_p."""
    return 2.0 * math.pi / (p * math.sin(math.pi / p))


class PSineTable:
    """High-accuracy evaluator for unit p-sine S_p(theta) and C_p(theta) = S_p'(theta).

    S_p solves (|S'|^{p-2} S')' + (p - 1) |S|^{p-2} S = 0 with S(0) = 0, S'(0) = 1,
    so |S|^p + |C|^p = 1 everywhere and S(theta + pi_p) = -S(theta), S(pi_p - theta) = S(theta).
    """

    def __init__(self, p: float, n_grid: int = 2048):
        self.p = float(p)
        self.half_period = pi_p(self.p)
        self.q_half = 0.5 * self.half_period
        if abs(self.p - 2.0) < 1e-14:
            self._is_two = True
            return
        self._is_two = False

        # Build uniform grid in theta on [0, q_half] by inverting theta(S) once via Newton/bisection
        # using a fine precomputed (S, theta) curve, giving O(1) index lookup without searchsorted!
        u = np.linspace(0.0, 1.0, 4097)
        t_u = 0.5 * (1.0 - np.cos(math.pi * u))
        S_raw = np.sin(0.5 * math.pi * t_u)
        S_raw[0], S_raw[-1] = 0.0, 1.0
        gx, gw = np.polynomial.legendre.leggauss(32)
        thetas_raw = np.zeros_like(S_raw)
        s_mid = 0.5 ** (1.0 / self.p)
        q_exp = self.p / (self.p - 1.0)
        for k in range(1, len(S_raw) - 1):
            s = S_raw[k]
            if s <= s_mid:
                ts = 0.5 * s * (gx + 1.0)
                dt = 0.5 * s * gw
                thetas_raw[k] = np.sum(np.power(1.0 - np.power(ts, self.p), -1.0 / self.p) * dt)
            else:
                ts1 = 0.5 * s_mid * (gx + 1.0)
                dt1 = 0.5 * s_mid * gw
                th1 = np.sum(np.power(1.0 - np.power(ts1, self.p), -1.0 / self.p) * dt1)
                u_hi = (1.0 - s_mid ** self.p) ** ((self.p - 1.0) / self.p)
                u_lo = max(0.0, 1.0 - s ** self.p) ** ((self.p - 1.0) / self.p)
                us = 0.5 * (u_hi - u_lo) * gx + 0.5 * (u_hi + u_lo)
                du = 0.5 * (u_hi - u_lo) * gw
                integrand = (1.0 / (self.p - 1.0)) * np.power(1.0 - np.power(us, q_exp), 1.0 / self.p - 1.0)
                thetas_raw[k] = th1 + np.sum(integrand * du)
        thetas_raw[-1] = self.q_half

        self.n_grid = n_grid
        self.dtheta = self.q_half / n_grid
        self.inv_dtheta = n_grid / self.q_half
        thetas_uni = np.linspace(0.0, self.q_half, n_grid + 1)
        S_uni = np.interp(thetas_uni, thetas_raw, S_raw)
        # Refine interior S_uni via 2 Newton steps using (1 - S^p)^(1/p) derivative?
        # Even simpler: cubic interp via local 4-pt on thetas_raw or 4097-pt linear -> 1e-9, OR one Newton step with GL!
        # Let's do 2 Newton steps using 16-pt GL on [0, s_mid] / [s_mid, s]: fast (< 0.05s) and 1e-14 accurate!
        gx16, gw16 = np.polynomial.legendre.leggauss(16)
        ts1 = 0.5 * s_mid * (gx16 + 1.0)
        th_mid = float(np.sum(np.power(1.0 - np.power(ts1, self.p), -1.0 / self.p) * (0.5 * s_mid * gw16)))
        u_hi_m = (1.0 - s_mid ** self.p) ** ((self.p - 1.0) / self.p)
        for k in range(1, n_grid):
            th_target = float(thetas_uni[k])
            s = float(S_uni[k])
            for _ in range(3):
                if s <= s_mid:
                    ts = 0.5 * s * (gx16 + 1.0)
                    th_cur = float(np.sum(np.power(1.0 - np.power(ts, self.p), -1.0 / self.p) * (0.5 * s * gw16)))
                else:
                    u_lo = max(0.0, 1.0 - s ** self.p) ** ((self.p - 1.0) / self.p)
                    us = 0.5 * (u_hi_m - u_lo) * gx16 + 0.5 * (u_hi_m + u_lo)
                    th_cur = th_mid + float(np.sum((1.0 / (self.p - 1.0)) * np.power(1.0 - np.power(us, q_exp), 1.0 / self.p - 1.0) * (0.5 * (u_hi_m - u_lo) * gw16)))
                deriv = (max(1e-15, 1.0 - s ** self.p)) ** (-1.0 / self.p)
                s = min(1.0 - 1e-15, max(1e-15, s - (th_cur - th_target) / deriv))
            S_uni[k] = s
        S_uni[0], S_uni[-1] = 0.0, 1.0
        C_uni = np.power(np.maximum(0.0, 1.0 - np.power(S_uni, self.p)), 1.0 / self.p)
        C_uni[0], C_uni[-1] = 1.0, 0.0
        self._S_list = S_uni.tolist()
        self._C_list = C_uni.tolist()

    def eval_sc(self, theta: float) -> tuple[float, float]:
        """Return (S_p(theta), C_p(theta)) for arbitrary real theta."""
        if self._is_two:
            return math.sin(theta), math.cos(theta)
        per = 2.0 * self.half_period
        t = theta % per
        if t > self.half_period:
            s, c = self._eval_half(t - self.half_period)
            return -s, -c
        return self._eval_half(t)

    def _eval_half(self, t: float) -> tuple[float, float]:
        if t <= self.q_half:
            s = self._interp_s(t)
            c = (max(0.0, 1.0 - s * s if self.p == 2.0 else 1.0 - abs(s) ** self.p)) ** (1.0 / self.p)
            return s, c
        s = self._interp_s(self.half_period - t)
        c = -((max(0.0, 1.0 - abs(s) ** self.p)) ** (1.0 / self.p))
        return s, c

    def _interp_s(self, t: float) -> float:
        if t <= 0.0:
            return 0.0
        if t >= self.q_half:
            return 1.0
        pos = t * self.inv_dtheta
        idx = int(pos)
        if idx >= self.n_grid:
            return 1.0
        tau = pos - idx
        s0 = self._S_list[idx]
        s1 = self._S_list[idx + 1]
        c0 = self._C_list[idx]
        c1 = self._C_list[idx + 1]
        h = self.dtheta
        h00 = (2.0 * tau - 3.0) * tau * tau + 1.0
        h10 = ((tau - 2.0) * tau + 1.0) * tau
        h01 = (-2.0 * tau + 3.0) * tau * tau
        h11 = (tau - 1.0) * tau * tau
        val = h00 * s0 + h10 * h * c0 + h01 * s1 + h11 * h * c1
        if val < 0.0:
            return 0.0
        if val > 1.0:
            return 1.0
        return val


def brent_root(fn, a: float, b: float, tol: float = 1e-11, max_iter: int = 120) -> float:
    """Safeguarded secant/bisection hybrid root finder on [a, b]."""
    fa = fn(a)
    fb = fn(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0.0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")
    lo, hi = a, b
    flo, fhi = fa, fb
    prev_x, prev_f = lo, flo
    cur_x, cur_f = hi, fhi
    for _ in range(max_iter):
        if abs(hi - lo) <= tol * max(1.0, abs(0.5 * (lo + hi))):
            return 0.5 * (lo + hi)
        use_secant = False
        if abs(cur_f - prev_f) > 1e-18:
            sec = cur_x - cur_f * (cur_x - prev_x) / (cur_f - prev_f)
            margin = 0.05 * (hi - lo)
            if lo + margin < sec < hi - margin:
                x_new = sec
                use_secant = True
        if not use_secant:
            x_new = 0.5 * (lo + hi)
        f_new = fn(x_new)
        if f_new == 0.0:
            return x_new
        prev_x, prev_f = cur_x, cur_f
        cur_x, cur_f = x_new, f_new
        if flo * f_new < 0.0:
            hi, fhi = x_new, f_new
        else:
            lo, flo = x_new, f_new
    raise RuntimeError(f"Root finder failed to converge in {max_iter} iterations (bracket [{lo}, {hi}])")


def shoot_angle(p: float, V_fn, lam: float, L: float, bc: str = "D",
                table: PSineTable | None = None, n_steps: int | None = None) -> float:
    """Integrate the regular p-Prüfer angle theta(x) from 0 to L and return theta(L)."""
    if table is None:
        table = PSineTable(p)
    theta0 = 0.0 if bc == "D" else table.q_half
    if n_steps is None:
        v_max = max(abs(V_fn(0.0)), abs(V_fn(0.5 * L)), abs(V_fn(L)), abs(lam))
        stiff = L * v_max / max(0.15, p - 1.0)
        n_steps = max(600, min(6000, int(1.5 * stiff) + 400))

    if table._is_two:
        def rhs(x, y):
            s = math.sin(float(y[0]))
            sp = s * s
            return [1.0 - sp + (lam - V_fn(x)) * sp]
    else:
        inv_pm1 = 1.0 / (p - 1.0)
        def rhs(x, y):
            s, _ = table.eval_sc(float(y[0]))
            sp = abs(s) ** p
            return [1.0 - sp + (lam - V_fn(x)) * inv_pm1 * sp]

    h = L / n_steps
    th = theta0
    x = 0.0
    for _ in range(n_steps):
        k1 = rhs(x, [th])[0]
        k2 = rhs(x + 0.5 * h, [th + 0.5 * h * k1])[0]
        k3 = rhs(x + 0.5 * h, [th + 0.5 * h * k2])[0]
        k4 = rhs(x + h, [th + h * k3])[0]
        th = th + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        x += h
    return float(th)


def solve_eigenvalue_p(p: float, V_fn, L: float, mode_k: int = 1, bc: str = "D",
                       table: PSineTable | None = None, lam_hi_init: float = 40.0,
                       tol: float = 1e-11) -> float:
    """Find the mode_k-th (1-indexed: 1 or 2) Dirichlet-right eigenvalue on [0, L]."""
    if table is None:
        table = PSineTable(p)
    target = mode_k * table.half_period

    def f(lam):
        return shoot_angle(p, V_fn, lam, L, bc=bc, table=table) - target

    lo = 1e-6
    flo = f(lo)
    hi = lam_hi_init
    while f(hi) <= 0.0:
        hi *= 2.0
        if hi > 1e6:
            raise RuntimeError("Failed to bracket eigenvalue")
    # Also tighten lo if flo > 0
    while flo > 0.0 and lo > 1e-12:
        lo *= 0.1
        flo = f(lo)
    return brent_root(f, lo, hi, tol=tol)


def simpson_integral(y: np.ndarray, xs: np.ndarray) -> float:
    """Composite Simpson's rule on an odd-length uniform grid xs."""
    n = len(xs) - 1
    assert n >= 2 and n % 2 == 0
    h = float(xs[1] - xs[0])
    s = float(y[0] + y[-1] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2]))
    return s * h / 3.0


def rk4_integrate_grid(rhs, x0: float, x1: float, y0: np.ndarray, n_steps: int = 4000):
    """Fixed-step 4th-order Runge-Kutta integrator returning (xs, ys) on n_steps+1 uniform nodes."""
    xs = np.linspace(x0, x1, n_steps + 1)
    h = (x1 - x0) / n_steps
    ys = np.empty((n_steps + 1, len(y0)), dtype=float)
    y = np.array(y0, dtype=float)
    ys[0] = y
    for i in range(n_steps):
        x = float(xs[i])
        k1 = np.asarray(rhs(x, y), dtype=float)
        k2 = np.asarray(rhs(x + 0.5 * h, y + 0.5 * h * k1), dtype=float)
        k3 = np.asarray(rhs(x + 0.5 * h, y + 0.5 * h * k2), dtype=float)
        k4 = np.asarray(rhs(x + h, y + h * k3), dtype=float)
        y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        ys[i + 1] = y
    return xs, ys


def eval_eigenpair_on_grid(p: float, V_fn, lam: float, L: float, bc: str = "D",
                           n_grid: int = 3001, table: PSineTable | None = None):
    """Integrate (theta, log_r) for an eigenmode on [0, L] and return L^p-normalized (xs, u, up, |u'(L)|^p).

    Uses fixed-step RK4 on n_grid nodes in angle + log-amplitude variables so there is no
    turning-point singularity, no Holder step-collapse at p != 2, and no overflow.
    """
    if table is None:
        table = PSineTable(p)
    theta0 = 0.0 if bc == "D" else table.q_half

    def rhs(x, y):
        th = float(y[0])
        s, c = table.eval_sc(th)
        sp = abs(s) ** p
        cp = 1.0 - sp
        vx = V_fn(x)
        dth = cp + ((lam - vx) / (p - 1.0)) * sp
        phi_s = math.copysign(abs(s) ** (p - 1.0), s) if s != 0.0 else 0.0
        dlogr = (1.0 + (vx - lam) / (p - 1.0)) * c * phi_s
        return [dth, dlogr]

    n_steps = n_grid - 1
    if n_steps % 2 != 0:
        n_steps += 1
    xs, ys = rk4_integrate_grid(rhs, 0.0, L, np.array([theta0, 0.0]), n_steps=n_steps)
    thetas = ys[:, 0]
    logrs = ys[:, 1]

    # Subtract max(logrs) before exp to prevent any overflow on large L
    logrs_shift = logrs - np.max(logrs)
    rs = np.exp(logrs_shift)
    ss = np.empty(len(xs))
    cs = np.empty(len(xs))
    for i in range(len(xs)):
        ss[i], cs[i] = table.eval_sc(thetas[i])
    u_raw = rs * ss
    up_raw = rs * cs
    lp_norm = simpson_integral(np.abs(u_raw) ** p, xs) ** (1.0 / p)
    u = u_raw / lp_norm
    up = up_raw / lp_norm
    up_L_abs_p = float(abs(up[-1]) ** p)
    return xs, u, up, up_L_abs_p


def airy_constants_50() -> dict:
    """Compute 50-digit Airy zeros a_1, a_2, a'_1, a'_2 and exact ratio lower bounds."""
    mp.mp.dps = 60
    a1 = mp.findroot(mp.airyai, -2.338)
    a2 = mp.findroot(mp.airyai, -4.088)
    ap1 = mp.findroot(lambda t: mp.airyai(t, derivative=1), -1.019)
    ap2 = mp.findroot(lambda t: mp.airyai(t, derivative=1), -3.248)
    return {
        "a1": a1,
        "a2": a2,
        "ap1": ap1,
        "ap2": ap2,
        "ratio_D": abs(a2) / abs(a1),
        "ratio_N": abs(ap2) / abs(ap1),
    }
