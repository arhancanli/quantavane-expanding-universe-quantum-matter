"""Numbers of the paper "How fast can a nonsingular universe with quantum fields expand?"
Plain Python, no packages. Parts: W window, P moving windows, E expansion of the modes, L lattices and lower bounds,
F the two flat universes, C the closed universe, T the table, D free fields with the numbers of components of the Standard Model,
M the same with masses, U dust, R the radiation universe.
A line "control" is a wrong number or formula that has to be rejected. No step of a proof rests on this program.
"""
from fractions import Fraction as Fr
from math import pi, sqrt, log, exp, sinh, cosh, sin
import sys
bad = []
def check(name, ok, text=''):
    print('%-7s %-3s %s' % ('ok' if ok else 'FAILED', name, text))
    if not ok: bad.append(name)
def control(name, accepted, text=''):
    print('%-7s %-3s control rejected: %s' % ('ok' if not accepted else 'FAILED', name, text))
    if accepted: bad.append(name)
def near(a, b, rel): return abs(a - b) <= rel * abs(b)

# ---------- W: the window chi(v) = 630^(1/2) (1/4 - v^2)^2, exact ----------
def mul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i + j] += a * b
    return r
def der(p): return [k * p[k] for k in range(1, len(p))]
def integral(p):  # over [-1/2, 1/2]
    return sum(c * (Fr(1, 2) ** (k + 1) - Fr(-1, 2) ** (k + 1)) / (k + 1) for k, c in enumerate(p))
b = [Fr(1, 4), Fr(0), Fr(-1)]
c0 = mul(b, b); c1 = der(c0); c2 = der(c1)
norm = 630 * integral(mul(c0, c0)); second = 630 * integral(mul([Fr(0), Fr(0), Fr(1)], mul(c0, c0)))
d1 = 630 * integral(mul(c1, c1)); d2 = 630 * integral(mul(c2, c2))
check('W1', (norm, second, d1, d2) == (1, Fr(1, 44), 12, 504), 'integrals 1, 1/44, 12, 504')
B0 = 504 / (6 * pi)
check('W2', near(B0, 26.738, 1e-4), 'B_0 = 504/(6 pi) = %.4f' % B0)
# smallest value of |f''|^2 for |f| = 1 on an interval of length 1, clamped ends: z^4 with cos z cosh z = 1
from math import cos
lo, hi = 4.5, 5.0
for _ in range(80):
    m = (lo + hi) / 2
    if (cos(m) * cosh(m) - 1) * (cos(lo) * cosh(lo) - 1) > 0: lo = m
    else: hi = m
beam = lo ** 4
def admissible(value): return value >= beam
check('W3', admissible(504.0) and near(beam, 500.564, 1e-5), 'smallest possible value %.3f, best factor %.3f' % (beam, beam / (6 * pi)))
control('W4', admissible(495.0), '495 in the place of 504')

# ---------- P: moving windows, |p| <= 1/2 ----------
def simpson(f, n=400):
    h = 1.0 / n; s = f(-.5) + f(.5)
    for i in range(1, n): s += (4 if i % 2 else 2) * f(-.5 + i * h)
    return s * h / 3
val = lambda p, v: sum(float(c) * v ** k for k, c in enumerate(p))
def norms(p):
    def second_derivative_squared(v):
        g = sqrt(1 + p * v)
        return 630 * (g * val(c2, v) + 2 * p / (2 * g) * val(c1, v) - p * p / (4 * g ** 3) * val(c0, v)) ** 2
    return simpson(second_derivative_squared), simpson(lambda v: 630 * val(c0, v) ** 2 / (1 + p * v))
rows = [(p,) + norms(p) for p in (-.5, -.35, -.2, .1, .25, .4, .5)]
check('P1', all(n <= 504 * (1 + p * p / 15) for p, n, m in rows), 'second derivative, largest %.3f, bound %.3f' % (max(r[1] for r in rows), 504 * (1 + .25 / 15)))
check('P2', all(m <= 1 / (1 - p * p / 41) for p, n, m in rows), 'Cauchy-Schwarz factor')
control('P3', all(n <= 504 * (1 + p * p / 200) for p, n, m in rows), '1/200 in the place of 1/15')
s = 16 + 2 / 3 * sqrt(504) + .15 / 4 + (8 / 9) / 2 * sqrt(12)
check('P4', s <= 504 / 15, 'sum of the four terms %.2f <= %.2f' % (s, 504 / 15))
g4 = 1 - 1 / 164 - Fr(61, 120)
check('P5', float(g4) >= .485 and 1 / .485 <= 2.07, 'factor in Theorem 6: %.4f' % float(g4))

# ---------- E: expansion of the modes for the dust universe, y = w eta, Q = (1/2)/(1+y^2/4) ----------
def series_step(y, u, du, lam, h, order=44):
    # (1 + y^2/4) u'' = (1/2 - lam^2 (1 + y^2/4)) u, Taylor series at y
    A, Bq, C = 1 + y * y / 4, y / 2, .25
    a = [u, du]
    for n in range(order):
        t = (.5 - lam * lam * A) * a[n] - lam * lam * (Bq * (a[n - 1] if n >= 1 else 0) + C * (a[n - 2] if n >= 2 else 0))
        t -= Bq * (n + 1) * n * a[n + 1] + C * n * (n - 1) * a[n]
        a.append(t / (A * (n + 2) * (n + 1)))
    return sum(c * h ** k for k, c in enumerate(a)), sum(k * c * h ** (k - 1) for k, c in enumerate(a) if k)
def Q4(y):   # Q and derivatives 1 to 4
    A = 1 + y * y / 4; q = .5 / A
    return (q, -y / (4 * A ** 2), -1 / (4 * A ** 2) + y * y / (4 * A ** 3), 3 * y / (4 * A ** 3) - 3 * y ** 3 / (8 * A ** 4),
            3 / (4 * A ** 3) - 9 * y ** 2 / (4 * A ** 4) + 3 * y ** 4 / (4 * A ** 5))
def local(y, wrong=False):
    q, q1, q2 = Q4(y)[:3]; k = (y / 2) / (1 + y * y / 4)
    return k, k * k - q / 2, q2 / 8 - k * q1 / 2 + k * k * q / 2 - (0 if wrong else q * q / 8)
def rest(lam, wrong=False):
    y = -60.; q, q1, q2, q3, q4 = Q4(y)
    Y = (1 + q / (2 * lam ** 2) + (3 * q * q - q2) / (8 * lam ** 4)) / (2 * lam)
    Y1 = (q1 / (2 * lam ** 2) + (6 * q * q1 - q3) / (8 * lam ** 4)) / (2 * lam)
    u = complex(sqrt(Y)); du = (Y1 / 2 - .5j) / Y * u
    out = []; n = 0
    while y < 3 - 1e-9:
        u, du = series_step(y, u, du, lam, .25); n += 1; y = -60 + n * .25
        if y in (0., 1., 3.):
            k, a0, a2 = local(y, wrong)
            out.append(2 * lam * abs(du - k * u) ** 2 - lam ** 2 - a0 - a2 / lam ** 2)
    return out
r6, r12 = rest(6.), rest(12.)
ratio = [y / x for x, y in zip(r6, r12)]
check('E1', all(.04 < t < .09 for t in ratio), 'remainder falls like lambda^-4: ratios %s (1/16 = 0.0625)' % ' '.join('%.4f' % t for t in ratio))
w6, w12 = rest(6., True), rest(12., True)
ratio = [y / x for x, y in zip(w6, w12)]
control('E2', all(.04 < t < .09 for t in ratio), 'without the term -Q^2/8: ratios %s' % ' '.join('%.4f' % t for t in ratio))

# ---------- L: lattice sums, shortest vector 1 ----------
def th3(t): return 1 + 2 * sum(exp(-pi * k * k * t) for k in range(1, 40))
def th4(t): return 1 + 2 * sum((-1) ** k * exp(-pi * k * k * t) for k in range(1, 40))
def lattice_sum(theta, vol):   # pi^2 int_0^oo t (theta(t) - 1) dt; below t = c theta = t^(-3/2)/vol up to exponentially small terms
    c = .02; m = 4000; T = 9.; a = 0
    for i in range(m):
        t = c * (T / c) ** ((i + .5) / m); a += t * (theta(t) - 1) * t * log(T / c) / m
    return pi ** 2 * (a + 2 * sqrt(c) / vol - c * c / 2)
cub = lattice_sum(lambda t: th3(t) ** 3, 1.)
fcc = lattice_sum(lambda t: (th3(t / 2) ** 3 + th4(t / 2) ** 3) / 2, 2 / 2 ** 1.5)
R = 16; direct = 0.
for i in range(-R, R + 1):
    for j in range(-R, R + 1):
        for k in range(-R, R + 1):
            n2 = i * i + j * j + k * k
            if (i + j + k) % 2 == 0 and 0 < n2 <= R * R: direct += 4. / (n2 * n2)
direct += 4 * pi * (2 ** 1.5 / 2) / (R / sqrt(2))
check('L1', near(cub, 16.5323, 1e-5) and near(fcc, 25.338, 1e-4), 'sums of |n|^-4: cubic %.4f, face-centred %.4f' % (cub, fcc))
check('L2', near(direct, fcc, 2e-3), 'direct sum up to |n| = 11.3 with the integral as remainder: %.3f' % direct)
q_cub, q_fcc = cub / (2 * pi ** 2), fcc / (2 * pi ** 2)
fluid, dust = pi * q_fcc / 24, 27 * pi * q_fcc / 1536
check('L3', near(q_fcc, 1.2836, 2e-4) and near(q_cub, .83754, 1e-4), 'q = %.4f (cubic %.4f)' % (q_fcc, q_cub))
check('L4', near(fluid, .168, 1e-3) and near(dust, .0709, 1e-3), 'lower bounds: fluid %.4f, dust %.4f; factors in H: %.1f, %.1f' % (fluid, dust, sqrt(B0 / fluid), sqrt(B0 / dust)))

# ---------- F: flat universes, units w = 1 and 8 pi G = 3, quantum part -1/a^4 (energy), pressure one third ----------
def matter(a, a1, a2):   # a and its derivatives in conformal time; returns S_uu and rho + p of the rest, times a^4
    k1 = a * a2 - a1 * a1                                  # a^2 kappa'
    s = 1 - k1                                             # a^4 S_uu
    rp = 2. / 3 * (-(k1 - a1 * a1)) + 4. / 3               # a^4 (rho + p)
    return s, rp
ok = True
for i in range(-40, 41):
    y = i / 5.
    s, rp = matter(1 + y * y / 4, y / 2, .5); a = 1 + y * y / 4
    ok &= abs(s - a / 2) < 1e-9 * a and abs(rp - a) < 1e-9 * a * a   # dust of density a^-3: S_uu = rho/2, rho + p = rho
    s, rp = matter(cosh(y), sinh(y), cosh(y)); a = cosh(y)
    ok &= abs(s) < 1e-9 * a * a and abs(rp - 2. / 3 * a * a) < 1e-9 * a ** 4   # rho = a^-2, p = -rho/3
check('F1', ok, 'the rest is dust, or a fluid with p = -rho/3')
def turn(sign):   # is the rest free of negative S_uu when the quantum energy has this sign
    return all(sign - (a * .5 - (y / 2) ** 2) >= -1e-12 for y in [i / 5. for i in range(-40, 41)] for a in [1 + y * y / 4])
control('F2', turn(+0.), 'the dust bounce without the quantum fields')
best = max((x ** -3 - x ** -4, x) for x in [1 + i / 30000. for i in range(1, 60000)])
check('F3', near(best[0], 27 / 256., 1e-8) and near(best[1], 4 / 3., 1e-3), 'largest H^2 = 27/256 w^2 at a = 4/3')

# ---------- C: closed universe ----------
C2 = Fr(1, 20)
check('C1', (1 + C2) * (1 - 3 * C2) / 8 >= Fr(1, 9), 'm(m-4k^2)/8 >= 1/9 for C^2 <= 1/20: %.5f' % float((1 + C2) * (1 - 3 * C2) / 8))
check('C2', near(.5 / sqrt(15 * pi), .0728, 1e-3), 'H_max = %.4f (GNL)^(1/2)/A^2' % (.5 / sqrt(15 * pi)))
def coefficient(m, k2, n=4000.):   # coefficient of 1/n in n^2 (w + k2/w), w = (n^2 - m)^(1/2), written without cancellation
    w = sqrt(n * n - m); e = -m * m / (n * (w + n) ** 2) / 2 * n * n / n   # w - n + m/(2n) = -m^2/(2n (w+n)^2)
    return n * (n * n * (-m * m / (2 * n * (w + n) ** 2)) + k2 * n * n * (1 / w - 1 / n))
check('C3', near(coefficient(1.04, .03), -(1.04 * (1.04 - 4 * .03)) / 8, 1e-4), 'coefficient -(m(m-4k^2))/8')
control('C4', near(coefficient(1.04, .03), -(1.04 * (1.04 - 2 * .03)) / 8, 1e-4), '2 in the place of 4')
up = B0 * 1.618 / .15 ** 2; ul = B0 * .35
check('C5', near(up, 1923, 1e-3) and near(ul, 9.4, 1e-2), 'upper bound (%.0f + %.2f L)^(1/2); ratio %.1f for large L, %.1f for L = 70' % (up, ul, sqrt(ul) / .0728, sqrt(up + 70 * ul) / .0728 / sqrt(70)))

# ---------- T: table. One scalar field, eps = 0.15, c_3 = c_4 = 0, l_0 = l_P ----------
c, lP, MP, hc, yr = 299792458., 1.616255e-35, 1.220890e19, 1.973269804e-16, 3.15576e7
def one_plus_delta(r, l0=lP): return 1 + .618 + .15 ** 2 * .35 * abs(log(r / sqrt(2) / l0))
def window(H2, share=.1):   # H2 = H^2 - Lambda/3 in 1/m^2; solves B_0 (1+delta) l_P^2/r^4 = share H2
    r = 1e-10
    for _ in range(60): r = (B0 * one_plus_delta(r) * lP ** 2 / (share * H2)) ** .25
    return r
def arcoth(x): return .5 * log((x + 1) / (x - 1))
def hubble(T, g): return sqrt(8 * pi ** 3 * g / 90) * T * T / MP / hc    # 1/m, T in GeV
H0 = 2.18e-18 / c
rows = [('today, homogeneous', H0, .685 * H0 ** 2),
        ('last scattering', H0 * sqrt(.315 * 1091. ** 3 + 9.2e-5 * 1091. ** 4), 0.),
        ('1 MeV', hubble(1e-3, 10.75), 0.), ('100 GeV', hubble(100., 106.75), 0.),
        ('dust star at horizon', 1 / 2953.25, 0.)]
got = []
print('        start                 H [1/s]    1+delta  window r [m]  R_c [m]     T_F [GeV]  length [s]')
for name, H, lam in rows:
    r = window(H * H - lam); Rc = r / sqrt(.15); h = sqrt(lam + .1 * (H * H - lam)); tau = arcoth(H / h) / h / c
    TF = sqrt(1 / (6 * Rc) / hubble(1., 106.75)); got.append((r, Rc, TF, tau))
    print('        %-20s %10.3g  %7.3f  %10.3g  %10.3g  %10.3g  %10.3g' % (name, H * c, one_plus_delta(r), r, Rc, TF, tau))
want = [(3.09e-4, 7.98e-4, 171, 2.13e10 * yr), (1.51e-6, 3.90e-6, 2.45e3, 6.47e5 * yr), (4.1e-13, 1.05e-12, 4.7e6, 1.5), (2.3e-18, 5.9e-18, 2.0e9, 4.9e-11), (1.05e-15, 2.70e-15, None, 1.02e-5)]
check('T1', all(y is None or near(x, y, .03) for g, w in zip(got, want) for x, y in zip(g, w)), 'table of the paper')
control('T2', near((.1 * .315 * H0 ** 2 / lP ** 2) ** -.25, got[0][0], .03), 'today without the factor B_0 (1+delta)')
r = got[0][0]; t = 1 / (2 * hubble(got[0][2], 106.75) * c)
check('T3', near(t, 8e-12, .02) and near(r / c, 1.03e-12, .01), 'in the hot big bang R_c = 0.80 mm belongs to %.1f ps after the start; the window lasts %.2f ps' % (t * 1e12, r / c * 1e12))
half = window(.315 * H0 ** 2, .5) / sqrt(.15); hh = sqrt(.685 + .5 * .315) * H0
check('T4', near(half, 5.3e-4, .02) and near(arcoth(H0 / hh) / hh / c / yr, 2.5e10, .01), 'with one half in the place of one tenth: R_c = %.2g m, length %.2g years' % (half, arcoth(H0 / hh) / hh / c / yr))
ra = r
for _ in range(60): ra = (B0 * one_plus_delta(ra) * lP ** 2 / (.685 * H0 ** 2)) ** .25
check('T5', near(ra, 1.4e-4, .05), 'the quantum term equals the observed Lambda/3 for r = %.2g m' % ra)

# ---------- D: Corollary D2. Free fields without mass: 4 scalar fields, 12 vector fields (weight 2 each), 45 or 48 Weyl fields (weight 2/3 each)
# eps = 0.02, c_3 = c_4 = 0, l_0 = l_P. delta: scalar .01 + .35 eps^2 log, light .024 + .0181 eps^2 log, Dirac .023 + .0026 L_D ----------
def weights(weyl, r, light=2., spinor=2 / 3, flog=.0181):   # sum of the weights at small curvature, and the bound for eps = 0.02
    l = abs(log(r / sqrt(2) / lP)); LD = abs(log(r / sqrt(2) / lP) - .5772157) + 1 / pi; e2 = .02 ** 2
    small = 4 + 12 * light + weyl * spinor
    return small, 4 * (1.01 + .35 * e2 * l) + 12 * light * (1.024 + flog * e2 * l) + weyl * spinor * (1.023 + .0026 * LD)
for k, (weyl, flat, bound) in enumerate(((45, 1551, 1740), (48, 1604, 1805))):
    s0, s1 = weights(weyl, 1e-3)
    check('D%d' % (k + 1), abs(B0 * s0 - flat) < .5 and B0 * s1 <= bound, 'free fields, %d of them Weyl fields: %.1f at small curvature, at most %.1f for r^2 K <= 0.02, r = 1 mm' % (weyl, B0 * s0, B0 * s1))
control('D3', abs(B0 * weights(45, 1e-3, spinor=1.)[0] - 1551) < .5, 'a Weyl field counted like a scalar field')
control('D4', abs(B0 * weights(45, 1e-3, light=1.)[0] - 1551) < .5, 'a vector field counted like one scalar field')
control('D6', B0 * weights(45, 1e-3, flog=.35)[1] <= 1740 or B0 * weights(48, 1e-3, flog=.35)[1] <= 1805, 'the factor .35 of scalar fields in the place of .0181 for light')
def window_sm(weyl, H2, share=.1):
    r = 1e-4
    for _ in range(60): r = (B0 * weights(weyl, r)[1] * lP ** 2 / (share * H2)) ** .25
    return r
r6, r7 = window_sm(45, .315 * H0 ** 2), window_sm(48, .315 * H0 ** 2); Rc = r6 / sqrt(.02); TF = sqrt(1 / (6 * Rc) / hubble(1., 106.75))
check('D5', near(r6, 7.2e-4, .01) and near(r7, 7.3e-4, .01) and near(Rc, 5.1e-3, .01) and near(TF, 68, .01), 'one tenth of H^2 - Lambda/3 today: r = %.3g m (%.3g m with 48 Weyl fields), R_c = %.3g m, T = %.3g GeV' % (r6, r7, Rc, TF))

# ---------- M: Corollary D4. Free fields with masses: 1 scalar field, 3 massive vector fields, 9 fields like light, 21 (24) Dirac fields and 3 (0) Majorana fields
# eps = 0.02, c_3 = c_4 = 0, r = 1 mm. Scalar 1 + .09 (Theorem 10), vector 3 + .36, light 1.025, Dirac 1.211 + .027 + .0026 L_j ----------
def massive(dirac=22.5, q=1., vector=3., dvec=.36, kappa=1.211, r=1e-3, share=0.):   # share = 1 gives small curvature
    e = 1 - share; light = 1 + e * (.024 + .0181 * .02 ** 2 * abs(log(r / sqrt(2) / lP)))
    return (q + e * .09) + 3 * (vector * q + e * dvec) + 18 * light + 4 / 3 * dirac * (kappa + e * .027)
mev = lambda M, r: M * r / hc                      # M r for M in GeV, r in m
check('M1', mev(5.11e-4, 1e-3) > 2 and mev(80.37, 1e-3) > 4e14 and near(2 * hc / 1e-3 * 1e9, 3.95e-4, .01), '2/r = %.3g eV for r = 1 mm; M r = %.3g for the W, %.3g for the electron' % (2 * hc / 1e-3 * 1e9, mev(80.37, 1e-3), mev(5.11e-4, 1e-3)))
qw = 39.8 / mev(80.37, 1e-3)
for k, (args, bound) in enumerate(((dict(), 1786), (dict(q=qw), 1518), (dict(dirac=24.), 1852), (dict(dirac=24., q=qw), 1584), (dict(share=1.), 1721))):
    check('M%d' % (k + 2), bound - 2 <= B0 * massive(**args) <= bound, 'free fields with masses: %.1f <= %d' % (B0 * massive(**args), bound))
check('M7', B0 * 2 / 3 * .0026 <= .047 and B0 * 4 / 3 * .0026 <= .093 and 1.024 + .0181 * .02 ** 2 * abs(log(1e-3 / sqrt(2) / lP)) <= 1.025, 'neutrinos: factor %.4f of each logarithm for Majorana fields, %.4f for Dirac fields' % (B0 * 2 / 3 * .0026, B0 * 4 / 3 * .0026))
nu = 3 * log(2 * hc / 1e-3 / 1e-19); check('M8', 1788 < 1786 + .047 * nu <= 1789, 'three neutrino masses of 1e-10 eV: 1786 + %.2f' % (.047 * nu))
check('M9', near(massive(share=1., kappa=1.), 58, 1e-12), 'with kappa = 1 the weights at small curvature add up to 58, as without masses')
def allowed(value, args): return value - 2 <= B0 * massive(**args) <= value
control('M10', allowed(1786, dict(vector=2.)), 'a massive vector field counted like light, without the longitudinal mode')
control('M11', allowed(1786, dict(dvec=0.)), 'the massive vector fields without the correction .36')
control('M12', allowed(1786, dict(kappa=1.)), 'Dirac fields with a mass counted with kappa = 1')
control('M13', allowed(1786, dict(dirac=24.)), '24 Dirac fields')
rm = (B0 * massive() * lP ** 2 / (.05 * .315 * H0 ** 2)) ** .25; Rm = rm / sqrt(.02); TM = sqrt(1 / (6 * Rm) / hubble(1., 106.75))
hk = sqrt(.5 * .685 + .05 * .315); tm = arcoth(sqrt(.5) / hk) / (sqrt(.5) * hk) / H0 / c / yr
check('M14', near(rm, 8.6e-4, .01) and near(Rm, 6.1e-3, .01) and near(TM, 62, .01) and near(tm, 4.3e10, .01), 'row 7: r = %.3g m, R_c = %.3g m, T = %.3g GeV, %.3g years' % (rm, Rm, TM, tm))
control('M15', near(arcoth(1 / sqrt(.685 + .05 * .315)) / sqrt(.685 + .05 * .315) / H0 / c / yr, 4.3e10, .01), 'the length without the share of the mass term')

# ---------- U: dust, Theorem D5 and Corollary D6 (Section 9) ----------
def fall(rate2, two_beta, h2, n=4000):
    # int_0^1 da / F(a)^(1/2), F = rate2 + two_beta (1/a - 1) - h2 (1 - a^2), with a = sin(p)^2, midpoint rule; infinite if F <= 0 somewhere
    total = 0.
    for i in range(n):
        p = (i + .5) * pi / 2 / n; a = sin(p) ** 2; d = cos(p) ** 2
        F = rate2 + two_beta * d / a - h2 * d * (1 + a)
        if F <= 0: return float('inf')
        total += 2 * sin(p) * cos(p) / sqrt(F)
    return total * pi / 2 / n
C0 = 3 * B0 / (4 * pi)
check('U1', 3 * B0 <= 80.22 and C0 <= 6.39 and pi / 2 * sqrt(3 / (8 * pi)) <= .543, '3 B_0 = %.3f, 3 B_0/4 pi = %.4f, time at rest %.4f (G rho)^(-1/2)' % (3 * B0, C0, pi / 2 * sqrt(3 / (8 * pi))))
check('U2', near(fall(0., 1., 0.), pi / 2, 1e-6) and all(fall(0., 2., x) <= pi / 2 / sqrt(2 - 2 * x) for x in (.1, .3, .5, .8)), 'time from rest, integral against the bound (pi/2)(2 beta - 2 h^2)^(-1/2)')
check('U3', near(fall(1., 1e-9, .5), arcoth(sqrt(2.)) * sqrt(2.), 1e-3), 'for small density the time of Theorem 3')
def follow(rate, beta, h2, loss):   # a'' = -beta/a^2 + h2 a (classical) against y'' = the same - loss(t); largest y - a before one of them is small
    y = a = 1.; v = u = rate; dt = 1e-3; t = 0.; worst = -1.
    while t < 1.5 and min(a, y) > .1:
        v += dt * (-beta / y ** 2 + h2 * y - loss(t)); y += dt * v; u += dt * (-beta / a ** 2 + h2 * a); a += dt * u; t += dt
        worst = max(worst, y - a)
    return worst
runs = [(rate, h2) for rate in (-1., 0., .8) for h2 in (.05, .5, 2.)]
check('U4', all(follow(r0, .5, h2, lambda t: .3 * sin(3 * t) ** 2) <= 0 for r0, h2 in runs), 'comparison with the classical solution, nine starts, also with growing scale factor')
control('U5', all(follow(r0, .5, h2, lambda t: -.3 * sin(3 * t) ** 2) <= 0 for r0, h2 in runs), 'the comparison with the wrong sign of the shear term')
n4 = 1e18 * c * c / (hc * 1.602176634e-10)   # density 1e18 kg/m^3 in 1/m^4; hc is in GeV m
rs = 1e-15
for _ in range(60): rs = (C0 * one_plus_delta(rs) / (.1 * n4)) ** .25
beta = 4 * pi / 3 * lP ** 2 * n4; T0 = pi / 2 / sqrt(2 * beta) / c; T1 = T0 / sqrt(.9); top = 3 * (.15 / rs ** 2 + .1 * beta) / (4 * pi * lP ** 2) / n4 * 1e18
check('U6', near(rs, 2.6e-15, .02) and near(rs / sqrt(.15), 6.7e-15, .01) and near(T0, 6.6e-5, .01) and near(T1, 7.0e-5, .01) and near(top, 7e54, .05),
      'dust of 1e18 kg/m^3 at rest: r = %.3g m, R_c = %.3g m, classical %.3g s, bound %.3g s, regular up to %.2g kg/m^3' % (rs, rs / sqrt(.15), T0, T1, top))
def past(x): return fall(1., .315, .685 + x) / H0 / c / yr      # today, quantum term x H^2
def radius(x): return window(H0 ** 2, x) / sqrt(.15)
check('U7', near(past(0.), 1.38e10, .003) and near(past(.0315), 1.40e10, .003) and near(radius(.0315), 8.0e-4, .01), 'universe of today with dust: %.4g years, without quantum fields %.4g, R_c = %.3g m' % (past(.0315), past(0.), radius(.0315)))
check('U8', past(1.05) < 1e11 and past(1.06) == float('inf') and radius(1.05) <= 3.4e-4, 'finite up to 1.05 H^2: %.3g years, R_c = %.3g m' % (past(1.05), radius(1.05)))
control('U9', near(fall(1., 0., .685 + .0315) / H0 / c / yr, 1.40e10, .003), 'the same without the density of the dust')
check('U10', near(q_fcc / 16, .080, .005) and near(pi * q_fcc / 12, .336, 1e-3) and C0 / (q_fcc / 16) <= 80 and near((C0 / (q_fcc / 16)) ** .25, 3., .01), 'Corollary D6: %.4f, %.4f, factor %.1f in the density, %.2f in r' % (q_fcc / 16, pi * q_fcc / 12, C0 / (q_fcc / 16), (C0 / (q_fcc / 16)) ** .25))
control('U11', C0 / (q_cub / 16) <= 80, 'the cubic lattice in the place of the face-centred one')

# ---------- R: radiation universe a^2 = t, x = 1/(2t), K = 9/t^2, window r = 0.1212 t, units (GN)^(1/2) = 1 ----------
f = .1212
check('R1', 9 * f * f / (1 - f / 2) ** 2 <= .15, 'r^2 K = %.5f at the early end of the window' % (9 * f * f / (1 - f / 2) ** 2))
t = 1000.
for _ in range(60): t = sqrt(2 * B0 * one_plus_delta(f * t, 1.)) / (f * f / 2)
H = MP / (2 * t); TT = sqrt(H * MP / sqrt(8 * pi ** 3 * 106.75 / 90))
check('R2', near(t, 1.3e3, .03) and near(H, 5e15, .1) and near(TT, 6e16, .06), 'condition of Theorem 6 down to t = %.0f, H = %.2g GeV, T = %.2g GeV' % (t, H, TT))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT CHECKS FAILED ' + ' '.join(bad))
sys.exit(1 if bad else 0)
