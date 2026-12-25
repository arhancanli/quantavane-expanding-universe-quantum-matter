"""Checks for Section 8 and Appendix A of the paper (scalar fields with a mass). Plain Python 3.9 or newer, no packages.

Part 1  the numbers Delta(eps) and l(eps) of Theorem 10, upper bounds in decimal arithmetic rounded upward. Units: |curvature| K = 1,
        r = eps^(1/2), and the window is normalised to ||chi''|| = 1. A list a[0], a[1], ... holds bounds for |D^k f|/k!.
Part 2  three constants of the proof: sup x^(1/2)|J_1(x)|, int x^2 (1-x^2)^(-3/4) dx, and 63000/504 pi.
Part 3  the curvature part of the inequality, computed exactly in de Sitter space and in the static universe R x S^3, against
        the bounds of part 1.
Part 4  the bounce of a closed universe with a classical field at rest, which shows that the factor 4 pi G/3 is exact.
Part 5  the numbers in the text.
Lines with "control" are wrong formulas or numbers that have to be rejected.
The proofs use from this program only the upper bounds of parts 1 and 2. The last line is RESULT ALL CHECKS PASSED, or RESULT CHECKS FAILED
with exit code 1."""
import cmath, math, sys
from decimal import Decimal as D, Context, setcontext, localcontext, ROUND_CEILING, ROUND_FLOOR

UP, DN = Context(prec=28, rounding=ROUND_CEILING), Context(prec=28, rounding=ROUND_FLOOR)
setcontext(UP)
bad = 0


def check(name, cond):
    global bad
    bad += not cond
    print(("ok      " if cond else "FAILED  ") + name)


# ---------------------------------------------------------------- part 1
O, I = D(0), D(1)
PI_UP, PI_LO = D("3.141592653589793238462643384"), D("3.141592653589793238462643383")
ROOT2 = D("1.414213562373095048801688725")
BEAM = D("22.3732854")                                  # ||chi|| <= r^2 ||chi''||/BEAM (clamped beam, first eigenvalue 22.37328545)
ORDER = 6                                               # derivatives of the curvature that are bounded
TINY = 1 + D("1e-20")
C1, BETA = D("0.8258"), D("1.7481")                     # checked in part 2


def low(a, b): return DN.subtract(a, b)
def root(x): return x.sqrt()*TINY
def expo(x): return x.exp()*TINY
def fac(k): return D(math.factorial(k))
def mul(a, b, n): return [sum((a[i]*b[k-i] for i in range(k+1) if i < len(a) and k-i < len(b)), O) for k in range(n+1)]
def add(a, b): return [x+y for x, y in zip(a, b)]
def sc(c, a): return [c*x for x in a]
def der(a): return [(k+1)*a[k+1] for k in range(len(a)-1)]


def recip(n, order):                                    # 1/(1-n)
    d = low(I, n[0])
    assert d > 0
    g = [I/d]
    for k in range(1, order+1):
        g.append(g[0]*sum((n[i]*g[k-i] for i in range(1, k+1)), O))
    return g


def entire(q, coef, order, terms=22):                   # sum coef(j) q^j
    s = [2*coef(terms)] + [O]*order
    for j in range(terms-1, -1, -1):
        s = mul(s, q, order)
        s[0] += coef(j)
    return [v*TINY for v in s]


def cS(j): return I/fac(2*j+1)
def cW(j): return I/fac(2*j+2)


def curvature(r):                                       # [R_0] from [R_j]' = S [R_(j+1)] + (4+j)(r+z)[R_0] W [R_j], [R_j](0) = 1
    R = [[I] for _ in range(ORDER+1)]
    for k in range(ORDER):
        x = ([r, I] + [O]*ORDER)[:k+1]
        q = mul(mul(x, x, k), R[0], k)
        S, W = entire(q, cS, k), mul(mul(x, R[0], k), entire(q, cW, k), k)
        new = [(mul(S, R[j+1], k)[k] + (4+j)*mul(W, R[j], k)[k])/(k+1) for j in range(ORDER-k)]
        for j in range(ORDER-k):
            R[j].append(new[j])
    return R[0]


class Geo:
    """Bounds on |y| <= r in normal coordinates: metric, root of the van Vleck determinant, V0, V1, box V0 = Phi, box V1 = Phi_1."""
    def __init__(s, r):
        N = ORDER
        x = [r, I] + [O]*N
        q = mul(mul(x, x, N), curvature(r), N)
        S = entire(q, cS, N)
        s.S = S[0]
        n = [S[0]-1] + S[1:]
        inv1 = recip(n, N)
        s.inv = s.psi = mul(inv1, inv1, N)
        s.dens = mul(s.inv, s.inv, N)
        s.dlog, s.dinv = sc(D(4), mul(der(n), inv1, N-1)), der(s.inv)
        s.V0 = s.avg(mul(s.box(s.psi), s.psi, N-2), 1)
        s.F = s.box(s.V0)
        s.V1 = s.avg(mul(s.F, s.psi, N-4), 2)
        s.F1 = s.box(s.V1)

    def avg(s, H, a): return sc(I/2, mul(s.psi, [h/(k+a) for k, h in enumerate(H)], len(H)-1))

    def box(s, f):
        o = len(f)-3
        f1, f2 = der(f), der(der(f))
        return add(sc(D(4), mul(s.inv, f2, o)), mul(add(mul(s.dlog, s.inv, o), sc(D(4), s.dinv[:o+1])), f1, o))


def z4(t):
    """|Z_2(x,x')| <= z4 t^4 for every mass"""
    g, w = Geo(t), Geo(ROOT2*t)
    h = w.S*w.S - 1                                     # |g - eta|
    assert h < D("0.7")                                 # then the speed cp is below 1 + 2^(1/2), and |y| <= t on the double cone
    cp = root((1+h)/low(I, h))
    xp = 1 - DN.divide(I, 1+cp)
    p = g.psi[0]
    al = low(I, w.dens[0]*w.inv[0]-1)
    assert al > 0
    rate = max(mul(w.dens, w.inv, 1)[1]/al, w.dlog[0])  # growth of the energy, the mass term included
    e6 = w.dens[0]**2/al*expo(rate*t/2)*(4*PI_UP/3)*4/35/6
    cone = p*xp*xp/4
    c43 = expo(C1.ln()*4/3 - D(2).ln()*2/3 + D("1e-20"))
    bessel = p**3*c43*(4*PI_UP*BETA*2/5)/(4*PI_LO)
    tail = (g.V0[0]*p*p*PI_UP/3*xp**3*t*t + e6*g.F[0]*t**4)/(8*PI_LO)
    return g.F1[0]*(cone + bessel + tail), g


def psi_mixed(r):                                       # psi on the geodesic, mixed derivatives up to order 5: (1-n)^(-3/2)
    N = 5
    x = [r, D(2)] + [O]*N
    q = mul(mul(x, x, N), [I/fac(k) for k in range(N+1)], N)
    S = entire(q, cS, N)
    n = [S[0]-1] + S[1:]
    l1 = mul(der(n), recip(n, N), N-1)
    f = [expo(-(DN.ln(low(I, n[0])))*3/2)]
    for k in range(N):
        f.append(sum((l1[i]*f[k-i] for i in range(k+1)), O)*D(3)/2/(k+1))
    return f


def delta(eps):
    """(Delta(eps), l(eps), z4, part of psi, part of V0)"""
    r = root(eps)
    h = r/2
    n0, n1, n2 = r*r/BEAM, r/(2*PI_LO), I               # ||chi||, ||chi'||, ||chi''||
    G1 = lambda a, b: a*n1 + b*n0                       # ||(g chi)'|| for |g| <= a, |g'| <= b
    G2 = lambda a, b, c: a*n2 + 2*b*n1 + c*n0
    pw = lambda j: (h**j if j else I, (j*(h**(j-1) if j > 1 else I)) if j else O, D(2) if j == 2 else O)
    s1, s2 = (lambda j: G1(*pw(j)[:2])), (lambda j: G2(*pw(j)))     # ||(s^j chi)'||, ||(s^j chi)''||
    k1, k2 = G1(h, I), G2(h*h/2, h, I)
    f = psi_mixed(r)
    M = lambda i, j: fac(i)*fac(j)*f[i+j]

    def sup(j, i):                                      # derivatives of psi - 1 - c_0 (s-s')^2 at s = 0
        return M(j, i) if i+j >= 3 else M(j, 3-j)*h**(3-i-j)/fac(3-i-j)
    E2 = lambda j: G2(sup(j, 0), sup(j, 1), sup(j, 2))
    E1 = lambda j: sup(j, 0)*n2 + sup(j, 1)*n1
    F2, F1 = G2(M(3, 0), M(3, 1), M(3, 2)), M(3, 0)*n2 + M(3, 1)*n1
    q = I/4                                             # |c_0| <= K/4
    chi_p = lambda j: pw(j)[0]*n2 + pw(j)[1]*n1         # ||(s^j chi')'||
    psi = (q*(2*s2(2)*n2 + 2*s2(1)**2)/3 + D(4)/3*q*(s2(2)*n2 + 2*s2(1)*chi_p(1) + n2*chi_p(2))
           + D(2)/3*2*q*(s1(1)*n2 + n1*s2(1)) + 2*2*q*(s1(1)*n2 + n1*chi_p(1)))
    psi += (sum((s2(j)/fac(j)*E2(j) for j in range(3)), O) + r*k2*F2)/3
    psi += D(4)/3*(sum((s2(j)/fac(j)*E1(j) for j in range(3)), O) + r*k2*F1)
    psi += D(2)/3*(sum((s1(j)/fac(j)*E2(j+1) for j in range(2)), O) + r*k1*F2)
    psi += 2*(sum((s1(j)/fac(j)*E1(j+1) for j in range(2)), O) + r*k1*F1)
    z, g = z4(r)
    S2 = lambda c: sum((c[j]/fac(j)*s2(j) for j in range(3)), O) + r*c[3]*k2
    S1 = lambda c: sum((c[j]/fac(j)*s1(j) for j in range(2)), O) + r*c[2]*k1
    S0 = lambda c: (c[0] + r*c[1])*n0
    c = [2*fac(k)*g.V0[k] for k in range(5)]
    e = [4*fac(k)*g.V1[k] for k in range(3)]
    v0 = S2(c)*n0 + 2*S1(c)*n1 + 2*r*S2(c[1:])*n0 + 2*r*S1(c[1:])*n1
    v1 = r*S1(e)*n0 + r*e[0]*n0*n1/2 + r*e[1]*n0*n0/4 + D("0.40825")*r*r*e[1]*n0*n1/4
    zz = 2*z*(D("0.18899")*r**4*n1*n1 + 2*D("0.2582")*r**3*n0*n1 + 2*D("0.40825")*r*r*n0*n0)
    loc = g.F[0]*n0*n0/2
    return psi+v0+v1+zz+loc, 2*S1(c[1:])*n0 + 2*S0(c[1:])*n1 + S0(e)*n0, z, psi, v0


print("Part 1: the function Delta(eps) and the coefficient l(eps) of the logarithm")
bounds = {}
for e, lim, lcoef in (("0.01", "0.03", "0.0005"), ("0.02", "0.09", "0.002"), ("0.03", "0.17", "0.0055"),
                      ("0.04", "0.29", "0.012"), ("0.05", "0.47", "0.0225"), ("0.06", "0.75", "0.039")):
    b = bounds[float(e)] = delta(D(e))
    check("Delta(%s) = %.4f <= %s, l(%s) = %.5f <= %s   (psi %.4f, V0 %.4f, z4 %.0f)" % (e, b[0], lim, e, b[1], lcoef, b[3], b[4], b[2]),
          b[0] <= D(lim) and b[1] <= D(lcoef))
check("control: at eps = 0.08 the bound is above 1: %.2f" % delta(D("0.08"))[0], delta(D("0.08"))[0] > 1)

# ---------------------------------------------------------------- part 2
PREC = 90


def bessel_G(M, t):
    """G = m J_1(m t)/t with M = m^2 (any sign), and its first two derivatives in t"""
    y = t*t
    a, k, g, g1, g2 = M/2, 0, D(0), D(0), D(0)
    big = abs(a)
    while True:
        g += a
        if k: g1 += k*a
        if k > 1: g2 += k*(k-1)*a
        k += 1
        a = -a*M*y/(4*k*(k+1))
        big = max(big, abs(a))
        if k > 4 and abs(a)*k*k <= D(10)**(-PREC+5)*max(big, D(1)): break
    return g, 2*g1/t, (2*g1 + 4*g2)/y


def J01(x):                                             # J_0(x), J_1(x)
    a = b = s0 = s1 = D(1)
    k = 0
    while k < 5 or abs(a) > D(10)**(-PREC+5):
        k += 1
        a = -a*x*x/(4*k*k)
        b = -b*x*x/(4*k*(k+1))
        s0 += a
        s1 += b
    return s0, s1*x/2


print("Part 2: constants")
with localcontext() as ctx:
    ctx.prec, ctx.rounding = PREC, "ROUND_HALF_EVEN"
    lo, hi = D("1.9"), D("2.4")                         # first zero of x J_0 - J_1/2, that is, of the derivative of x^(1/2) J_1
    for _ in range(60):
        mid = (lo+hi)/2
        j0, j1 = J01(mid)
        lo, hi = (mid, hi) if mid*j0 - j1/2 > 0 else (lo, mid)
    top = float(lo.sqrt()*J01(lo)[1])
    grid = max(float((D(k)/20).sqrt()*abs(J01(D(k)/20)[1])) for k in range(1, 1000))
check("sup x^(1/2)|J_1(x)| = %.6f at x = %.4f, below 0.8258; no larger value on a grid up to x = 50" % (top, lo), top < 0.8258 and grid <= top)
check("control: the constant 0.82 is rejected", top > 0.82)
beta = math.gamma(1.5)*math.gamma(.25)/math.gamma(1.75)/2
check("int_0^1 x^2 (1-x^2)^(-3/4) dx = %.6f <= 1.7481" % beta, beta <= 1.7481)
check("(10 x 630^(1/2))^2/504 pi = %.3f <= 39.8" % (63000/(504*math.pi)), 63000/(504*math.pi) <= 39.8)


def flat(mr):
    """q(m r) of the text: the integral over u >= m of |(chi'')^(u)|^2 times the weight of the mass, r = 1; the part above the cut-off U is added as 10/(pi U), its leading term"""
    n, U, tot = 40000, 400.0, 0.0
    for i in range(n):
        u = mr + (i+.5)*U/n
        f = 2*630**.5*(2*math.sin(u/2)/u + 12*math.cos(u/2)/u**2 - 24*math.sin(u/2)/u**3)
        w = (u*math.sqrt(u*u-mr*mr)*(2*u*u-mr*mr) - mr**4*math.acosh(u/mr))/(2*u**4) if mr else 1.0
        tot += f*f*w*U/n
    return tot/(504*math.pi) + 10/(math.pi*(U+mr))


qs = {x: flat(x) for x in (0, 1, 5, 20, 60)}
check("flat factor q for m r = 0, 1, 5, 20, 60: " + ", ".join("%.3f" % v for v in qs.values()) + "; at most min(1, 39.8/(m r)), and 1 for m = 0",
      abs(qs[0]-1) < .001 and all(v <= min(1, 39.8/x) for x, v in qs.items() if x))

# ---------------------------------------------------------------- part 3
# Let F(t) be the boundary value of a function that is analytic for Im t < 0, F(-t) = conj F(t), with at most a logarithm at t = 0, and X even, real,
# X(0) = 1. Since (1/pi) int_0^oo e^(-i xi t) dxi = delta(t) - (i/pi) P(1/t),
#   Re (1/pi) int_0^oo dxi int e^(-i xi t) X F dt = lim_(d -> 0) { Re F(d) + (2/pi) int_d^oo X Im F dt/t }.
# Here F = -(d/dt)^2 of the two-point function on the geodesic minus the one of Minkowski space, and X(t) = int chi(s) chi(s+t) ds.
# Im F comes from the exact commutator function; Re F(d) from the expansion at t = 0 with psi = 1 + c2 t^2 + c4 t^4, V0 = v0 + v2 t^2, V1 = v1.
# The part -(v0/4 pi^2) (-(log it)'') of F gives v0 ||chi'||^2/8 pi^2, with ||chi'||^2 = 12/r^2.


def gauss(n):
    xs, ws = [], []
    for i in range(1, n+1):
        x = math.cos(math.pi*(i-.25)/(n+.5))
        for _ in range(50):
            p0, p1 = 1.0, x
            for k in range(2, n+1):
                p0, p1 = p1, ((2*k-1)*x*p1-(k-1)*p0)/k
            dp = n*(x*p1-p0)/(x*x-1)
            x, dx = x-p1/dp, p1/dp
            if abs(dx) < 1e-15: break
        xs.append((x+1)/2)
        ws.append(1/((1-x*x)*dp*dp))
    return xs, ws


xg, wg = gauss(12)
T, W = gauss(90)
win = lambda v: 630**.5*(.25-v*v)**2
XT = [sum(w*win(-.5+(1-t)*x)*win(-.5+(1-t)*x+t) for x, w in zip(xg, wg))*(1-t) for t in T]
EULER = 0.5772156649015329


def functional(values, F0, r, B):                       # values: Im F at the nodes r T; Im F(0) = F0; Re F(d) = (2 F0/pi) log d + B
    return 2/math.pi*(sum(w*(x*v-F0)/t for w, x, v, t in zip(W, XT, values, T)) + F0*math.log(r)) + B


def de_sitter_pair(M, t):                               # Im of the two-point function times 16 pi/(m^2-2): 2F1(a,b;2;-y), ab = m^2, a+b = 3; second derivative
    y, y1, y2 = ((t/2).exp()-(-t/2).exp())**2/4, (t.exp()-(-t).exp())/4, (t.exp()+(-t).exp())/4
    a, k, f1, f2, f0 = D(1), 0, D(0), D(0), D(1)
    big = D(1)
    while True:
        a = -a*(k*k+3*k+M)*y/((k+1)*(k+2))
        k += 1
        f0 += a
        f1 += k*a
        f2 += k*(k-1)*a
        big = max(big, abs(a))
        if k > 4 and abs(a)*k*k <= D(10)**(-PREC+5)*big: break
    return f0, f2/y**2*y1**2 + f1/y*y2


def psi_ds(t):                                          # (t/sinh t)^(3/2) and two derivatives
    sh, ch = (t.exp()-(-t).exp())/2, (t.exp()+(-t).exp())/2
    p = ((t/sh).ln()*3/2).exp()
    l, l1 = (1/t-ch/sh)*3/2, (-1/t**2+1/sh**2)*3/2
    return p, p*l, p*(l*l+l1)


def curved(eps, mr):
    """(psi part in de Sitter space, all curvature terms there, all curvature terms on R x S^3), relative to 504/(16 pi^2 r^4)"""
    r = math.sqrt(float(eps))
    M = D(mr)**2/D(eps)
    m2 = float(M)
    lam = .5*math.log(m2)-math.log(2)+EULER
    unit = 16*math.pi**2*r**4/504
    a, b, c = [], [], []
    for x in T:
        t = D(x)*D(eps).sqrt()
        g, g1, g2 = bessel_G(M, t)
        p, p1, p2 = psi_ds(t)
        a.append(float(-((p-1)*g2+2*p1*g1+p2*g))/(8*math.pi))
        b.append((-float((M-2)*de_sitter_pair(M, t)[1])/2+float(g2))/(8*math.pi))
        c.append(float(g2-bessel_G(M-1, t)[2])/(8*math.pi))
    c4, v0, v2, v1 = 19/480, 1, -29/120, 29/60
    Bpsi = c4/(2*math.pi**2) + m2/(16*math.pi**2)*(lam+1)
    tail = lambda v0, v2, v1: ((v2-v0*m2/4)*(2*lam+3) + v0*m2/2 + v1*(lam+1))/(4*math.pi**2)
    qa = functional(a, m2/(32*math.pi), r, Bpsi)*unit
    qb = (functional(b, -m2/(32*math.pi), r, Bpsi + tail(v0, v2, v1)) + v0*12/(8*math.pi**2*r*r) - v1/(8*math.pi**2))*unit
    qc = (functional(c, (1-2*m2)/(64*math.pi), r, tail(.5, 0, .125)) + .5*12/(8*math.pi**2*r*r) - .125/(8*math.pi**2))*unit
    return qa, qb, qc


print("Part 3: exact values in de Sitter space and on R x S^3 (radius 1) against the bounds, relative to the leading term")
with localcontext() as ctx:
    ctx.prec, ctx.rounding = PREC, "ROUND_HALF_EVEN"
    for M in (D("0.3"), D(7), D(400)):                  # Hadamard coefficients against the exact commutator functions at t -> 0
        t, m2 = D("0.0001"), float(M)
        ds = -float((M-2)*de_sitter_pair(M, t)[1])/16
        s3 = -float(bessel_G(M-1, t)[2])/8
        fl = -float(bessel_G(M, t)[2])/8
        im = lambda c2, v0, v2, v1: (-c2*m2 + 2*(v2-v0*m2/4) + v1)/8     # pi/2 times the coefficient of the logarithm, times pi
        ok = abs(ds-fl-im(-.25, 1, -29/120, 29/60)) < 1e-6*(1+m2**2) and abs(s3-fl-im(0, .5, 0, .125)) < 1e-6*(1+m2**2)
        no = abs(ds-fl-im(-.25, 1, -29/120, 0)) > .05 and abs(s3-fl-im(0, .5, 0, 0)) > .01
        check("m^2 = %s: psi, V0, V1 = 29/60 (de Sitter) and 1/8 (R x S^3) agree with the exact commutator; control: V1 = 0 does not" % M, ok and no)
    worst = small = 0
    for mm in ("0.3", "0.9", "1.5", "4", "20", "100", "1000"):
        M = D(mm)**2
        for k in range(1, 15):
            t = D(k)/20 if mm != "1000" else D(k)/100
            j0, j1 = J01(D(mm)*t)
            Z = -bessel_G(M-1, t)[0] + bessel_G(M, t)[0] - j0/2 - t*j1/(8*D(mm))
            worst = max(worst, float(abs(Z)/t**4*8))
            small = max(small, float(abs(Z + t*j1/(8*D(mm)))/t**4*8))
    check("R x S^3: |Z_2| <= %.4f |box V1| t^4 for m from 0.3 to 1000 (proved: 0.404 without the curvature corrections)" % worst, worst < .0212)
    check("control: without the term V1 this number is %.0f" % small, small > 1)
    for e in (0.01, 0.05):
        for mr in ("0.1", "1", "5", "30", "100"):
            bD, bl, _, bpsi, bv0 = map(float, bounds[e])
            L = math.log(2/float(mr)) if float(mr) < 1 else 0
            a, b, c = curved(str(e), mr)
            check("eps %.2f, m r %5s: de Sitter %+.2e (part of psi %+.1e), R x S^3 %+.2e; bound %.4f" % (e, mr, b, a, c, bD+bl*L),
                  abs(a) <= bpsi and max(b, c) <= bD+bl*L)

# ---------------------------------------------------------------- part 4


def bounce(m, L3, tmax):
    """a'(0) = 0, field at rest; units (4 pi G/3) m^2 phi_0^2 = 1, L3 = Lambda/3; f = phi/phi_0, k = 1/a^2.
    Returns sup H^2, max |f|, the smallest H for t > 1, the last H^2, the error of the constraint."""
    f, g, x, k, t, best, fm, least, err = 1.0, 0.0, 0.0, 1+L3, 0.0, 0.0, 1.0, 9.0, 0.0
    d = lambda f, g, x, k: (m*g, -3*x*g-m*f, f*f-2*g*g+L3-x*x, -2*x*k)
    dt = .005
    while t < tmax and x > -3:
        y = (f, g, x, k)
        k1 = d(*y)
        k2 = d(*[a+dt/2*b for a, b in zip(y, k1)])
        k3 = d(*[a+dt/2*b for a, b in zip(y, k2)])
        k4 = d(*[a+dt*b for a, b in zip(y, k3)])
        f, g, x, k = [a+dt/6*(p+2*q+2*r+s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
        t += dt
        best, fm = max(best, x*x if x > 0 else 0), max(fm, abs(f))
        if t > 1: least = min(least, x)
        if x > 0: err = max(err, abs(x*x-(f*f+g*g+L3-k)))
    return best, fm, least, x*x, err


print("Part 4: closed universe, classical field at rest at the bounce, Lambda/3 = 0.001 h^2, h^2 = (4 pi G/3) m^2 phi_0^2")
last = 0
for m in (.6, .4, .25, .15):
    best, fm, least, end, err = bounce(m, .001, 60/m+30)
    check("m/h = %.2f: sup H^2/(h^2 + Lambda/3) = %.4f, |phi| <= %.6f phi_0, H > 0 for all t, 3H^2/Lambda = %.3f at the end" % (m, best/1.001, fm, end/.001),
          last < best/1.001 < 1 and fm <= 1+1e-9 and least > 0 and abs(end/.001-1) < 1e-3 and err < 1e-9)
    last = best/1.001
check("control: with 2 pi G/3 in the place of 4 pi G/3 the last example is above the bound (%.3f > %.3f)" % (best, .5+.001), best > .501)
check("control: for m/h = 2 the universe turns round, so m/h has to be small", bounce(2, .001, 60)[2] < 0)

# ---------------------------------------------------------------- part 5
print("Part 5: numbers in the text")
c, lP, yr, H = 2.99792458e8, 1.616255e-35, 3.15576e7, 2.18e-18        # H today; H^2 - Lambda/3 = 0.315 H^2
hbarc, B0, ex, hh = 1.973269804e-7, 504/(6*math.pi), .315, H/c
arcoth = lambda x: .5*math.log((x+1)/(x-1))


def past(kappa, share):                                 # T of Theorem 12 in units of 1/H, eta = 0, Lambda/3 = 0.685 H^2, A = share x 0.315 H^2
    hk, b = ((1-kappa)*(1-ex)+share*ex)**.5, (1-kappa)**.5
    return arcoth(b/hk)/(b*hk)


gyr = 1/H/yr/1e9
check("share 1/2, quantum term 0.05 (H^2 - Lambda/3): %.2f billion years <= 43" % (past(.5, .05)*gyr), past(.5, .05)*gyr <= 43)
check("strong energy condition without quantum fields: %.2f billion years; Table 1, row 1: %.2f <= 21.5" % (past(0, 0)*gyr, past(0, .1)*gyr),
      20.7 < past(0, 0)*gyr < 20.9 and past(0, .1)*gyr <= 21.5)
check("control: 40 billion years is rejected", past(.5, .05)*gyr > 40)
rs = []
for mass in (1e-22, 1e-5, 139.6e6, 125e9):              # eV
    r = 2e-4
    for _ in range(80):
        mr = mass*r/hbarc
        F = min(1, 39.8/mr) + .47 + (.0225*math.log(2/mr) if mr < 1 else 0)
        r = (B0*F*lP**2/(.05*ex*hh*hh))**.25
    rs.append(r*1e3)
check("window r for the masses 1e-22 eV, 1e-5 eV, 139.6 MeV, 125 GeV: " + ", ".join("%.3f" % x for x in rs) + " mm; radius R_c = r/0.05^(1/2): %.2f to %.2f mm"
      % (rs[-1]/.05**.5, rs[0]/.05**.5), .25 < min(rs) and max(rs) < .385)
V = 1e64                                                # (1e16 GeV)^4
H2 = 8*math.pi/3*V/1.220890e19**2
check("potential (1e16 GeV)^4: H = %.2e GeV; quantum term with eps = 0.05: %.1e H^2 for one field" % (H2**.5, B0*H2/1.220890e19**2/.05**2),
      2.3e13 < H2**.5 < 2.4e13 and B0*H2/1.220890e19**2/.05**2 < 5e-8)
xi = 125e9/hbarc*rs[-1]*1e-3
check("the change <phi^2> -> <phi^2> + a R for 125 GeV and |R| = 12 K: %.1e a times the quantum term 26.74 G/r^4" % (16*math.pi*.05*xi**2/B0), 1e27 < 16*math.pi*.05*xi**2/B0 < 3e27)


def digamma(z):
    s = 0
    while abs(z) < 30:
        s -= 1/z
        z += 1
    return s + cmath.log(z) - 1/(2*z) - 1/(12*z**2) + 1/(120*z**4) - 1/(252*z**6) + 1/(240*z**8)


def phi2(m):                                            # 16 pi^2 <phi^2>, de Sitter space with H = 1, invariant state
    nu = cmath.sqrt(2.25-m*m)
    return ((m*m-2)*(digamma(1.5+nu)+digamma(1.5-nu)-math.log(m*m))).real + 4/3


check("de Sitter space, heavy field: 16 pi^2 m^2 <phi^2>/H^4 = %.4f for m = 60 H, limit 29/15 = %.4f" % (3600*phi2(60), 29/15), abs(3600*phi2(60)-29/15) < .001)
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT CHECKS FAILED")
sys.exit(1 if bad else 0)
