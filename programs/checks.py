#!/usr/bin/env python3
"""Checks for "Static shapes decide when a homogeneous quantum universe has one evolution".
EXACT: rational arithmetic. TEST: floating point at sampled points, not a proof.
CONTROL: a false statement or a case outside the theorem, which the program has to reject.
Python 3.9 or newer, no packages, about ten seconds. The operator parts of the proofs are not checked here.
How the tests of sections 4 and 5 came about: an earlier version used fixed yes/no thresholds, and three tests failed (too short a run in the
borderline case kappa = inf W1; too small a volume for a tiny imbalance; the packet looked at too early). The statements were not changed.
The laws behind them were written down as PREDICTION, before the runs of the present version, and are compared with the computed slopes.
One marginal point (s = -0.3, m = 3) had been put under a yes/no test and failed it as well; now its exponent is compared."""
import math, random
from fractions import Fraction as Fr
random.seed(20261230)
bad = 0
def report(kind, text, ok):
    global bad
    print(("ok      " if ok else "FAILED  ") + kind.ljust(8) + text)
    bad += not ok

# 1. curvature walls of products of Einstein spaces -------------------------------------------------
def ip(u, v):
    return Fr(sum(u)) * sum(v) / (len(u) - 1) - sum(a * b for a, b in zip(u, v))
good = True; gas = True
for _ in range(400):
    d = [random.randint(2, 6) for _ in range(random.randint(1, 4))]; t = random.randint(0, 3); n = sum(d) + t; D = sum(d)
    w = []; pos = 0
    for a in d:     # w_a = 2(sigma - x_a), x_a = mean of the logarithms in the factor
        w.append([Fr(2) - (Fr(2, a) if pos <= i < pos + a else 0) for i in range(n)]); pos += a
    good &= all(ip(w[a], w[b]) == 4 * (1 - (Fr(1, d[a]) if a == b else 0)) for a in range(len(d)) for b in range(len(d)))
    ax = [sum(Fr(d[a], D) * w[a][i] for a in range(len(d))) for i in range(n)]
    good &= all(ip(ax, x) == 4 * (1 - Fr(1, D)) for x in w) and ip(ax, ax) == 4 * (1 - Fr(1, D))
    if t == 0: gas &= ax == [Fr(2 * (n - 1), n)] * n
report("EXACT", "walls of products: Gram matrix, common axis, k^2 = 4(1-1/D)", good)
report("EXACT", "without a torus the axis is the covector of a fluid with w = -(d-2)/d", gas)
report("CONTROL", "with a torus factor this is false", [Fr(4, 3)] * 3 != [Fr(2) - Fr(1), Fr(2) - Fr(1), Fr(2)])
good = True
for _ in range(400):    # eigenspaces of dimension >= 2: tr rho^2 <= 1/2, covector timelike
    m = [random.randint(2, 4) for _ in range(random.randint(1, 4))]; r = [random.randint(1, 60) for _ in m]; s = sum(a * b for a, b in zip(m, r))
    rho = [Fr(b, s) for a, b in zip(m, r) for _ in range(a)]; L = [2 * (1 - x) for x in rho]; q = sum(x * x for x in rho)
    good &= q <= Fr(1, 2) and ip(L, L) == 4 * (1 - q) and ip(L, L) >= 2
report("EXACT", "homogeneous spaces: the negative part is timelike, norm >= 2", good)
rho = [Fr(98, 100), Fr(1, 100), Fr(1, 100)]
report("CONTROL", "with one-dimensional eigenspaces (S^3 as a group) norm >= 2 fails", 4 * (1 - sum(x * x for x in rho)) < 2)

# 2. scaled equations of motion ---------------------------------------------------------------------
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def ex(T, y): return sum(c * math.exp(dot(w, y)) for c, w in T)
def gr(T, y): return [sum(c * w[i] * math.exp(dot(w, y)) for c, w in T) for i in range(len(y))]
miss = [0, 0, 0]; ctl = 0
for _ in range(300):
    n = 3; k = random.uniform(1, 3); k1 = random.uniform(0, .9 * k)
    P = [(random.uniform(.2, 2), [random.gauss(0, 1.5) for _ in range(n)]) for _ in range(4)]
    Q = [(random.uniform(.2, 2), [random.gauss(0, .4) for _ in range(n)]) for _ in range(3)]
    S = [(random.uniform(.2, 2), [random.gauss(0, 1) for _ in range(n)]) for _ in range(2)]
    st = [random.gauss(0, 1), random.gauss(0, 3)] + [random.gauss(0, 1) for _ in range(n)] + [random.gauss(0, 2) for _ in range(n)]
    def rhs(s):
        a, p, y, q = s[0], s[1], s[2:2 + n], s[2 + n:]
        return [2 * p, k * math.exp(k * a) * (ex(P, y) - ex(Q, y)) + k1 * math.exp(k1 * a) * ex(S, y)] + [-2 * x for x in q] + \
            [math.exp(k * a) * (u - v) + math.exp(k1 * a) * w for u, v, w in zip(gr(P, y), gr(Q, y), gr(S, y))]
    def obs(s):
        a, p, y = s[0], s[1], s[2:2 + n]; l = math.exp(k * a / 2); m = math.sqrt(p * p + l * l * ex(Q, y))
        return p / l, math.log(m), p / m
    r = rhs(st); h = 1e-4 / (1 + max(map(abs, r)))
    d = [(u - v) / (2 * h) for u, v in zip(obs([x + h * e for x, e in zip(st, r)]), obs([x - h * e for x, e in zip(st, r)]))]
    a, p, y, q = st[0], st[1], st[2:2 + n], st[2 + n:]; l = math.exp(k * a / 2); T = ex(Q, y); Z = math.exp((k1 - k) * a) * ex(S, y)
    Pi = p / l; K = [x / l for x in q]; K2 = dot(K, K); E = Pi**2 - K2 - (ex(P, y) - T) - Z; zz = (1 - k1 / k) * Z; M = math.sqrt(Pi**2 + T)
    s = -Pi / M; t = T / M**2; yy = math.sqrt(K2) / M; c = -dot(gr(Q, y), K) / (k * T * math.sqrt(K2)); e = E / M**2; z = zz / M**2
    f = [-k * (K2 + E + zz), k * M * (-s * (1 - yy**2 - e - z) + c * t * yy), k * M * t * (s * c * yy - yy**2 - e - z)]
    sc = 1 + sum(map(abs, f))
    for i in range(3): miss[i] += abs(d[i] / l - f[i]) > 1e-4 * sc
    ctl += abs(d[2] / l - (f[2] - 2 * k * M * t * s * c * yy)) > 1e-4 * sc
report("TEST", "derivatives of Pi, log m, xi along the motion (300 random models)", sum(miss) == 0)
report("CONTROL", "a wrong sign in the derivative of xi is noticed", ctl > 200)

# 3. the function that falls during the collapse ------------------------------------------------------
def F(y, z, s, c, G, e=0):
    t = 1 - s * s
    return -(1 - y * y - e - z) + t / s * (c * (1 + G) * y - G / s * (y * y + e + z))
good = True
for _ in range(3000):
    s = Fr(random.randint(1, 99), 100); y = Fr(random.randint(0, 100), 100); c = Fr(random.randint(-99, 99), 100); G = (1 + s * s) / (1 - s * s)
    good &= F(y, 0, s, c, G) == -(y / s - c)**2 - (1 - c * c) and F(y, 1 - y * y, s, c, G) == -((s - c * y)**2 + 1 - c * c * y * y) / s**2
report("EXACT", "the two end values of F for G = (1+s^2)/t", good)
def worst(g, s1, d0=0.):
    G1 = (1 + g) / (1 - g) if g < 1 else 50.; w = -9.
    for i in range(1, 160):
        s = i / 160; t = 1 - s * s; x = min(1, max(0, (s - s1) / ((1 - s1) / 2))); G = (1 - x) * (1 + s * s) / t + x * G1
        if s < .1 and d0: continue
        for e in ((0,) if d0 == 0 else (-d0, d0)):
            for j in range(0, 51):
                y = j / 50 * math.sqrt(1 - e)
                for z in (0, (1 - y * y - e) / 2, 1 - y * y - e):
                    for c in (g, -g, 0): w = max(w, F(y, z, s, c, G, e) / t)
    return w
v = [worst(g, s1, d0) for g, s1 in ((.3, .9), (.5, .95), (.7072, .97), (.9, .995)) for d0 in (0., 1e-5)]
print("        largest F/t:", [round(x, 3) for x in v])
report("TEST", "F < 0 on the grid for g = 0.3, 0.5, 0.7072, 0.9", max(v) < 0)
report("CONTROL", "for lightlike negative walls (g = 1) F < 0 fails", worst(1., .9) > -1e-9)

# 4. W = W1 - kappa with positive exponentials --------------------------------------------------------
# PREDICTION (written before the run). X = p^2 - H = |q|^2 + e^{ka}W.
#   kappa < inf W1: X grows like e^{ka}; slope of log X against a tends to k. The universe never turns, a = infinity in finite clock time.
#   kappa = inf W1: X >= 0, so p^2 >= H > 0 and the universe can never turn. The shape oscillates about the minimum with frequency ~ e^{ka/2}
#     and constant action, so X grows like e^{ka/2}: slope k/2, again a = infinity in finite clock time (but the oscillation needs ~ e^{ka/4} steps).
#   kappa > inf W1: every universe turns.
def motion(W, dW, k, y, q, H, marks, a=0., steps=600000):
    """classical motion with H = p^2 - q^2 - e^{ka} W(y), p > 0 at the start; returns (a at the turn or None, X at the marks)"""
    p2 = H + q * q + math.exp(k * a) * W(y)
    if p2 <= 0: return "none", []
    z = (a, y, math.sqrt(p2), q); out = []; marks = list(marks)
    def f(z): u = math.exp(k * z[0]); return (2 * z[2], -2 * z[3], k * u * W(z[1]), u * dW(z[1]))
    for _ in range(steps):
        h = .02 / (1 + abs(z[2]) + abs(z[3]) + math.exp(k * z[0] / 2) * (1 + abs(W(z[1])))**.5)
        a1 = f(z); a2 = f([u + h / 2 * v for u, v in zip(z, a1)]); a3 = f([u + h / 2 * v for u, v in zip(z, a2)]); a4 = f([u + h * v for u, v in zip(z, a3)])
        z = [u + h / 6 * (b + 2 * c + 2 * d + e) for u, b, c, d, e in zip(z, a1, a2, a3, a4)]
        if z[2] < 0: return z[0], out
        if z[0] >= marks[0]:
            out.append((z[0], z[2]**2 - H)); marks.pop(0)
            if not marks: return None, out
    return "?", out
res = {r: [] for r in (.8, .95, 1., 1.25)}; dual = True
for _ in range(12):
    w1, w2 = random.uniform(.5, 3), -random.uniform(.5, 3); c1, c2 = random.uniform(.3, 2), random.uniform(.3, 2)
    y0 = math.log(-c2 * w2 / (c1 * w1)) / (w1 - w2); Kmin = c1 * math.exp(w1 * y0) + c2 * math.exp(w2 * y0)
    s1 = -w2 / (w1 - w2); s2 = 1 - s1; dual &= abs(math.log(Kmin) - s1 * math.log(c1 / s1) - s2 * math.log(c2 / s2)) < 1e-9
    y1, q1 = y0 + random.choice((-1, 1)) * random.uniform(.3, .6), random.uniform(-.6, .6)
    for r in res:
        W = lambda y, r=r: c1 * math.exp(w1 * y) + c2 * math.exp(w2 * y) - r * Kmin
        dW = lambda y: c1 * w1 * math.exp(w1 * y) + c2 * w2 * math.exp(w2 * y)
        t, o = motion(W, dW, 2., y1, q1, 1., (6., 10.) if r == 1. else (8., 12.))
        if t == "none": continue
        res[r].append("turns" if isinstance(t, float) else "?" if t == "?" else (math.log(o[1][1] / o[0][1])) / (o[1][0] - o[0][0]))
for r, v in res.items(): print("        kappa/inf W1 = %.2f:" % r, [x if isinstance(x, str) else round(x, 3) for x in v])
num = lambda v, x, tol: len(v) > 5 and all(isinstance(u, float) and abs(u - x) < tol for u in v)
report("TEST", "inf W1 by the entropy formula", dual)
report("TEST", "kappa > inf W1: every sampled universe turns around", len(res[1.25]) > 5 and set(res[1.25]) == {"turns"})
report("TEST", "kappa = 0.8 and 0.95 inf W1: none turns, slope k = 2", num(res[.8], 2., .05) and num(res[.95], 2., .05))
report("TEST", "kappa = inf W1: none turns, slope k/2 = 1", num(res[1.], 1., .05))

# 5. unstable static shapes ---------------------------------------------------------------------------
good = True
for _ in range(500):    # matrix of the linear motion in the time a, r^2 = W(y_i): y' = -K/r, K' = s y/(2r) - (k/2) K
    k, r, s = Fr(random.randint(1, 30), 10), Fr(random.randint(1, 30), 10), Fr(random.randint(-90, 90), 10)
    A = [[Fr(0), -1 / r], [s / (2 * r), -k / 2]]; good &= A[0][0] + A[1][1] == -k / 2 and A[0][0] * A[1][1] - A[0][1] * A[1][0] == s / (2 * r * r)
report("EXACT", "linear motion at a static shape: trace -k/2, determinant s/(2W)", good)
rate = lambda k, r2, s: -k / 4 + math.sqrt(k * k / 16 - s / (2 * r2))     # the growing eigenvalue for s < 0
# PREDICTION. An imbalance e of the shape grows like e^{rate a}. So the universe turns at a = log(1/e)/rate + const:
#   ten times smaller imbalance, turn later by log(10)/rate. For e = 0 it never turns.
k, m1 = 2., .9; W = lambda y: 1.5 - math.cosh(m1 * y); dW = lambda y: -m1 * math.sinh(m1 * y); lam = rate(k, W(0.), -m1 * m1)
at = [motion(W, dW, k, 10.**(-j), 0., .5, (80.,))[0] for j in range(2, 9)]; never = motion(W, dW, k, 0., 0., .5, (80.,))[0] is None
print("        two spheres and a gas: a at the turn for imbalance 1e-2 ... 1e-8:", [round(x, 2) if isinstance(x, float) else x for x in at], " predicted step %.3f" % (math.log(10) / lam))
report("TEST", "each factor 1/10 in the imbalance delays the turn by log(10)/rate", never and all(isinstance(x, float) for x in at) and all(abs(v - u - math.log(10) / lam) < .02 * math.log(10) / lam for u, v in zip(at[2:], at[3:])))
def expm(A, t, n=4000):
    h = t / n; I = [[1., 0.], [0., 1.]]; mul = lambda X, Y: [[sum(X[i][m] * Y[m][j] for m in (0, 1)) for j in (0, 1)] for i in (0, 1)]
    A2 = mul(A, A); A3 = mul(A2, A); A4 = mul(A2, A2)
    B = [[I[i][j] + h * A[i][j] + h * h / 2 * A2[i][j] + h**3 / 6 * A3[i][j] + h**4 / 24 * A4[i][j] for j in (0, 1)] for i in (0, 1)]; R = I
    for _ in range(n): R = mul(R, B)
    return R
def width(s, a1, m, k=2., r=.7):
    """width in y, at log-volume m*a1, of a Gaussian packet that is at a1 as narrow as the uncertainty relation with Planck constant e^{-ka/2} allows"""
    M = expm([[0., -1 / r], [s / (2 * r), -k / 2]], (m - 1) * a1); return math.sqrt(math.exp(-k * a1 / 2) / 2 * (M[0][0]**2 + M[0][1]**2))
stay = lambda s, a1, m, box=.05: math.erf(box / (math.sqrt(2) * width(s, a1, m)))
# PREDICTION. log(width) at m*a1 changes with a1 with the slope rate*(m-1) - k/4, of either sign. If it is positive, the packet leaves every
#   fixed box and log(share in the box) falls with this slope; if it is negative, m is too small and the packet is still there. The point
#   s = -0.3, m = 3 is marginal (predicted slope -0.008). The proof in the paper uses an m for which the slope is positive.
#   At a stable shape the share tends to 1 for every m.
okk = True
for s in (-.8, -.3):
    lam = rate(2., .49, s)
    for m in (2, 2.5, 3, 4, 6):
        sl = math.log(width(s, 30., m) / width(s, 20., m)) / 10; pred = lam * (m - 1) - .5; okk &= abs(sl - pred) < .002
        print("        s = %.1f, m = %.1f: slope of log(width) %.4f, predicted %.4f; share in the box at a1 = 30: %.1e" % (s, m, sl, pred, stay(s, 30., m)))
report("TEST", "the width at an unstable static shape follows the predicted law", okk)
report("CONTROL", "at a stable static shape it stays for every m", all(stay(.8, a, m) > .999 for a in (20., 30.) for m in (2, 4, 6)))

# 6. S^3 with free diagonal shape and a wound map, nu = f^2/2 ------------------------------------------
def tex(nu, u, v):
    X = [math.exp(x) for x in (u, v, -u - v)]; S = sum(X); m = 2 - nu; sq = sum(x * x for x in X)
    g = [2 * x * x - m * x * (S - x) for x in X]; me = sum(g) / 3
    return (1 + m / 2) * sq - m / 2 * S * S, sq + m * (S * S - sq) / 2, math.sqrt(sum((x - me)**2 for x in g))
def smallest(nu, R, N=260):
    m = 9.
    for i in range(-N, N + 1):
        for j in range(-N, N + 1):
            W0, w, g = tex(nu, R * i / N, R * j / N)
            if W0 >= -.02 * w: m = min(m, g / w)
    return m
t = {nu: [round(smallest(nu, R), 4) for R in (2., 5., 9.)] for nu in (.2, .5, .9)}; z = [smallest(0., R) for R in (2., 5., 9.)]
print("        smallest relative gradient on W >= -0.02 w:", t, " nu = 0:", ["%.1e" % x for x in z])
report("TEST", "0 < nu < 1: no static shape at level >= 0, also not at infinity", min(min(v) for v in t.values()) > .02)
report("CONTROL", "nu = 0 (mixmaster) is outside the criterion: the gradient fades out in the channels", z[-1] < 1e-3)
report("CONTROL", "nu = 1.2: the round shape is static at a positive level", tex(1.2, 0, 0)[0] > 0 and tex(1.2, 0, 0)[2] < 1e-12 and smallest(1.2, 2.) < 1e-12)

# 7. homogeneous spaces: SU(3)/T^2 against the group SU(2) ----------------------------------------------
def gh(v, kind):
    x = [math.exp(u) for u in v]; c, b = (1 / 6, 1.) if kind == "SU(3)/T^2" else (.25, .5)
    T = [c * x[i] / (x[i - 1] * x[i - 2]) for i in range(3)]; N = [b / u for u in x]
    g = [sum(t * (1 if i == j else -1) for j, t in enumerate(T)) + N[i] for i in range(3)]; m = sum(g) / 3
    return sum(T) - sum(N), sum(T) + sum(N), math.sqrt(sum((u - m)**2 for u in g))
def least(kind, R):
    m = 9.
    for i in range(1, 400):
        for sg in (1, -1):
            for e in [0.] + [2.**(-j) for j in range(12)]:
                r = sg * R * i / 400; W0, w, g = gh((r, -r / 2 + e, -r / 2 - e), kind)
                if W0 >= -.02 * w: m = min(m, g / w)
    for i in range(-120, 121):
        for j in range(-120, 121):
            u, v = R * i / 120, R * j / 120; W0, w, g = gh((u, v, -u - v), kind)
            if W0 >= -.02 * w: m = min(m, g / w)
    return m
a, b = [least("SU(3)/T^2", R) for R in (3., 6., 12.)], [least("SU(2)", R) for R in (3., 6., 12.)]
print("        smallest relative gradient: SU(3)/T^2", [round(x, 3) for x in a], " SU(2)", ["%.1e" % x for x in b])
report("TEST", "SU(3)/T^2: no static shape at level >= 0, also not at infinity", min(a) > .3)
report("CONTROL", "SU(2) as a group: the gradient fades out", b[-1] < 1e-2)

print("RESULT " + ("ALL CHECKS PASSED" if bad == 0 else "%d CHECKS FAILED" % bad))
raise SystemExit(bad != 0)
