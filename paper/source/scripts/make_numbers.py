r"""Recompute every number printed in main.tex from scratch (exact arithmetic) and compare with ../numbers.tex.
Run from anywhere:  python -I make_numbers.py            (check: writes ../numbers.tex.new, diffs it against
                                                          ../numbers.tex, exits 1 if they differ)
                    python -I make_numbers.py --write    (regenerate ../numbers.tex)
Independent of the paper's formulas where possible: zeros are certified by building the full output VECTOR
(sum over all permutations, eq. (psi_out)) and, for N = 6, also by Shchesnovich's Gram formula (eq. (prob_gram)).
Any failed assertion stops the run, so numbers.tex is only written when every claim checks out.
Standard library + SymPy (5-port example only)."""
import itertools, math, os, subprocess, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from numbers_tex import Numbers

OUT = os.path.join(HERE, "..", "numbers.tex")
TMP = OUT + ".new"
N_ = Numbers(TMP)
log = []
def say(*a):
    s = " ".join(str(t) for t in a); print(s); log.append(s)

def per(M):
    n = len(M)
    return sum(math.prod(M[k][s[k]] for k in range(n)) for s in itertools.permutations(range(n)))
def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(c) for c in zip(*A)]
def eye(n, c=1): return [[F(c if i == j else 0) for j in range(n)] for i in range(n)]

def outvec(M, states):
    """Unnormalized output vector of eq. (psi_out) for scattering matrix M (rows = outputs, cols = photons),
    states given as unnormalized pairs (u, v).  Returns dict bits -> coefficient (zeros dropped)."""
    n = len(states); v = {}
    for s in itertools.permutations(range(n)):
        a = math.prod(M[k][s[k]] for k in range(n))
        if a == 0: continue
        for bits in itertools.product((0, 1), repeat=n):
            w = a
            for k in range(n): w *= states[s[k]][bits[k]]
            if w: v[bits] = v.get(bits, 0) + w
    return {k: c for k, c in v.items() if c != 0}
def prob(M, scale2, states):
    """P = ||Psi||^2 for U = M/sqrt(scale2) entrywise and normalized states."""
    n = len(states); V = outvec(M, states)
    return sum(c*c for c in V.values()) / F(scale2)**n / math.prod(u*u + w*w for u, w in states)
def sl(r): return (F(1), F(r))

# ---------------------------------------------------------------- A. four-photon witness (Theorem 3.2)
c, s = F(3, 5), F(4, 5)
M4 = [[F(v) for v in row] for row in [[-c, 1, s, 0], [c, 1, -s, 0], [s, 0, c, -1], [s, 0, c, 1]]]       # sqrt(2) * U(gamma)
assert c*c + s*s == 1 and mm(T(M4), M4) == eye(4, 2)
r4 = [F(0), F(4), F(1), F(-3)]
st4 = [sl(x) for x in r4]
ov = lambda a, b: (1 + a*b)**2 / ((1 + a*a)*(1 + b*b))
names = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six"}
for a, b in itertools.combinations(range(4), 2):
    v = ov(r4[a], r4[b]); assert 0 < v < 1
    N_.add(f"WitOv{names[a+1]}{names[b+1]}", v)
CR = (r4[2]-r4[1])*(r4[3]-r4[0]) / ((r4[0]-r4[1])*(r4[3]-r4[2]))
assert CR == (c/s)**2
N_.add("WitCR", CR)
assert outvec(M4, st4) == {}                                           # P = 0 exactly
Pcl4 = per([[x*x/2 for x in row] for row in M4])
assert Pcl4 == (c**4 + s**4)/4
N_.add("WitPcl", Pcl4); N_.add("WitPclDec", float(Pcl4), digits=4); N_.add("WitPclPct", float(100*Pcl4), digits=2)
say("A: witness P = 0, P_cl =", Pcl4, " CR =", CR)
# P(t): the vector is linear in phi_1 and vanishes at (1,0), so Psi(1,t) = t * Psi(0,1)
V01 = outvec(M4, [(F(0), F(1))] + st4[1:])
coef = sum(x*x for x in V01.values()) / 16 / math.prod(1 + x*x for x in r4[1:])
for t in (F(1, 2), F(-2), F(3)):
    assert prob(M4, 2, [sl(t)] + st4[1:]) == coef*t*t/(1 + t*t)
N_.add("WitPtCoeff", coef)
say("A: P(t) =", coef, "t^2/(1+t^2)")
# every single photon: replacing phi_k by any non-parallel state lifts P (linear form nonzero)
for k in range(4):
    other = list(st4); other[k] = (F(0), F(1)) if r4[k] == 0 else (F(1), r4[k] + 1)
    assert outvec(M4, other) != {}
# Joint GL(2) transformations keep the zero (Eq. gl_invariance) but change the overlaps (Sec. VI, review R3 claims 2).
#   (a) slopes scaled by 2: L = diag(1, 2) maps (1, r) to (1, 2r): slopes (0, 8, 2, -6).
r4s = [2*x for x in r4]; st4s = [sl(x) for x in r4s]
CRs = (r4s[2]-r4s[1])*(r4s[3]-r4s[0]) / ((r4s[0]-r4s[1])*(r4s[3]-r4s[2]))
assert CRs == CR and outvec(M4, st4s) == {} and prob(M4, 2, st4s) == 0
ovs = {(a, b): ov(r4s[a], r4s[b]) for a, b in itertools.combinations(range(4), 2)}
assert all(ovs[k] != ov(r4[k[0]], r4[k[1]]) for k in ovs)          # all six overlaps change
assert ovs[(0, 1)] == F(1, 65)
N_.add("GLOvOneTwo", ovs[(0, 1)])
#   (b) a non-diagonal real map L = [[2, 1], [1, 3]]: (1, r) -> (2 + r, 1 + 3r); zero kept, six overlaps all changed
LL = lambda st: (2*st[0] + st[1], st[0] + 3*st[1])
st4L = [LL(x) for x in st4]
assert outvec(M4, st4L) == {}
ovL = lambda u, w: (u[0]*w[0] + u[1]*w[1])**2 / ((u[0]**2 + u[1]**2)*(w[0]**2 + w[1]**2))
assert all(ovL(st4L[a], st4L[b]) != ov(r4[a], r4[b]) for a, b in itertools.combinations(range(4), 2))
#   (c) a change of one state alone (photon 1 rotated) kills the zero; checked above for every photon
say("A2: joint GL(2): slopes", [str(x) for x in r4s], "CR", CRs, "P = 0, |J12|^2 =", ovs[(0, 1)])
#   (d) review R4 proofs 1: a joint map can keep photons 1 and 2 fixed and move photons 3 and 4.  The Moebius map
#       w/(w - 4) = 2 z/(z - 4) fixes the slopes 0 and 4 and sends 1 -> 8/5, -3 -> -24.  Zero kept, exact.
mob = lambda z: 8*z/(z + 4)                       # solves w/(w-4) = 2z/(z-4) for w
r4m = [mob(x) for x in r4]
assert r4m == [F(0), F(4), F(8, 5), F(-24)] and len(set(r4m)) == 4
assert all(r4m[k]/(r4m[k] - 4) == 2*r4[k]/(r4[k] - 4) for k in (0, 2, 3))
st4m = [sl(x) for x in r4m]
CRm = (r4m[2]-r4m[1])*(r4m[3]-r4m[0]) / ((r4m[0]-r4m[1])*(r4m[3]-r4m[2]))
assert CRm == CR and outvec(M4, st4m) == {} and prob(M4, 2, st4m) == 0
assert all(ov(r4m[a], r4m[b]) != ov(r4[a], r4[b]) for a, b in itertools.combinations(range(4), 2) if (a, b) != (0, 1))
N_.add("MobRThree", r4m[2]); N_.add("MobRFour", r4m[3])
#       a change of photon 3 alone (slope 1 -> 8/5, photon 4 kept at -3) removes the zero; moving photon 4 to -24 restores it
assert outvec(M4, [st4[0], st4[1], sl(F(8, 5)), st4[3]]) != {}
#       with photons 1, 2, 3 fixed, the zero fixes photon 4: z -> CR(r1, r2, r3, z) is injective (a Moebius map in z)
z = F(7, 3); assert (r4[2]-r4[1])*(z-r4[0]) / ((r4[0]-r4[1])*(z-r4[2])) != CR
say("A2d: two-photon joint change: slopes", [str(x) for x in r4m], "CR", CRm, "P = 0")
# Table 2: identify pair (i,j): phi_j := phi_i
tab = {}
for i, j in itertools.combinations(range(4), 2):
    st = list(st4); st[j] = st4[i]
    p = prob(M4, 2, st); assert p > 0; tab[(i+1, j+1)] = p
    N_.add(f"Id{names[i+1]}{names[j+1]}", p); N_.add(f"Id{names[i+1]}{names[j+1]}Dec", float(p), digits=6)
say("A: Table 2", {k: str(v) for k, v in tab.items()})
# dual-basis groupings (Remark 1): phi3 = a1 phi1 + a2 phi2, phi4 = b1 phi1 + b2 phi2 (unnormalized)
a1 = F(3, 4); a2 = F(1, 4); b1 = F(7, 4); b2 = F(-3, 4)
assert all(a1*st4[0][q] + a2*st4[1][q] == st4[2][q] and b1*st4[0][q] + b2*st4[1][q] == st4[3][q] for q in range(2))
def grp(i, j):
    V = outvec(M4, [st4[0], st4[1], st4[i-1], st4[j-1]])
    sc = V.get((0, 1, 0, 1), F(0)) / 4                 # coefficient of Psi^-_12 (x) Psi^-_34, U = M/sqrt2
    assert V == {k: x for k, x in {bits: sc*4*math.prod({(0, 1): 1, (1, 0): -1}.get((bits[2*p], bits[2*p+1]), 0)
                 for p in range(2)) for bits in itertools.product((0, 1), repeat=4)}.items() if x != 0}
    return sc
g = {(i, j): grp(i, j) for i in (1, 2) for j in (1, 2)}
assert g[(1, 1)] == 0 and g[(2, 2)] == 0 and g[(1, 2)] != 0 and g[(2, 1)] != 0
assert a1*b2*g[(1, 2)] + a2*b1*g[(2, 1)] == 0
assert a1*b2 / (a2*b1) == CR/(CR - 1)
N_.add("GrpA", a1); N_.add("GrpAtwo", a2); N_.add("GrpB", b1); N_.add("GrpBtwo", b2)
N_.add("GrpOneTwo", g[(1, 2)]); N_.add("GrpTwoOne", g[(2, 1)])
N_.add("GrpWOneTwo", a1*b2); N_.add("GrpWTwoOne", a2*b1); N_.add("GrpRatio", a1*b2/(a2*b1))
say("A: groupings", {k: str(v) for k, v in g.items()}, "weights", a1*b2, a2*b1)
# integer-scaled quantities proved in lean/DoubleSingletRefutation.lean: W = 5*sqrt(2)*U(gamma) = matA(3,5,-4,4,3,5)
W5 = [[5*x for x in row] for row in M4]
assert mm(T(W5), W5) == eye(4, 50)
LeanPer = per([[x*x for x in row] for row in W5]); assert LeanPer == Pcl4 * 50**4
def ds_scalar(a1, a2, a3, b1, b3, b4, v):                    # doubleSingletScalar of the Lean file, u = (1,1,1,1)
    d = lambda i, j: v[j] - v[i]
    return a2*b4*(a1*b3*d(1, 0)*d(2, 3) + a3*b1*d(1, 2)*d(0, 3))
for t in (F(0), F(1), F(-7, 3)):
    assert ds_scalar(3, 5, -4, 4, 3, 5, [t, 4, 1, -3]) == -2100*t
N_.add("LeanPer", int(LeanPer)); N_.add("LeanAmp", 2100)
# experiment: polarization angles and reflectivity
N_.add("AngTwo", math.degrees(math.atan(4)), digits=2); N_.add("AngFour", math.degrees(math.atan(3)), digits=2)
N_.add("ReflPct", int(100*c*c))
assert 100*c*c == 36

# ---------------------------------------------------------------- B. five-port example (Theorem 3.3), chi = -i
import sympy as sp
I_ = sp.I
ph = [sp.Matrix([1, z]) for z in (0, 1, I_, -1)]
det = lambda p, q: p[0]*q[1] - p[1]*q[0]
chi = sp.simplify(det(ph[1], ph[2])*det(ph[0], ph[3]) / (det(ph[1], ph[0])*det(ph[2], ph[3])))
assert chi == -I_
V0 = sp.Matrix([[1, 1], [1, -chi]])
ev = (V0.H*V0).eigenvals()
s1sq = max(ev, key=lambda e: float(sp.re(e)))
assert sp.simplify(s1sq - (2 + sp.sqrt(2))) == 0
Pcl5 = sp.nsimplify(sp.simplify((1 + abs(chi)**2) / (4*s1sq**2)))
assert sp.simplify(Pcl5 - (3 - 2*sp.sqrt(2))/4) == 0
N_.add("FivePclDec", float(Pcl5), digits=6)
# numeric brute force with an explicit U5 (eq. in Thm 3.3): P = 0, P_cl matches
import numpy as np
V = np.array(V0.evalf(), dtype=complex) / math.sqrt(float(s1sq))
Mw = np.eye(2) - V.conj().T @ V; w_, U_ = np.linalg.eigh(Mw)
wrow = math.sqrt(max(w_[-1], 0)) * U_[:, -1].conj()
cols = np.vstack([V, wrow[None, :]])
assert np.allclose(cols.conj().T @ cols, np.eye(2))
third = np.linalg.svd(cols.conj().T)[2].conj()[-1]                    # unit vector orthogonal to both columns
W3 = np.hstack([cols, third[:, None]]); assert np.allclose(W3.conj().T @ W3, np.eye(3))
c1, c2, al = W3[0, 2], W3[1, 2], W3[2, 2]; r2 = 1/math.sqrt(2)
U5 = np.array([[-V[0, 0]*r2, r2, -V[0, 1]*r2, 0, -c1*r2], [V[0, 0]*r2, r2, V[0, 1]*r2, 0, c1*r2],
               [V[1, 0]*r2, 0, V[1, 1]*r2, -r2, c2*r2], [V[1, 0]*r2, 0, V[1, 1]*r2, r2, c2*r2],
               [wrow[0], 0, wrow[1], 0, al]])
assert np.allclose(U5.conj().T @ U5, np.eye(5))
phn = [np.array([1, z], dtype=complex)/math.sqrt(1 + abs(z)**2) for z in (0, 1, 1j, -1)]
vec = np.zeros((2,)*4, dtype=complex)
for p in itertools.permutations(range(4)):
    a = np.prod([U5[k, p[k]] for k in range(4)]); t = np.array(1, dtype=complex)
    for k in range(4): t = np.multiply.outer(t, phn[p[k]])
    vec += a*t
P5 = float(np.vdot(vec, vec).real)
Pcl5n = sum(np.prod([abs(U5[k, p[k]])**2 for k in range(4)]) for p in itertools.permutations(range(4)))
assert P5 < 1e-28 and abs(Pcl5n - float(Pcl5)) < 1e-14
# chi = -1 (the case the source paper mishandled): singular V0 still works
V0m = np.array([[1, 1], [1, 1]], dtype=complex); smax = np.linalg.svd(V0m, compute_uv=False)[0]
assert abs(smax - 2) < 1e-14 and np.linalg.matrix_rank(np.eye(2) - (V0m/smax).conj().T @ (V0m/smax)) == 1
say("B: 5-port chi =", chi, " P =", P5, " P_cl =", Pcl5, "=", float(Pcl5))

# ---------------------------------------------------------------- C. irreducible six-photon zero (Example 1)
Qt = [[3, -2, 6], [6, 3, -2], [-2, 6, 3]]
Q = [[F(v, 7) for v in row] for row in Qt]
assert mm(T(Q), Q) == eye(3) and per([[0]*3]*3) == 0
detQ = (Q[0][0]*(Q[1][1]*Q[2][2]-Q[1][2]*Q[2][1]) - Q[0][1]*(Q[1][0]*Q[2][2]-Q[1][2]*Q[2][0])
        + Q[0][2]*(Q[1][0]*Q[2][1]-Q[1][1]*Q[2][0]))
assert detQ == 1
qmin = min(abs(v) for row in Q for v in row); assert qmin > 0
N_.add("SixQmin", qmin)
# quaternion (2,1,1,1)/sqrt7
w0, x0, y0, z0 = 2, 1, 1, 1; nq = 7
Rq = [[F(w0*w0+x0*x0-y0*y0-z0*z0, nq), F(2*(x0*y0-w0*z0), nq), F(2*(x0*z0+w0*y0), nq)],
      [F(2*(x0*y0+w0*z0), nq), F(w0*w0-x0*x0+y0*y0-z0*z0, nq), F(2*(y0*z0-w0*x0), nq)],
      [F(2*(x0*z0-w0*y0), nq), F(2*(y0*z0+w0*x0), nq), F(w0*w0-x0*x0-y0*y0+z0*z0, nq)]]
assert Rq == Q
r6 = [F(0), F(4), F(2), F(-2), F(1), F(3)]
st6 = [sl(x) for x in r6]
m = 3; M6 = [[F(0)]*6 for _ in range(6)]
for a in range(m):
    M6[2*a][2*a+1] = M6[2*a+1][2*a+1] = F(1)
    for b in range(m): M6[2*a][2*b] = -Q[a][b]; M6[2*a+1][2*b] = Q[a][b]
assert mm(T(M6), M6) == eye(6, 2)
nperm = sum(1 for p in itertools.permutations(range(6)) if math.prod(M6[k][p[k]] for k in range(6)) != 0)
N_.add("SixContrib", nperm); assert nperm == 2**m * math.factorial(m)
assert outvec(M6, st6) == {}                                           # brute-force vector: P = 0 exactly
# Gram formula with normalized states, exact: prod_k J = prod_k (1 + r r') / prod_j (1 + r_j^2)
perms = [p for p in itertools.permutations(range(6)) if math.prod(M6[k][p[k]] for k in range(6)) != 0]
den = math.prod(1 + x*x for x in r6)
Pgram = sum(math.prod(M6[k][p[k]]*M6[k][q[k]]*(1 + r6[p[k]]*r6[q[k]]) for k in range(6)) for p in perms for q in perms) / 64 / den
assert Pgram == 0
Pcl6 = per([[x*x/2 for x in row] for row in M6])
assert Pcl6 == per([[v*v for v in row] for row in Q]) / 8 and Pcl6 > 0
N_.add("SixPcl", Pcl6); N_.add("SixPclDec", float(Pcl6), digits=4)
assert Pcl6.denominator == 8 * 7**6
ovs = [ov(r6[a], r6[b]) for a, b in itertools.combinations(range(6), 2)]
assert all(0 < v < 1 for v in ovs) and len(set(r6)) == 6
N_.add("SixOvMin", min(ovs)); N_.add("SixOvMax", max(ovs))
xs = [r6[0], r6[2], r6[4]]; ys = [r6[1], r6[3], r6[5]]
QD7 = [[7*Q[a][b]*(xs[b] - ys[a]) for b in range(3)] for a in range(3)]
assert all(v.denominator == 1 for row in QD7 for v in row)
N_.add("SixQDMatrix", r"\begin{pmatrix} " + r" \\ ".join(" & ".join(str(int(v)) for v in row) for row in QD7) + r" \end{pmatrix}")
terms = [math.prod(QD7[k][p[k]] for k in range(3)) for p in itertools.permutations(range(3))]
assert sum(terms) == 0
N_.add("SixPerTerms", " ".join((f"{int(t)}" if i == 0 else (f"+ {int(t)}" if t >= 0 else f"- {int(-t)}")) for i, t in enumerate(terms)))
def perQD(x1):
    X = [x1] + xs[1:]; return per([[Q[a][b]*(X[b] - ys[a]) for b in range(3)] for a in range(3)])
alpha6 = perQD(F(1)) - perQD(F(0)); assert perQD(F(0)) == 0 and perQD(F(5)) == 5*alpha6
N_.add("SixAlpha", alpha6)
coef6 = alpha6**2 / 8 / math.prod(1 + x*x for x in r6[1:])
for t in (F(1, 3), F(-2)):
    assert prob(M6, 2, [sl(t)] + st6[1:]) == coef6*t*t/(1 + t*t)
N_.add("SixPtCoeff", coef6)
for k in range(6):                                                    # every photon is needed
    st = list(st6); st[k] = (F(1), r6[k] + 1); assert outvec(M6, st) != {}
idv = {}                                                              # all 30 DIRECTED identifications phi_j := phi_i
for i, j in itertools.permutations(range(6), 2):
    st = list(st6); st[j] = st6[i]; p = prob(M6, 2, st); assert p > 0; idv[(i+1, j+1)] = p
assert len(idv) == 30
kmin = min(idv, key=idv.get)
N_.add("SixIdCount", len(idv))
N_.add("SixIdMin", idv[kmin]); N_.add("SixIdMinFrom", kmin[1]); N_.add("SixIdMinTo", kmin[0])   # phi_From := phi_To
say("C: N=6 P = 0 (vector and Gram), P_cl =", Pcl6, " alpha =", alpha6, " P(t) coeff =", coef6, " min ident", kmin, idv[kmin])

# ---------------------------------------------------------------- D. general m (proof of Theorem 4.1, Part 2)
R = [[F(3, 5), F(-4, 5)], [F(4, 5), F(3, 5)]]
f2 = lambda x1: per([[R[a][b]*([x1, F(1)][b] - [F(4), F(-3)][a]) for b in range(2)] for a in range(2)])
seed = f2(F(1)) - f2(F(0)); assert f2(F(0)) == 0
N_.add("SeedAlpha", seed)
# (Q_0 S)_{r,s} = R_{r,1} + R_{r,2} for r <= 2 < s
N_.add("SeedRowOne", R[0][0] + R[0][1]); N_.add("SeedRowTwo", R[1][0] + R[1][1])
res = subprocess.run([sys.executable, "-I", os.path.join(HERE, "general_m_check.py")], capture_output=True, text=True, check=True)
assert "False" not in res.stdout and res.stdout.count("brute-force Psi == 0: True") == 4, res.stdout
for e in ("1/10", "1/100"):
    assert sum(1 for ln in res.stdout.splitlines() if f"eps={e}:" in ln) == 3
N_.add("EpsA", F(1, 10)); N_.add("EpsB", F(1, 100))
say("D: seed alpha =", seed, "| general_m_check.py: all True\n" + res.stdout.strip())

# ---------------------------------------------------------------- E. Eq. (prob_gram) with complex states, and tolerances
# E1: the Gram formula P = (1/mu) sum_{s,t} prod_k A[k,s(k)] conj(A[k,t(k)]) J[t(k), s(k)], J_ab = <phi_a|phi_b>,
#     against the norm of the output vector, for random complex states and a bunched event (mu = 2).
rng = np.random.default_rng(2026)
for trial in range(5):
    Xr = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); Ur, _ = np.linalg.qr(Xr)
    phc = [(lambda v: v/np.linalg.norm(v))(rng.normal(size=2) + 1j*rng.normal(size=2)) for _ in range(3)]
    A3 = Ur[[0, 1, 1], :3]; mu3 = 2
    vec3 = np.zeros((2,)*3, dtype=complex)
    for sg in itertools.permutations(range(3)):
        t = np.array(1, dtype=complex)
        for k in range(3): t = np.multiply.outer(t, phc[sg[k]])
        vec3 += np.prod([A3[k, sg[k]] for k in range(3)])*t
    Pvec = np.vdot(vec3, vec3).real/mu3
    Jc = np.array([[np.vdot(phc[a], phc[b]) for b in range(3)] for a in range(3)])
    Pg = sum(np.prod([A3[k, sg[k]]*np.conj(A3[k, tu[k]])*Jc[tu[k], sg[k]] for k in range(3)])
             for sg in itertools.permutations(range(3)) for tu in itertools.permutations(range(3)))/mu3
    Pwrong = sum(np.prod([A3[k, sg[k]]*np.conj(A3[k, tu[k]])*Jc[sg[k], tu[k]] for k in range(3)])
                 for sg in itertools.permutations(range(3)) for tu in itertools.permutations(range(3))).real/mu3
    assert abs(Pg.imag) < 1e-12 and abs(Pg.real - Pvec) < 1e-12
    if trial == 0: say("E1: Gram formula, complex states: vector", Pvec, "formula", Pg.real, "(transposed J:", Pwrong, ")")
# E2: tolerance of the witness. (a) polarization error: P(t) with t = tan(delta), so P/P_cl = (coef/P_cl) sin^2(delta).
TolPol = coef / Pcl4
N_.add("TolPolRatio", float(TolPol), digits=3)
N_.add("TolPolOneDeg", float(TolPol)*math.sin(math.radians(1))**2*1e5, digits=1)
# (b) temporal mismatch: internal state |phi_k> (x) |xi_k>, <xi_a|xi_b> = 1 - eta (a != b), so the Gram matrix is
#     J_ab = <phi_a|phi_b> ((1 - eta) + eta delta_ab).  P(eta) is a polynomial; exact coefficients.
perms4 = [p for p in itertools.permutations(range(4)) if math.prod(M4[k][p[k]] for k in range(4)) != 0]
den4 = math.prod(1 + x*x for x in r4)
poly = [F(0)]*5                                       # coefficients of (1 - eta)^j, j = number of k with p(k) != q(k)
for p in perms4:
    for q in perms4:
        w = math.prod(M4[k][p[k]]*M4[k][q[k]]*(1 + r4[p[k]]*r4[q[k]]) for k in range(4)) / 16 / den4
        poly[sum(1 for k in range(4) if p[k] != q[k])] += w
def P_eta(e): return sum(cf*(1 - e)**j for j, cf in enumerate(poly))
assert P_eta(F(0)) == 0 and P_eta(F(1)) == Pcl4
slope = -sum(j*cf for j, cf in enumerate(poly))         # dP/deta at eta = 0
assert slope > 0
for e in (F(1, 10), F(1, 1000)):                      # cross-check against the Gram formula evaluated directly
    Jn = [[(1 + r4[a]*r4[b])*((1 - e) if a != b else 1) for b in range(4)] for a in range(4)]
    assert sum(math.prod(M4[k][p[k]]*M4[k][q[k]]*Jn[q[k]][p[k]] for k in range(4)) for p in perms4 for q in perms4) / 16 / den4 == P_eta(e)
N_.add("TolEtaCoeff", slope); N_.add("TolEtaRatio", float(slope/Pcl4), digits=2)
say("E2: P/P_cl =", float(TolPol), "sin^2(delta); P(eta) =", slope, "eta + O(eta^2), P/P_cl =", float(slope/Pcl4), "eta")

# E3: tolerance per unit of visibility loss, photon by photon (exact).  If photon k's internal state is
#     sqrt(1-e) |ideal> + sqrt(e) |err>, |err> orthogonal to |ideal>, then Psi = sqrt(e) Psi(err) because Psi(ideal) = 0,
#     so P = e * P(err) EXACTLY: P_k^pol (err = the orthogonal polarization) or P_k^t (err in a private timing mode).
def P_gram4(states, private=()):
    """Gram formula (prob_gram), real states (u, v) unnormalized; photons in `private` are fully distinguishable."""
    J = [[(F(1) if a == b else F(0)) if (a in private or b in private) and a != b else
          states[a][0]*states[b][0] + states[a][1]*states[b][1] for b in range(4)] for a in range(4)]
    for a in private: J[a][a] = states[a][0]**2 + states[a][1]**2
    return sum(math.prod(M4[k][p[k]]*M4[k][q[k]]*J[q[k]][p[k]] for k in range(4)) for p in perms4 for q in perms4) / 16 \
        / math.prod(u*u + w*w for u, w in states)
assert P_gram4(st4) == 0
cpol, ctim = [], []
for k in range(4):
    u, w = st4[k]; perp = (-w, u)
    S = list(st4); S[k] = perp; cpol.append(P_gram4(S)/Pcl4)
    assert prob(M4, 2, S) == P_gram4(S)                               # vector and Gram formula agree
    ctim.append(P_gram4(st4, private=(k,))/Pcl4)
    # exactness of P = e P_k^pol: rotate photon k by the rational angle with (cos, sin) = (3/5, 4/5), e = 16/25
    S2 = list(st4); S2[k] = (F(3, 5)*u + F(4, 5)*perp[0], F(3, 5)*w + F(4, 5)*perp[1])
    assert prob(M4, 2, S2) == F(16, 25)*cpol[k]*Pcl4
    # exactness of P = e P_k^t: temporal overlap 3/5 with the common mode (e = 16/25), Gram entries of photon k scaled by 3/5
    Jt = [[(st4[a][0]*st4[b][0] + st4[a][1]*st4[b][1])*(F(3, 5) if (a == k) != (b == k) else 1) for b in range(4)] for a in range(4)]
    Pt = sum(math.prod(M4[kk][p[kk]]*M4[kk][q[kk]]*Jt[q[kk]][p[kk]] for kk in range(4)) for p in perms4 for q in perms4) / 16 / den4
    assert Pt == F(16, 25)*ctim[k]*Pcl4
assert cpol[0] == coef/Pcl4 and sum(ctim)*Pcl4 == slope            # photon 1 = Eq. (sensitivity); symmetric slope = sum
assert all(ctim[k] >= cpol[k] for k in range(4))
assert cpol[0] == min(cpol) and ctim[1] == cpol[1] and ctim[3] == cpol[3] and ctim[0] > cpol[0] and ctim[2] > cpol[2]   # text claims
N_.add("TolPolMax", float(max(cpol)), digits=2)
N_.add("TolTimMin", float(min(ctim)), digits=2); N_.add("TolTimMax", float(max(ctim)), digits=2)
N_.add("TolRatioOne", float(ctim[0]/cpol[0]), digits=1)
N_.add("TolPolOneExact", cpol[0]); N_.add("TolTimOneExact", ctim[0]); N_.add("TolTimOneDec", float(ctim[0]), digits=2)
N_.add("TolEtaHalf", float(slope/Pcl4/2), digits=2)
say("E3: per photon P_k^pol/P_cl =", [str(x) for x in cpol], " P_k^t/P_cl =", [str(x) for x in ctim])
# E4: feasibility.  All four photons with temporal overlap 1 - eta (symmetric model), pairwise HOM visibility V = (1 - eta)^2.
#     Floor f = P/P_cl at the witness; signal g = P/P_cl after the identification phi_2 := phi_1 (largest entry of Table 2),
#     in the same imperfect model.  5-sigma separation of two Poisson counts with means f n and g n needs
#     n >= 25 (f + g)/(g - f)^2 fourfold events at the classical level (n = R_cl T).
def poly_eta(states):
    pl = [F(0)]*5; dn = math.prod(u*u + w*w for u, w in states)
    for p in perms4:
        for q in perms4:
            wgt = math.prod(M4[k][p[k]]*M4[k][q[k]]*(states[p[k]][0]*states[q[k]][0] + states[p[k]][1]*states[q[k]][1]) for k in range(4)) / 16 / dn
            pl[sum(1 for k in range(4) if p[k] != q[k])] += wgt
    return pl
assert poly_eta(st4) == poly
st_id = list(st4); st_id[1] = st4[0]
poly_id = poly_eta(st_id)
assert sum(poly_id) == tab[(1, 2)] and tab[(1, 2)] == max(tab.values())
N_.add("IdOneTwoRatio", float(tab[(1, 2)]/Pcl4), digits=3); assert tab[(1, 2)]/Pcl4 == F(576, 1685)
others = [tab[k]/Pcl4 for k in tab if k != (1, 2)]               # the other five pairs (review R4 proofs 4)
N_.add("IdOtherMin", float(min(others)), digits=3); N_.add("IdOtherMax", float(max(others)), digits=3)
say("A: pair-identification ratios P/P_cl:", {k: round(float(v/Pcl4), 4) for k, v in tab.items()})
ev = lambda pl, eta: sum(float(cf)*(1 - eta)**j for j, cf in enumerate(pl)) / float(Pcl4)
def feas(V):
    eta = 1 - math.sqrt(V); f = ev(poly, eta); g = ev(poly_id, eta)
    return f, g, math.ceil(25*(f + g)/(g - f)**2)
fA, gA, nA = feas(0.99); fB, gB, nB = feas(0.90)
assert 0 < fA < 0.01 and nA < 100 and fB < gB/2
N_.add("FeasVA", 0.99, digits=2); N_.add("FeasFloorA", fA, digits=4); N_.add("FeasSignalA", gA, digits=3); N_.add("FeasCountsA", nA)
N_.add("FeasVB", 0.90, digits=2); N_.add("FeasFloorB", fB, digits=3); N_.add("FeasSignalB", gB, digits=3); N_.add("FeasCountsB", nB); assert nB == 143
# Absolute scale (literature, not computed here): four-photon rate 151 Hz of a demultiplexed quantum-dot source
# (Wang et al., Nat. Photon. 11, 361 (2017), arXiv:1612.06956 abstract); SPDC fourfolds of Jones et al. (PRL 125, 123603 (2020),
# arXiv:2001.08125, Fig. 4d,e captions): 6012-6455 total fourfold counts per point, 1740 + 2160 of them from double emission.
R4 = 151; Rcl = float(Pcl4)*R4; tB = nB/Rcl
jones_bg = (1740 + 2160) / ((6012 + 6455)/2)
assert 19 < Rcl < 21 and 6 < tB < 8 and 0.6 < jones_bg < 0.65
N_.add("FeasRateLit", R4); N_.add("FeasRcl", Rcl, digits=0); N_.add("FeasTimeB", tB, digits=0)
N_.add("FeasCountsTotB", 2*nB)
N_.add("JonesCountsLo", "6000"); N_.add("JonesBgPct", round(100*jones_bg))
say("E4: V=0.99: floor", fA, "signal", gA, "counts", nA, "| V=0.90: floor", fB, "signal", gB, "counts", nB)
# Fig. 2 data (log-log): x = log10(e), e = 1 - V_1 the visibility loss of each imperfect photon with an ideal copy,
# y = log10(P/P_cl).  (a), (b): photon 1 only, e = epsilon.  (c), (d): all four photons, e = eta (symmetric model).
xs_ = [10**(-3 + i/10) for i in range(21)]
coords = lambda ys: " ".join(f"({math.log10(x):.3f},{math.log10(y):.3f})" for x, y in zip(xs_, ys))
N_.add("FigPolOne", coords([float(cpol[0])*x for x in xs_]))
N_.add("FigTimOne", coords([float(ctim[0])*x for x in xs_]))
N_.add("FigAll", coords([ev(poly, x) for x in xs_]))
N_.add("FigId", coords([ev(poly_id, x) for x in xs_]))
# right-end heights (log10 at 1 - V_1 = 0.1) for the direct curve labels (a)-(d) of Fig. 2
N_.add("FigEndA", math.log10(float(cpol[0])*0.1), digits=3); N_.add("FigEndB", math.log10(float(ctim[0])*0.1), digits=3)
N_.add("FigEndC", math.log10(ev(poly, 0.1)), digits=3); N_.add("FigEndD", math.log10(ev(poly_id, 0.1)), digits=3)
assert all(abs(ev(poly, x)/(float(slope/Pcl4)*x) - 1) < 0.1 for x in xs_)          # (c) is linear to 10% on the plotted range
assert min(math.log10(float(cpol[0])*x) for x in xs_) > -4.5 and max(ev(poly_id, x) for x in xs_) < 1

N_.write()
with open(os.path.join(HERE, "make_numbers_output.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(log) + "\n")
new_txt = open(TMP, encoding="utf-8").read()
old_txt = open(OUT, encoding="utf-8").read() if os.path.exists(OUT) else None
if "--write" in sys.argv or old_txt is None:
    os.replace(TMP, OUT); print("wrote", os.path.normpath(OUT), "with", len(N_.items), "macros")
elif new_txt == old_txt:
    os.remove(TMP); print("numbers.tex is up to date (", len(N_.items), "macros )")
else:
    import difflib
    sys.stdout.writelines(difflib.unified_diff(old_txt.splitlines(True), new_txt.splitlines(True), "numbers.tex", "numbers.tex.new"))
    print("numbers.tex is OUT OF DATE; rerun with --write"); sys.exit(1)
