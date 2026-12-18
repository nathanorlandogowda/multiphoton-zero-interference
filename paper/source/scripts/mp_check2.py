# Independent second check of the multiphoton paper's computed claims.
# Method: build the output vector in (C^d)^{(x)N} directly (no Gram formula).
import itertools, numpy as np, sympy as sp
from fractions import Fraction as F

def outvec(A, phis):
    N = len(phis); d = len(phis[0]); v = np.zeros((d,)*N, dtype=complex)
    for s in itertools.permutations(range(N)):
        a = np.prod([A[k][s[k]] for k in range(N)])
        if a == 0: continue
        t = np.array(1, dtype=complex)
        for k in range(N): t = np.multiply.outer(t, phis[s[k]])
        v += a * t
    return v
def P(A, phis):  return float(np.vdot(outvec(A, phis), outvec(A, phis)).real)
def Pcl(A):
    N = len(A); return float(sum(np.prod([abs(A[k][s[k]])**2 for k in range(N)]) for s in itertools.permutations(range(N))))
nz = lambda r: np.array([1, r], dtype=complex) / np.sqrt(1 + abs(r)**2)
c, s = 3/5, 4/5
U = np.array([[-c,1,s,0],[c,1,-s,0],[s,0,c,-1],[s,0,c,1]]) / np.sqrt(2)
base = [nz(0), nz(4), nz(1), nz(-3)]
print("witness P =", P(U, base), " P_cl =", Pcl(U), "(337/2500 =", 337/2500, ")")
# (a) sensitivity curve P(t) = 441 t^2 / (53125 (1+t^2))
for t in [0.5, -2, 3, 0.01]:
    ph = [nz(t)] + base[1:]
    print(f"t={t}: P={P(U, ph):.12g}  formula={441*t*t/(53125*(1+t*t)):.12g}")
# (b) Table 2 pair identifications
tab = {(0,1): 144/3125, (0,2): 882/53125, (0,3): 162/10625, (1,2): 7938/903125, (1,3): 882/180625, (2,3): 144/10625}
for (i, j), val in tab.items():
    ph = list(base); ph[j] = ph[i]
    print(f"identify ({i+1},{j+1}): P={P(U, ph):.10f} table={val:.10f}")
# (c) 5-port example: slopes (0,1,i,-1), chi=-i
phis = [nz(0), nz(1), nz(1j), nz(-1)]
det = lambda p, q: p[0]*q[1] - p[1]*q[0]
chi = det(phis[1], phis[2]) * det(phis[0], phis[3]) / (det(phis[1], phis[0]) * det(phis[2], phis[3]))
V0 = np.array([[1, 1], [1, -chi]]); sv = np.linalg.svd(V0, compute_uv=False); V = V0 / sv[0]
Mw = np.eye(2) - V.conj().T @ V; ev, evec = np.linalg.eigh(Mw); w = np.sqrt(max(ev[-1], 0)) * evec[:, -1].conj()
cols = np.vstack([V, w[None, :]])                      # 3x2 with orthonormal columns
Q, _ = np.linalg.qr(np.hstack([cols, np.random.default_rng(1).normal(size=(3, 1))]))
third = Q[:, 2] - cols @ (cols.conj().T @ Q[:, 2]); third /= np.linalg.norm(third)
W3 = np.hstack([cols, third[:, None]])
em, ep, e5 = np.array([-1,1,0,0,0])/np.sqrt(2), np.array([0,0,1,1,0])/np.sqrt(2), np.eye(5)[4]
f1, f2 = np.array([1,1,0,0,0])/np.sqrt(2), np.array([0,0,-1,1,0])/np.sqrt(2)
Bin = np.column_stack([em, ep, e5]); U5 = np.zeros((5, 5), dtype=complex)
# input mode 1 -> Bin @ W3[:,0], mode 3 -> Bin @ W3[:,1], mode 5 -> Bin @ W3[:,2], mode 2 -> f1, mode 4 -> f2
U5[:, 0] = Bin @ W3[:, 0]; U5[:, 2] = Bin @ W3[:, 1]; U5[:, 4] = Bin @ W3[:, 2]; U5[:, 1] = f1; U5[:, 3] = f2
print("chi =", np.round(chi, 12), " U5 unitary:", np.allclose(U5.conj().T @ U5, np.eye(5)))
A4 = U5[:4, :4]
print("5-port: P =", P(A4, phis), " P_cl =", Pcl(A4), " paper (3-2sqrt2)/4 =", (3-2*np.sqrt(2))/4)
# (d) N=6 irreducible: slopes (0,5,1,-2,2,-4); find Q in SO(3) with per(Q o D)=0, all entries nonzero
r = [0, 5, 1, -2, 2, -4]; ph6 = [nz(x) for x in r]
D = np.array([[det(ph6[2*a+1], ph6[2*b]) for b in range(3)] for a in range(3)])
def rot(a, b, g):
    Rz = lambda t: np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
    Ry = lambda t: np.array([[np.cos(t), 0, np.sin(t)], [0, 1, 0], [-np.sin(t), 0, np.cos(t)]])
    return Rz(a) @ Ry(b) @ Rz(g)
per3 = lambda M: sum(np.prod([M[k][s[k]] for k in range(3)]) for s in itertools.permutations(range(3)))
from scipy.optimize import brentq
f = lambda t: per3(rot(0.7, t, 0.5) * D).real
ts = np.linspace(0.05, 3.0, 400); vals = [f(t) for t in ts]
roots = [brentq(f, ts[i], ts[i+1]) for i in range(len(ts)-1) if vals[i]*vals[i+1] < 0]
for t0 in roots:
    Qm = rot(0.7, t0, 0.5)
    if np.min(np.abs(Qm)) < 1e-3: continue
    U6 = np.zeros((6, 6))
    for a in range(3):
        U6[2*a, 2*a+1] = U6[2*a+1, 2*a+1] = 1/np.sqrt(2)
        for b in range(3):
            U6[2*a, 2*b] = -Qm[a, b]/np.sqrt(2); U6[2*a+1, 2*b] = Qm[a, b]/np.sqrt(2)
    print(f"N=6: t={t0:.6f} min|Q|={np.min(np.abs(Qm)):.4f} orth={np.allclose(U6.T@U6, np.eye(6))} P={P(U6, ph6):.3e} P_cl={Pcl(U6):.6f}")
    print("   overlaps |J|^2 range:", min(abs(np.vdot(ph6[i], ph6[j]))**2 for i in range(6) for j in range(i+1, 6)), max(abs(np.vdot(ph6[i], ph6[j]))**2 for i in range(6) for j in range(i+1, 6)))
    break
