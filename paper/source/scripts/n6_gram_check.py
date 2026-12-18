# Program 2 of 2 (independent of program 1): Shchesnovich's Gram-matrix formula
#   P = sum_{sigma,tau} prod_k A[k,sigma k] conj(A[k,tau k]) J[tau k, sigma k],  J_ab = <phi_a|phi_b>
# (index order matters for complex states; here everything is real, but the code is written for the general case)
# with NORMALIZED states and U = M/sqrt(2) built from scratch in SymPy (exact sqrt), plus a float cross-check.
import itertools, sympy as sp, numpy as np
Q = sp.Matrix([[3, -2, 6], [6, 3, -2], [-2, 6, 3]]) / 7
r = [0, 4, 2, -2, 1, 3]
m, N = 3, 6
U = sp.zeros(N, N)
for a in range(m):
    U[2*a, 2*a+1] = U[2*a+1, 2*a+1] = 1/sp.sqrt(2)
    for b in range(m):
        U[2*a, 2*b] = -Q[a, b]/sp.sqrt(2); U[2*a+1, 2*b] = Q[a, b]/sp.sqrt(2)
assert sp.simplify(U.T*U - sp.eye(N)) == sp.zeros(N, N)
phi = [sp.Matrix([1, s])/sp.sqrt(1 + s*s) for s in r]
J = sp.Matrix(N, N, lambda a, b: sp.nsimplify((phi[a].H*phi[b])[0]))
perms = [s for s in itertools.permutations(range(N)) if all(U[k, s[k]] != 0 for k in range(N))]
P = sum(sp.prod([U[k, s[k]]*sp.conjugate(U[k, t[k]])*J[t[k], s[k]] for k in range(N)]) for s in perms for t in perms)
P = sp.nsimplify(sp.simplify(P))
Pcl = sum(sp.prod([U[k, s[k]]**2 for k in range(N)]) for s in perms)
print("contributing permutations:", len(perms))
print("Gram-formula P =", P, "| P_cl =", sp.nsimplify(Pcl), "=", float(Pcl))
# float cross-check with a random unitary-invariant view: build the 64-dim vector numerically
Un = np.array(U.evalf(30).tolist(), dtype=float); ph = [np.array([1.0, s])/np.sqrt(1+s*s) for s in r]
v = np.zeros((2,)*N)
for s in itertools.permutations(range(N)):
    a = np.prod([Un[k, s[k]] for k in range(N)])
    if a == 0: continue
    t = np.array(1.0)
    for k in range(N): t = np.multiply.outer(t, ph[s[k]])
    v += a*t
print("float |Psi|^2 =", float((v*v).sum()))
