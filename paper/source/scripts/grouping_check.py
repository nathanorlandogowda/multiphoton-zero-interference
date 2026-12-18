# Assertion-1 (dual-basis) check on the N=4 witness: expand phi3, phi4 in the basis {phi1, phi2} (unnormalized (1,r)),
# Psi = sum_{i,j} a_i b_j Psi^{(i,j)}, Psi^{(i,j)} = output with photon 3 := copy of phi_i, photon 4 := copy of phi_j.
import itertools, math
from fractions import Fraction as F
c, s = F(3, 5), F(4, 5)
# sqrt2 * U(gamma) (paper eq. U_gamma), rows = outputs, cols = input photons
M = [[-c, 1, s, 0], [c, 1, -s, 0], [s, 0, c, -1], [s, 0, c, 1]]
def psi(states):
    v = {}
    for p in itertools.permutations(range(4)):
        a = math.prod(M[k][p[k]] for k in range(4))
        if a == 0: continue
        for bits in itertools.product((0, 1), repeat=4):
            w = a
            for k in range(4): w *= states[p[k]][bits[k]]
            if w: v[bits] = v.get(bits, 0) + w
    return {k: x for k, x in v.items() if x != 0}
ph = {1: (F(1), F(0)), 2: (F(1), F(4)), 3: (F(1), F(1)), 4: (F(1), F(-3))}
a = (F(3, 4), F(1, 4)); b = (F(7, 4), F(-3, 4))      # phi3 = a1 phi1 + a2 phi2, phi4 = b1 phi1 + b2 phi2
assert tuple(a[0]*ph[1][t] + a[1]*ph[2][t] for t in range(2)) == ph[3]
assert tuple(b[0]*ph[1][t] + b[1]*ph[2][t] for t in range(2)) == ph[4]
print("full witness Psi (sqrt2-scaled, unnormalized) nonzero comps:", len(psi([ph[1], ph[2], ph[3], ph[4]])))
total = {}
for i, j in itertools.product((1, 2), repeat=2):
    V = psi([ph[1], ph[2], ph[i], ph[j]])
    w = a[i-1]*b[j-1]
    print(f"grouping (3:=phi{i}, 4:=phi{j}) weight {w}: Psi^(ij) =", {k: str(x) for k, x in V.items()})
    for k, x in V.items(): total[k] = total.get(k, 0) + w*x
print("sum of weighted groupings:", {k: x for k, x in total.items() if x != 0})
