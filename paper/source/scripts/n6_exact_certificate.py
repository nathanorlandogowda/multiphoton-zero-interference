# Exact certificate for the irreducible 6-photon zero (Theorem 4.1 Part 2 replacement).
# Program 1 of 2: brute-force output VECTOR in (Q^2)^{(x)6} over all 720 permutations, exact rationals.
# No use of the m-singlet formula for the zero itself (the formula is checked separately at the end).
# Standard library only. Run: python -I n6_exact_certificate.py
import itertools, math
from fractions import Fraction as F

m = 3; N = 2*m
Qt = [[3, -2, 6], [6, 3, -2], [-2, 6, 3]]          # Q = Qt/7, circulant, rational rotation
Q = [[F(v, 7) for v in row] for row in Qt]
r = [F(0), F(4), F(2), F(-2), F(1), F(3)]         # polarization slopes: photon k has state (1, r_k)/sqrt(1+r_k^2)
x = [r[0], r[2], r[4]]                            # signal photons 1,3,5
y = [r[1], r[3], r[5]]                            # reference photons 2,4,6

def matmul(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def T(A): return [list(c) for c in zip(*A)]
I = lambda n: [[F(int(i == j)) for j in range(n)] for i in range(n)]
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def per(M):
    n = len(M); return sum(math.prod(M[k][s[k]] for k in range(n)) for s in itertools.permutations(range(n)))

out = []
def say(*a):
    s = " ".join(str(t) for t in a); print(s); out.append(s)

# 1. Q in SO(3), entrywise nonzero
say("[1] Q^T Q = I:", matmul(T(Q), Q) == I(3), "| det Q =", det3(Q), "| all Q entries nonzero:", all(v != 0 for row in Q for v in row),
    "| min |Q_rs| =", min(abs(v) for row in Q for v in row))

# 2. M = sqrt(2) U  (U = U_3(Q) of Thm 4.1: (U)_{2r-1,2r}=(U)_{2r,2r}=1/sqrt2, -(U)_{2r-1,2s-1}=(U)_{2r,2s-1}=Q_rs/sqrt2)
M = [[F(0)]*N for _ in range(N)]
for a in range(m):
    M[2*a][2*a+1] = F(1); M[2*a+1][2*a+1] = F(1)
    for b in range(m):
        M[2*a][2*b] = -Q[a][b]; M[2*a+1][2*b] = Q[a][b]
say("[2] M^T M = 2 I (so U = M/sqrt2 is real orthogonal):", matmul(T(M), M) == [[2*v for v in row] for row in I(N)])
say("    M =", [[str(v) for v in row] for row in M])

# 3. brute-force output vector  Psi~ = sum_sigma prod_k M[k][sigma(k)] (x)_k (1, r_{sigma(k)})
def psi(slopes):
    v = {}
    for s in itertools.permutations(range(N)):
        a = math.prod(M[k][s[k]] for k in range(N))
        if a == 0: continue
        # expand (x)_k (1, slope_{s(k)}) : component for bit pattern b has weight prod slope^b
        for bits in itertools.product((0, 1), repeat=N):
            w = a
            for k in range(N):
                if bits[k]: w *= slopes[s[k]]
            if w: v[bits] = v.get(bits, F(0)) + w
    return {k: c for k, c in v.items() if c != 0}
nonzero_perms = sum(1 for s in itertools.permutations(range(N)) if math.prod(M[k][s[k]] for k in range(N)) != 0)
V = psi(r)
say("[3] contributing permutations:", nonzero_perms, "of 720 | nonzero components of Psi (out of 64):", len(V), "=> P = 0 EXACTLY" if not V else "=> NOT ZERO")
norm2 = math.prod(1 + s*s for s in r)               # prod_k (1 + r_k^2)
def P_of(slopes):
    W = psi(slopes); return sum(c*c for c in W.values()) / 64 / math.prod(1 + s*s for s in slopes)

# 4. classical probability
Pcl = per([[M[i][j]**2 / 2 for j in range(N)] for i in range(N)])
say("[4] P_cl = per(|U|^2) =", Pcl, "=", float(Pcl), "| 2^-3 per(Q o Q) =", per([[v*v for v in row] for row in Q]) / 8)

# 5. overlaps
ov = {(a+1, b+1): (1 + r[a]*r[b])**2 / ((1 + r[a]**2)*(1 + r[b]**2)) for a, b in itertools.combinations(range(N), 2)}
say("[5] all 15 |<phi_a|phi_b>|^2 in (0,1):", all(0 < v < 1 for v in ov.values()), "| min", min(ov.values()), "max", max(ov.values()))
say("    overlaps:", {k: str(v) for k, v in ov.items()})

# 6. irreducibility: support graph of U connected (U not a direct sum up to row/col permutations)
adj = {('i', j): set() for j in range(N)}; adj.update({('o', i): set() for i in range(N)})
for i in range(N):
    for j in range(N):
        if M[i][j] != 0: adj[('o', i)].add(('i', j)); adj[('i', j)].add(('o', i))
seen, stack = set(), [('i', 0)]
while stack:
    u = stack.pop()
    if u in seen: continue
    seen.add(u); stack += list(adj[u])
say("[6] support graph of U connected (no direct-sum splitting):", len(seen) == 2*N)

# 7. single-photon sensitivity: Psi~ is affine in r_k, Psi~(r_k + t) = t * Psi~(r_k + 1) since Psi~(r) = 0
for k in range(N):
    s1 = list(r); s1[k] += 1
    W = psi(s1); c2 = sum(c*c for c in W.values())
    ck = c2 / 64 / (norm2 / (1 + r[k]**2))         # P_k(t) = ck * t^2 / (1 + (r_k + t)^2)
    say(f"[7] photon {k+1}: P(r_{k+1} -> r_{k+1}+t) = {ck} t^2 / (1 + ({r[k]}+t)^2)   (>0 for t != 0: {ck > 0})")

# 8. identify any pair (phi_j := phi_i)
for i, j in itertools.combinations(range(N), 2):
    s1 = list(r); s1[j] = r[i]
    say(f"[8] identify ({i+1},{j+1}): P = {P_of(s1)}")

# 9. consistency with the m-singlet formula Psi~ = per(B~) (x) Psi^-  on random rational slopes
import random
rnd = random.Random(7)
ok = True
for trial in range(3):
    s1 = [F(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(N)]
    W = psi(s1)
    B = [[Q[a][b]*(s1[2*b] - s1[2*a+1]) for b in range(m)] for a in range(m)]   # det((1,y_a),(1,x_b)) = x_b - y_a
    pB = per(B)
    pred = {}
    for bits in itertools.product((0, 1), repeat=N):
        w = pB
        for a in range(m):
            p = (bits[2*a], bits[2*a+1])
            w *= {(0, 1): 1, (1, 0): -1}.get(p, 0)
        if w: pred[bits] = w
    ok &= (W == pred)
say("[9] brute-force vector equals per(B~) (x) singlets on 3 random rational instances:", ok)
B0 = [[Q[a][b]*(x[b] - y[a]) for b in range(m)] for a in range(m)]
say("    per(B~) at the example =", per(B0), "| B~ =", [[str(v) for v in row] for row in B0])
open("n6_certificate_output.txt", "w").write("\n".join(out) + "\n")
