# Check of the general-m construction in fixes.tex (rational Cayley perturbation of a reducible seed).
# Q_eps = (R (+) I_{m-2}) * Cay(eps*S), R = [[3,-4],[4,3]]/5, S_ij = +1 (i<j), -1 (i>j), Cay(K) = (I-K)(I+K)^{-1}.
# Slopes: x = (x_1(eps), 1, 5, 7, 9, ...), y = (4, -3, 6, 8, 10, ...); x_1(eps) = -beta/alpha solves per(Q_eps o D) = 0.
import itertools, math, sys
from fractions import Fraction as F
def inv(A):
    n = len(A); M = [list(row) + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [v/pv for v in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f*b for a, b in zip(M[i], M[c])]
    return [row[n:] for row in M]
mm = lambda A, B: [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def per(M):
    n = len(M); return sum(math.prod(M[k][s[k]] for k in range(n)) for s in itertools.permutations(range(n)))
def construct(m, eps):
    I = [[F(int(i == j)) for j in range(m)] for i in range(m)]
    S = [[F(0) if i == j else (F(1) if i < j else F(-1)) for j in range(m)] for i in range(m)]
    K = [[eps*v for v in row] for row in S]
    C = mm([[I[i][j] - K[i][j] for j in range(m)] for i in range(m)], inv([[I[i][j] + K[i][j] for j in range(m)] for i in range(m)]))
    Q0 = [row[:] for row in I]; Q0[0][0], Q0[0][1], Q0[1][0], Q0[1][1] = F(3, 5), F(-4, 5), F(4, 5), F(3, 5)
    Q = mm(Q0, C)
    xs = [None, F(1)] + [F(2*k + 1) for k in range(2, m)]     # 1, 5, 7, 9, ...
    ys = [F(4), F(-3)] + [F(2*k + 2) for k in range(2, m)]    # 4, -3, 6, 8, 10, ...
    def perB(x1):
        X = [x1] + xs[1:]; return per([[Q[a][b]*(X[b] - ys[a]) for b in range(m)] for a in range(m)])
    b0 = perB(F(0)); alpha = perB(F(1)) - b0
    x1 = -b0/alpha
    slopes = []
    for a in range(m): slopes += [([x1] + xs[1:])[a], ys[a]]
    return Q, slopes, alpha
def brute(Q, slopes):
    m = len(Q); N = 2*m
    M = [[F(0)]*N for _ in range(N)]
    for a in range(m):
        M[2*a][2*a+1] = M[2*a+1][2*a+1] = F(1)
        for b in range(m): M[2*a][2*b] = -Q[a][b]; M[2*a+1][2*b] = Q[a][b]
    assert mm([list(c) for c in zip(*M)], M) == [[F(2*int(i == j)) for j in range(N)] for i in range(N)]
    # enumerate contributing permutations only: reference photon 2a+1 (0-based) -> outputs 2a or 2a+1
    v = {}
    for tau in itertools.permutations(range(m)):
        for flips in itertools.product((0, 1), repeat=m):
            s = [None]*N
            for a in range(m):
                ref_out = 2*a + flips[a]; sig_out = 2*a + 1 - flips[a]
                s[ref_out] = 2*a + 1; s[sig_out] = 2*tau[a]
            amp = math.prod(M[k][s[k]] for k in range(N))
            if amp == 0: continue
            for bits in itertools.product((0, 1), repeat=N):
                w = amp
                for k in range(N):
                    if bits[k]: w *= slopes[s[k]]
                if w: v[bits] = v.get(bits, F(0)) + w
    return {k: c for k, c in v.items() if c != 0}
for m in (3, 4, 5):
    for eps in (F(1, 10), F(1, 100)):
        Q, sl, alpha = construct(m, eps)
        nz = all(v != 0 for row in Q for v in row)
        distinct = len(set(sl)) == len(sl)
        nonorth = all(1 + a*b != 0 for a, b in itertools.combinations(sl, 2))
        orth = mm([list(c) for c in zip(*Q)], Q) == [[F(int(i == j)) for j in range(m)] for i in range(m)]
        line = f"m={m} eps={eps}: Q orthogonal {orth}, entrywise nonzero {nz} (min|Q|={float(min(abs(v) for row in Q for v in row)):.4f}), alpha!=0 {alpha != 0}, x1={float(sl[0]):.6f}, slopes distinct {distinct}, no orthogonal pair {nonorth}"
        if m <= 4:
            V = brute(Q, sl); line += f", brute-force Psi == 0: {not V}"
        print(line)
