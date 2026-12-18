# Fast search for a nice exact N=6 (m=3) irreducible zero in the m-singlet network U_3(Q), Q rational in SO(3).
# per(Q o D), D_rs = x_s - y_r, is affine in x_1 -> x_1 = -beta/alpha exactly. Integer arithmetic only.
import itertools, sys
from fractions import Fraction as F
def per3(M):
    return (M[0][0]*M[1][1]*M[2][2] + M[0][0]*M[1][2]*M[2][1] + M[0][1]*M[1][0]*M[2][2]
          + M[0][1]*M[1][2]*M[2][0] + M[0][2]*M[1][0]*M[2][1] + M[0][2]*M[1][1]*M[2][0])
bases = {"Q3": [[1,2,2],[2,1,-2],[-2,2,-1]], "Q7": [[3,-2,6],[6,3,-2],[-2,6,3]], "Q9": [[7,4,4],[4,1,-8],[-4,8,-1]]}
L = int(sys.argv[1]) if len(sys.argv) > 1 else 6
R = range(-L, L+1)
res = []
for name, Q in bases.items():
    for y in itertools.permutations(R, 3):
        for x2, x3 in itertools.permutations(R, 2):
            if len({*y, x2, x3}) < 5: continue
            xs = [None, x2, x3]
            Ma = [[Q[r][0]] + [Q[r][s]*(xs[s]-y[r]) for s in (1, 2)] for r in range(3)]
            Mb = [[-Q[r][0]*y[r]] + [Q[r][s]*(xs[s]-y[r]) for s in (1, 2)] for r in range(3)]
            a, b = per3(Ma), per3(Mb)
            if a == 0 or b % a: continue
            x1 = -b // a
            sl = [x1, y[0], x2, y[1], x3, y[2]]
            if len(set(sl)) < 6 or any(1 + p*q == 0 for p, q in itertools.combinations(sl, 2)): continue
            res.append(((max(map(abs, sl)), sum(map(abs, sl))), name, sl))
res.sort()
print("solutions:", len(res))
for r in res[:30]: print(r)
