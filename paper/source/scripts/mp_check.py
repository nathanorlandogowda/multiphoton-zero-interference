# independent check: build the 4-photon output vector in (C^2)^4 directly
from fractions import Fraction as F
from itertools import permutations
import math
s=F(1)  # we keep U*sqrt2 and phis unnormalised, fix scale at the end
U=[[F(-3,5),1,F(4,5),0],[F(3,5),1,F(-4,5),0],[F(4,5),0,F(3,5),-1],[F(4,5),0,F(3,5),1]]
r=[0,4,1,-3]; ph=[(1,x) for x in r]; nrm=[1+x*x for x in r]
vec={}
for sg in permutations(range(4)):
    a=1
    for k in range(4): a*=U[k][sg[k]]
    if a==0: continue
    # tensor product of phi_{sg(k)}, weight a/sqrt(prod nrm) -- prod nrm is sg-independent
    for bits in range(16):
        c=a
        for k in range(4): c*=ph[sg[k]][(bits>>k)&1]
        vec[bits]=vec.get(bits,0)+c
P=sum(v*v for v in vec.values())/(16*math.prod(nrm))  # /sqrt2^8 = /16
Pcl=sum((math.prod(U[k][sg[k]] for k in range(4)))**2 for sg in permutations(range(4)))/16
print("P =",P,"  P_cl =",Pcl)
# check orthogonality
print(all(sum(U[k][i]*U[k][j] for k in range(4))==(2 if i==j else 0) for i in range(4) for j in range(4)))
