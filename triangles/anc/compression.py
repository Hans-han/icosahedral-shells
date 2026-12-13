"""Uniform dilation test for the exact K4 example, without using rounded coordinates."""
from octa import distances, root, F
def g(t):return t**-6-t**-12
def floor(x):return x.numerator//x.denominator
T=10**14
L=U=0
for q in distances:
    r=root(q)
    lo,hi=r.lo-F('.014'),r.hi+F('.014')
    assert lo>0
    L+=floor(T*min(g(lo),g(hi)))
    U-=floor(-T*lo**-12)
assert L>0 and F(L*L,T*U)>F('.02126')
print('PASS compression. Numerators over 10^14:',L,U)
