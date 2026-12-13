"""46-site sharpness example and exact template intervals."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
if not __debug__:raise RuntimeError('enable assertions')
class I:
 def __init__(self,x,y=None):self.lo,self.hi=(F(x),F(x if y is None else y))
 def __neg__(a):return I(-a.hi,-a.lo)
 def __add__(a,b):
  b=interval(b);return I(a.lo+b.lo,a.hi+b.hi)
 __radd__=__add__
 def __sub__(a,b):return a+(-b)
 def __rsub__(a,b):return -a+b
 def __mul__(a,b):
  b=interval(b);v=[i*j for i in [a.lo,a.hi] for j in [b.lo,b.hi]]
  return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=interval(b);assert b.lo>0;return a*I(F(1)/b.hi,F(1)/b.lo)
def interval(x):return x if isinstance(x,I) else I(x)
def root(x):
 x=interval(x);assert x.lo>=0
 u=10**18
 return I(F(isqrt(int(x.lo*u*u)),u),F(isqrt(int(x.hi*u*u))+1,u))
def vadd(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def sub(x,y):return vadd(x,neg(y))
def mul(t,x):return tuple(t*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def norm2(x):return dot(x,x)
from itertools import product
a=F('.96966241')
rt=root(5)
phi=(1+rt)/2
h=I(a)/root(2+phi)
A=h/a
B=h*phi/a
for x,i in [(h,509782),(h*phi,824844),(A,525731),(B,850651)]:
 assert F(2*i-1,2*10**6)<x.lo<=x.hi<F(2*i+1,2*10**6)
d=h*2
assert F('1.019563')<d.lo<d.hi<F('1.019564')
s0=2-2*rt/5
assert 12*(a**-6-1)**2+30*(d.lo**-6-1)**2<1 # coarse bound only
assert 12*(a**-6-1)**2+30*(d.hi**-6-1)**2<60*(s0.lo**3-1)**2/(5+2*s0.hi**6)+F('.004')
zero=(0,0,0)
def basis(i):return tuple(int(k==i) for k in range(3))
def addall(seq):
 v=zero
 for x in seq:v=vadd(v,x)
 return v
def avg(t):return mul(F(1,3),addall(t))
def cycle(x):return [x,(x[2],x[0],x[1]),(x[1],x[2],x[0])]
U=cycle((0,h,h*phi))
X=[zero]+[p for i,j in product([-1,1],repeat=2) for p in cycle((0,i*h,j*h*phi)) if (i,j)!=(1,1)]
M=avg(U)
n=mul(I(1)/root(3),(1,1,1))
W=[mul(d/root(2),basis(i)) for i in range(3)]
L=avg(W)
def send(x):
 y=sub(x,M)
 v=addall(mul(2*dot(y,sub(p,M))/(d*d),sub(q,L)) for p,q in zip(U,W))
 return vadd(L,sub(v,mul(dot(y,n),n)))
def sign(x,t):return tuple(k*j for k,j in zip(x,t))
Y=W+[neg(v) for v in W]
for t in product([-1,1],repeat=3):
 if t[0]*t[1]*t[2]==1:Y.extend(sign(send(x),t) for x in X)
assert len(Y)==46
distances=[interval(norm2(sub(x,y))) for x,y in combinations(Y,2)]
assert min(x.lo for x in distances)>F('.96966')**2
print('PASS template, 46 sites, 1035 squared distances, K4')
if __name__=='__main__':
 from pathlib import Path
 lines=['46','Four icosahedral shells. Central sites 7, 17, 27 and 37 (one-based). Ar is a display label.']
 for v in Y:
  lines.append('Ar '+' '.join('%.12f'%float((interval(q).hi+interval(q).lo)/2) for q in v))
 data='\n'.join(lines)+'\n'
 if Path('K4.xyz').exists():assert Path('K4.xyz').read_text()==data
 else:Path('K4.xyz').write_text(data)
