"""Run in the same directory as verify_shell.py. No external packages."""
from verify_shell import Q, f, a,b,ll,lh,area_der,integral,roots
from itertools import product
from math import sqrt,sin,cos,pi,dist
import csv
if not __debug__: raise RuntimeError("Run without -O.")
# Relative template threshold.
lo,hi=roots(Q(5))
e1=(1-2/lo)/3
e2=(1-2/hi)/3
assert Q('.0351909363')<e1<e2<Q('.0351909364')
assert (1+e2)**2*(3-6/hi)<(Q('.724')-4*e2)**2
assert 1-e2>Q('.9648')
# Squared separation between inner and outer rings and within a ring.
assert Q(4,5)*(2-2*(hi+1)/4)+(Q(1,1)/hi+(1-e2)/2)**2>1
assert Q(4,5)*(2-2*(hi-1)/4)>1
assert Q(4,5)+((1-e2)/2)**2>1
print("Template threshold interval",float(e1),float(e2))
# Coordinates at equality, for visualization only.
c=1/sqrt(5); h=2*c; e=(1-2*c)/3; t=1-e
def ring(z,offset):
    return [(h*cos(2*pi*(i+offset)/5),h*sin(2*pi*(i+offset)/5),z) for i in range(5)]
A=(0.,0.,0.);B=(0.,0.,t)
P=[A,B,(0.,0.,-1.),(0.,0.,t+1.)]+ring(t/2,0)+ring(-c,.5)+ring(t+c,.5)
assert len(P)==19
assert abs(min(dist(p,q) for i,p in enumerate(P) for q in P[:i])-t)<1e-12
for z,sign,pole,outer in [(0,1,2,9),(t,-1,3,14)]:
    ideal=[(0.,0.,z+sign),(0.,0.,z-sign)]+ring(z+sign*c,0)+ring(z-sign*c,.5)
    actual=[B if sign==1 else A,P[pole]]+P[4:9]+P[outer:outer+5]
    assert abs(max(map(dist,ideal,actual))-e)<1e-12
with open('boundary19.csv','w',newline='') as fp:
    w=csv.writer(fp)
    w.writerows(P)
print('19-site numerical cross-check, min spacing',t)
# Stronger scalar restriction near equality.
eps=Q('.004')
assert f(b)-ll*(a-1)*area_der(Q(1),Q(1)) < -eps
for i in range(1200,2000):
    assert f(Q(i,1000))>f(b)+lh*integral(1105,i+1)+eps
assert a-Q('1.04')>0 and (a-Q('1.04'))**2>eps
assert Q('1.17')>b and (Q('1.17')-b)**2>eps
assert (a-Q('1.077'))**2>eps/5 and (Q('1.134')-b)**2>eps/5
def bounds(l,u):
    for i in range(l,u):
        p,q=Q(i,10000)**3,Q(i+1,10000)**3
        yl,yh=(5+2*p)/(5+2*q*q),(5+2*q)/(5+2*p*p)
        yield p*yl,q*yh,yl,yh
for xl,xh,yl,yh in bounds(10400,11700):
    assert xl>1 and f(Q('1.17'))+eps<Q('.25')
    assert yl>Q('.809') and yh<Q('.963')
assert Q('.064')**2>eps
assert Q('.995')**-6>Q('1.027') and Q('1.055')**-6<Q('.745')
for xl,xh,yl,yh in bounds(10770,11340):
    assert xl>Q('1.15') and xh<Q('1.25')
assert Q('.4')*Q('.05')**2>eps/5
assert Q('.99')**-6<Q('1.063') and Q('.94')**-6>Q('1.449')
assert Q('.48')/Q('1.063')>Q('.4')
assert Q('.2')*(Q('1.15')-Q('1.063'))**2>eps/5
assert Q('.48')*(Q('1.449')-Q('1.30'))**2/Q('1.449')>eps/5
print('Incidence bounds verified')
# Covering and witness counts.
assert Q('.781')**2 < 1-Q('1.17')/3
def test(left,right,limit):
    for r,s in product(map(Q,['.94','.99']),map(Q,[left,right])):
        assert r*r+s*s-2*Q('.781')*r*s<Q(limit)**2
test('.68','1.055','.68')
test('1.055','1.46','.94')
assert 2*Q('.99')**2<Q('1.46')**2
D=(Q('.68')**2-Q('.05')**2)/Q('.99')**2
assert 1-D/4<Q('.94')**2
assert 34*(1-Q('.94'))>2
assert 5000*(Q('.757')-Q('.68'))**2==Q('29.645')
assert Q('33.75')/Q('29.645')<Q('1.139')
print('PASS: covering, multiplicity and probability constants')

