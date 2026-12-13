"""Intersecting faces, exclusive sites, and scalar checks. Standard library."""
from octa import *
from math import factorial
def cos_bounds(deg):
    # Machin's formula below bounds pi by alternating sums.
    def atan_bounds(n):
        z=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(24))
        return z,z+F(1,49*n**49)
    l,r=atan_bounds(5)
    L,R=atan_bounds(239)
    x=(16*l-4*R)*deg/180
    err=(16*(r-l)+4*(R-L))*deg/180
    z=sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(16))
    err+=x**32/factorial(32)
    return z-err,z+err
assert F('1.78')/F('1.948')>cos_bounds(24)[1]
assert F('1.506')/F('1.948')>cos_bounds(40)[1]
assert F('.974')/F('1.78')<cos_bounds(F('56.5'))[0]
assert F('.79')/F('1.506')<cos_bounds(F('56.5'))[0]
assert cos_bounds(115)[0]>-F('.43')
assert F(8,1000)/a<cos_bounds(F('89.5'))[0]
assert -a*a/rt.hi+2*a*F('.004')+F('.004')**2 < -F('.43')*F('.974')**2
P=[p for i,j in product([-1,1],repeat=2) for p in cycle((0,i*h,j*h*phi))]
faces=[f for f in combinations(range(12),3) if all(dot(P[i],P[j]).lo>0 for i,j in combinations(f,2))]
assert len(faces)==20
eps=F('.004')
assert 24*eps**2/d.lo**2<F('.020')**2
assert F('.008')+F('.020')*F('.78')<F('.024')
assert F('.024')+F('.020')*a+eps<F('.048')
assert F('.024')/F('1.506')<cos_bounds(89)[0]
assert F('.008')+d.hi<F('1.028')
def mirror(f):
    m=avg([P[i] for i in f])
    assert F('.76')**2<norm2(m).lo<=norm2(m).hi<F('.78')**2
    return [sub(p,mul(2*dot(sub(p,m),m)/norm2(m),m)) for p in P]
Z=[mirror(f) for f in faces]
for f,B in zip(faces,Z):
    assert min(norm2(sub(P[i],B[j])).lo for i in range(12) for j in range(12) if i not in f and j not in f)>F('1.17')**2
cnt=0
for (f,B),(g,C) in combinations(zip(faces,Z),2):
    if set(f)&set(g):
        assert any(F('.20')**2<v.lo and v.hi<F('.40')**2 for v in (norm2(sub(x,y)) for x in B for y in C))
        cnt+=1
print('PASS faces and scalar bounds:',len(faces),'faces,',cnt,'intersecting pairs')
