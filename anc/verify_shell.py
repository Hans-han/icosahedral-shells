"""Rational certificates for the thirteen-site shell note. Python >=3.9."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Please run without -O")
def f(s): return 2*(s**3-1)**2/(5+2*s**6)
def roots(x):
    G=10**14
    a=isqrt(x.numerator*G**2//x.denominator)
    return Q(a,G),Q(a+1,G)
def fp_bound(a,b):
    return 12*a*a*(a**3-1)*(5+2*a**3)/(5+2*b**6)**2
def area_der(a,b):
    return 3/((4-a)*roots(3-b)[1])
def area_up(s):
    return 3/((4-s)*roots(3-s)[0])
u,v=roots(Q(5))
a,b=2-2/u,2-2/v
assert Q('1.10557280')<a<b<Q('1.10557282')
ll=fp_bound(a,b)/area_up(b)
lh=fp_bound(b,a)/area_der(a,a)
assert Q('.7041')<ll<lh<Q('.7042')
assert Q('.85597326')<30*f(a)<30*f(b)<Q('.85597327')
assert 30*f(b)+Q('.004')<Q('.86')
yl=(5+2*a**3)/(5+2*b**6)
yu=(5+2*b**3)/(5+2*a**6)
for x,z in [(yl,yu),(a**3*yl,b**3*yu)]:
    print('optimal distance (display)',float(x)**(-1/6))
assert Q('1.01956')**6*yu<1<Q('1.01957')**6*yl
assert Q('.969')**6*b**3*yu<1<Q('.970')**6*a**3*yl
print('Minimum and slope bounded')
# s <= 1: F0-F(1) >= (a-1) Fprime(1).
assert f(b)-ll*(a-1)*area_der(Q(1),Q(1))+Q('.05')*(b-1)**2<0
assert ll*area_der(Q(0),Q(0))>Q('.1')*b
# Second derivative of f = N'/D^2 - 2ND'/D^3.
for i in range(1000,1200):
    l,h=Q(i,1000),Q(i+1,1000)
    n=12*h*h*(h**3-1)*(5+2*h**3)
    dn=24*l*(l**3-1)*(5+2*l**3)+36*l**4*(3+4*l**3)
    fpp=dn/(5+2*h**6)**2-24*n*h**5/(5+2*l**6)**3
    Fpp=area_up(h)*(1/(4-h)+1/(2*(3-h)))
    assert fpp-lh*Fpp-Q('.1')>2
# Right sums for the integral of F'. Grid 1/1000.
G=10**10
def up(t): return -((-t.numerator*G)//t.denominator)
R=[0]
for i in range(1001,2001):
    R.append(R[-1]+up(area_up(Q(i,1000))))
def integral(i,j):return Q(R[j-1000]-R[i-1000],1000*G)
for i in range(1200,2000):
    l,h=Q(i,1000),Q(i+1,1000)
    # 1.105 < s0, outward extension of the integral
    assert f(l)>f(b)+lh*integral(1105,i+1)+Q('.05')*(h-a)**2
print('Scalar support verified on 200 curvature and 800 integral intervals')
assert f(Q(2))==Q(14,19)
assert f(Q(5,2))>Q('.86')
assert f(Q('1.24'))+f(Q(2))>Q('.86')
for i in range(1000,1240):
    l,h=Q(i,1000),Q(i+1,1000)
    assert 2*(1+l+l*l)**2/(5+2*h**6)>Q('2.3')
assert (Q('2.5')+2*Q('1.24'))/3==Q('1.66')
assert integral(1000,1660)<Q('.90')*Q('.66')
# Tangent lower sums for area available from 1 to s0
low=sum((area_der(Q(i,1000),Q(i,1000))/1000 for i in range(1000,1105)),Q(0))
# exact Fraction denominators can be large, no conversion to decimal needed
low+=(a-Q('1.105'))*area_der(Q('1.105'),Q('1.105'))
assert 30*low>Q('2.30')
for left,right in [(Q(2),Q('2.25')),(Q('2.25'),Q('2.5'))]:
    bound=right-1+roots(29*(Q('.86')-f(left))/Q('2.3'))[1]
    assert Q('.90')*bound<Q('2.30')
    print('long edge case upper (display)',float(Q('.90')*bound))
assert Q('.000005')/(Q('.05')*Q('.1')**2)==Q('.01')
assert (Q('1.01')/Q('.99'))**2<a
print('PASS: finite inequalities only. See note for the geometric proof.')

