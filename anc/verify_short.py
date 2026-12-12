"""Exact certificates for force-adjusted LJ packing estimates. Python 3.9+."""
from fractions import Fraction as F
from math import comb


def plus(a,b):
    out=[F(0)]*max(len(a),len(b))
    for seq in (a,b):
        for i,v in enumerate(seq):out[i]+=v
    return out

def times(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        if v:
            for j,w in enumerate(b):out[i+j]+=v*w
    return out

def scale(a,s):return [s*v for v in a]
def shift(a,n):return [F(0)]*n+a

def positive(p,l,u):
    # Bernstein coefficients of p on [l,u]
    n=len(p)-1
    h=[sum(p[i]*comb(i,j)*l**(i-j) for i in range(j,n+1))*(u-l)**j/comb(n,j) for j in range(n+1)]
    b=[sum(h[j]*comb(i,j) for j in range(i+1)) for i in range(n+1)]
    return recurse(b)

def recurse(b,k=0):
    if min(b)>0:return 1
    if k>30 or b[0]<=0 or b[-1]<=0:raise ArithmeticError((b[0],b[-1]))
    left=[];right=[]
    while b:
        left.append(b[0]);right.append(b[-1]);b=[(x+y)/2 for x,y in zip(b,b[1:])]
    return recurse(left,k+1)+recurse(right[::-1],k+1)

from collections import Counter
from ast import literal_eval
from pathlib import Path

b=F(757,1000)
lam=F(5000)
e0=F(43,5)
k=F(20)
W=[lam*b*b,-2*lam*b,lam]
der=[-2*lam*b,2*lam]
def require(x,msg):
    if not x:raise ArithmeticError(msg)


def trial():
    shells=Counter((i*i+j*j+k*k)//2 for i in range(-20,21)
                   for j in range(-20,21) for k in range(-20,21)
                   if (i+j+k)%2==0 and 0<i*i+j*j+k*k<=200)
    A,B=[sum(F(n,m**p) for m,n in shells.items()) for p in (3,6)]
    require(2*B>A and A*A>2*e0*B,'FCC trial')
    print('FCC truncated trial (display only)',float(-A*A/(2*B)))


def core():
    lo=F('1.1404');hi=F('1.1405')
    require(lo**6<F(11,5)<hi**6,'t bracket')
    a=F('.43')
    # The tangent is A/r - B. A = 360 t / 121; B = 25 / 11.
    # Check A from 12*t^-5 - 12*t^-11 = 360*t/121.
    A=F(360,121)*hi
    B=F(25,11)
    require((A/hi-B)>0,'tangent sign')
    require(F('.89')**6<F(1,2) and F('.89')-F('.707')*F('.65')>=a,
            'harmonic support')
    I=A/2*(hi**2-a*a)-B/3*(lo**3-a**3)+2/(3*lo**3)-1/(9*hi**9)
    require(2*F('.707')**2<1 and F(15,2)*I/F('.707')**3<27,'harmonic mass')
    pol=plus([F(1)],shift([F(-2)],6))
    modified=plus(pol,scale(shift(W,12),-1))
    positive(modified,F(0),b)
    pivot=plus(modified,plus(shift([e0],12),shift([F(-27)],9)))
    positive(pivot,F(0),F('.65'))
    print('Core and harmonic tangent verified, upper coefficient (display only)',float(F(15,2)*I/F('.707')**3))


def AB(active):
    # r^13 (Vtilde - t Vtilde'/k) = A + t B
    A=plus(shift([F(1)],1),shift([F(-2)],7))
    B=scale(plus([F(1)],shift([F(-1)],6)),12/k)
    if active:
        A=plus(A,scale(shift(W,13),-1))
        B=plus(B,scale(shift(der,13),1/k))
    return A,B


def checkrow(row,prev):
    di,ai,ci,Ri,ms=row
    d,a,c=map(lambda i:F(i,10000),(di,ai,ci))
    R=F(Ri,10)
    require(len(ms)%2==0 and min(ms)>=0,'mass data')
    n=len(ms)//2
    require(d==prev and d<a<=b and R>1 and 0<c<min(d,F('.6')) and 2*c*c<=d*d,'radii')
    w=[F(6+i,10) for i in range(n)]
    p=[F(m,100000) for m in ms[:n]]
    q=[F(m,100000) for m in ms[n:]]
    knots=sorted(set([d,R+c,b,2*d]+[z for v in w for z in (v-c,v+c) if d<z<R+c]))
    require(d<b<2*d<R+c,'partition')
    leaves=0
    for l,u in zip(knots,knots[1:]):
        A,B=AB(u<=b)
        for v,P,N in zip(w,p,q):
            if not (P or N) or abs((l+u)/2-v)>=c:continue
            Q=[c*c-v*v,2*v,F(-1)]
            J=scale(times(Q,Q),1/(8*v*c*c))
            A=plus(A,scale(shift(J,12),P+N))
            B=plus(B,scale(plus(shift(J,12),scale(shift(times(J,Q),11),-1/(6*v))),P-N))
        top=[F(0),1/(2*d)] if u<=2*d else [F(1)]
        for t in ([-F(1)],top):
            leaves+=positive(plus(A,times(B,t)),l,u)
    mass=sum(p)+sum(q)+5/(c**3*R**3)+45/(2*k*c**3*R**4)
    Y=sum(P*max(0,c*c-max((v-d)**2,(v-a)**2))**2/(8*a*v*c*c)*
          (2-c*c/(6*d*v)) for P,v in zip(p,w))
    A,B=AB(True)
    bound=plus(plus(A,B),shift([e0+Y-mass-F('.02')],13))
    positive(bound,d,a)
    print(di,ai,'Bernstein leaves',leaves,'(display only) cost',float(mass),'Y',float(Y))
    return a


def main():
    trial()
    core()
    rows=literal_eval(Path(__file__).with_name('force_data.txt').read_text())
    prev=F('.65')
    for row in rows:prev=checkrow(row,prev)
    require(prev==b,'coverage')
    # Percentages at gap 0.001, rounded upward to 0.00001 percentage points.
    for row,limit in zip(rows,[350,776,2451,6400,15056,33668,77161,189036,591716,3305786]):
        d=F(row[0],10000)
        value=F(100,1000)/(2500*(b-d)**2)*100000
        require(limit-1<value<=limit,'probability cap')
    require(F(1,1000)/(2500*(b-F('.75'))**2)==F(2,245),'example one')
    require(F(1,100)/(2500*(b-F('.74'))**2)==F(4,289),'example two')
    print('All modified-potential force estimates and probability caps verified.')
if __name__=='__main__':main()
