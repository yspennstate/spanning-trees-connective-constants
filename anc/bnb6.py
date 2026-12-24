# Lemma 7.1: r=6, q=5/2, H without parallel edges. The largest eigenvalue of A_{5/2}(pa,k1,k2) is at most lam where (7.1) holds.
# Bisection of boxes with rational upper bounds. Names as in bnb.py, but iS = t^(-3/2) and iC = c^(-3/2), rounded up.
# usage: python bnb6.py 6 999 1000
import sys,time
from fractions import Fraction as Q
from math import isqrt
r=int(sys.argv[1]);lam=Q(int(sys.argv[2]),int(sys.argv[3]));N=10**8
def rt(x): return Q(isqrt(x.numerator*N*N//x.denominator)+1,N)      # upper bound for sqrt
s2=Q(1,r+1);c=Q(r,r+1)
def up32(x): return x*rt(x)
iS=rt(rt(Q((r+1)**3)));iC=up32(1/c)                                  # t^(-3/2), c^(-3/2)
def p52(x): return x*x*rt(x)
def sq(l,h): return Q(0) if l<=0<=h else min(l*l,h*h)
def test(b):
    (p0,p1),(x0,x1),(y0,y1)=b
    g=p0*(1-p0);m1=sq(x0,x1);m2=sq(y0,y1)
    S0=x0+y0;S1=x1+y1
    ka=sq(1-p1-S1,1-p0-S0);kb=sq(p0-S1,p1-S0)
    if 2*(ka+m1+m2)>g or 2*(kb+m1+m2)>g: return 0
    A=iC*p52(p1-ka/p1);B=iC*p52(max(Q(0),(1-p0)-kb/(1-p0)))
    if A>=lam or B>=lam: return 2
    f=lambda m:rt(g)-m/rt(g)                                          # sqrt g - m/sqrt g, increasing in sqrt g
    O=iS*p52(max(Q(0),f(m1)))+iC*p52(max(Q(0),f(m2)))
    return 1 if (lam-A)*(lam-B)>=O*O else 2
st=[((Q(1,2),Q(3,4)),(Q(-1,2),Q(1,2)),(Q(-1,2),Q(1,2)))];n=[0,0,0];T=time.time()
while st:
    b=st.pop();t=test(b)
    if t<2: n[t]+=1;continue
    n[2]+=1
    w=[h-l for l,h in b];i=w.index(max(w))
    if w[i]<Q(1,4096): print("STUCK at",[(float(l),float(h)) for l,h in b]);break
    l,h=b[i];m=(l+h)/2
    for iv in ((l,m),(m,h)): st.append(b[:i]+(iv,)+b[i+1:])
else: print("r",r,"lam",lam,"VERIFIED; outside",n[0],"proved",n[1],"splits",n[2],round(time.time()-T,1),"s")
