# Second program for Lemmas 6.3 and 7.1.  Coordinates: p=pa, S=k1+k2, d=k1-k2, so Ka=1-p-S, Kb=p-S.
# Fixed point integers, scale ONE=2^50, every upper bound rounded up, every lower bound rounded down.
# usage: second_bnb.py r num den mode   (mode 3: q=3 on the region R; mode 25: q=5/2 with (7.1); mode 250: q=5/2 on R)
# runs for the paper: 3 9 10 3; 4 9 10 3; 5 47 50 3; 6 999 1000 25
import sys
from math import isqrt
r,num,den,mode=map(int,sys.argv[1:5])
B=50; ONE=1<<B
def up(a,b): return -((-a)//b)
def mu(a,b): return up(a*b,ONE)          # a,b>=0
def md(a,b): return (a*b)//ONE
def dvu(a,b): return up(a*ONE,b)
def dvd(a,b): return (a*ONE)//b
def squ(a):                              # upper sqrt
    v=isqrt(a*ONE); return v if v*v==a*ONE else v+1
def sqd(a): return isqrt(a*ONE)
def minsq(lo,hi):                        # lower bound for min x^2 on [lo,hi]
    if lo<=0<=hi: return 0
    m=min(abs(lo),abs(hi)); return md(m,m)
lam_lo=(num*ONE)//den
if mode==3:
    cs=(r+1)*ONE                          # t^-2
    cc=up((r+1)**2*ONE,r*r)               # c^-2
    f=lambda x: mu(mu(x,x),x)
else:
    c1=(r+1)*ONE
    cs=squ(c1); cs=mu(cs,squ(cs))         # (r+1)^{3/4} = sqrt(r+1)*sqrt(sqrt(r+1))
    c2=up((r+1)*ONE,r); cc=mu(c2,squ(c2)) # ((r+1)/r)^{3/2}
    f=lambda x: mu(mu(x,x),squ(x))
half=ONE//2
def test(b):
    p0,p1,s0,s1,d0,d1=b
    g=up(p0*(ONE-p0),ONE)                 # max pa*pb (p>=1/2)
    # 2k1 in [s0+d0,s1+d1], 2k2 in [s0-d1,s1-d0]
    m1=minsq(s0+d0,s1+d1)//4; m2=minsq(s0-d1,s1-d0)//4
    if m1>g or m2>g: return 0
    na=minsq(ONE-p1-s1,ONE-p0-s0); nb=minsq(p0-s1,p1-s0)
    if na>mu(p1,p1) or nb>mu(ONE-p0,ONE-p0): return 0
    if mode==25 and (2*(na+m1+m2)>g or 2*(nb+m1+m2)>g): return 0
    A=mu(f(max(0,p1-dvd(na,p1))),cc)
    q1=ONE-p0
    Bb=mu(f(max(0,q1-dvd(nb,q1))),cc)
    rg=squ(g)
    o1=max(0,rg-dvd(m1,rg)); o2=max(0,rg-dvd(m2,rg))
    O=mu(f(o1),cs)+mu(f(o2),cc)
    if A<lam_lo and Bb<lam_lo and (lam_lo-A)*(lam_lo-Bb)>=O*O: return 1
    return 2
st=[(half,3*ONE//4,-ONE,ONE,-ONE,ONE)]
cnt=[0,0,0]; minw=ONE
while st:
    b=st.pop(); t=test(b); cnt[t]+=1
    if t==2:
        w=[2*(b[1]-b[0]),b[3]-b[2],b[5]-b[4]]
        i=w.index(max(w)); minw=min(minw,w[i])
        if w[i]<ONE>>14: print("FAIL near",[x/ONE for x in b]); sys.exit(1)
        m=(b[2*i]+b[2*i+1])//2
        l=list(b); l[2*i+1]=m; st.append(tuple(l)); l=list(b); l[2*i]=m; st.append(tuple(l))
print("VERIFIED r",r,"lam",num,"/",den,"mode",mode,"outside",cnt[0],"passed",cnt[1],"split",cnt[2],"min width",minw/ONE)
