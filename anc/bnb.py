# Lemma 6.3: the largest eigenvalue of A_3(pa,k1,k2) is at most lam on the region R. Bisection of boxes, rational arithmetic only.
# Names: pa = p_alpha, pb = p_beta, ka and kb = lower bounds for K_alpha^2 and K_beta^2, s2 = t^2, iS = t^(-2), iC = c^(-2).
# usage: python bnb.py 3 9 10; python bnb.py 4 9 10; python bnb.py 5 47 50
import sys,time
from fractions import Fraction as Q
r=int(sys.argv[1]);lam=Q(int(sys.argv[2]),int(sys.argv[3]))
s2=Q(1,r+1);c=Q(r,r+1);iS=1/s2;iC=1/c**2
def sq(l,h):            # range of z^2 for z in [l,h]
    return (Q(0) if l<=0<=h else min(l*l,h*h)),max(l*l,h*h)
def test(b):
    (p0,p1),(x0,x1),(y0,y1)=b
    # pa in [p0,p1] within [1/2,3/4], pb=1-pa; pa*pb decreasing on this range
    g=p0*(1-p0)
    m1=sq(x0,x1)[0];m2=sq(y0,y1)[0]
    if m1>g or m2>g: return 0          # |k|<=sqrt(pa pb) violated everywhere
    S0=x0+y0;S1=x1+y1
    if S1<2*p0-1 or S0>1: return 0      # Kb<=pb and Ka>=-pa
    D1=g-m1;D2=g-m2
    ka=sq(1-p1-S1,1-p0-S0)[0];kb=sq(p0-S1,p1-S0)[0]
    if ka>p1*p1 or kb>(1-p0)**2: return 0
    Pa=p1-ka/p1;Pb=(1-p0)-kb/(1-p0)     # p-K^2/p is increasing in p for fixed K^2
    A=iC*Pa**3;B=iC*Pb**3
    if A>=lam or B>=lam: return 2
    gl=p1*(1-p1)
    # D_i/(pa pb)^(1/2) with D=g-k^2: (D/sqrt g) = sqrt g - k^2/sqrt g increasing in g, so use the largest g
    O2=(iS*D1**3+iC*D2**3)**2/g**3
    return 1 if (lam-A)*(lam-B)>=O2 else 2
st=[((Q(1,2),Q(3,4)),(Q(-1,2),Q(1,2)),(Q(-1,2),Q(1,2)))];n=[0,0,0];T=time.time();deep=0
while st:
    b=st.pop();t=test(b)
    if t<2: n[t]+=1;continue
    n[2]+=1
    w=[(h-l)*(1 if i else 1) for i,(l,h) in enumerate(b)];i=w.index(max(w))
    if w[i]<Q(1,4096): print("STUCK at",[(float(l),float(h)) for l,h in b]);break
    l,h=b[i];m=(l+h)/2
    for iv in ((l,m),(m,h)): st.append(b[:i]+(iv,)+b[i+1:])
else: print("r",r,"lam",lam,"VERIFIED; boxes outside",n[0],"boxes proved",n[1],"splits",n[2],round(time.time()-T,1),"s")
