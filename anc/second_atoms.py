# Second program for Lemma 3.3, types (a,1): all labelled loopless multigraphs on a vertices, (D-1)-regular, |S|+|E(S,A-S)|>a.
# By relabelling it is enough to look at the pair (0,1) and to order vertices 2.. by multiplicity to 0.
import sys
from itertools import permutations,combinations
from math import sqrt
def run(D,a):
    k=D-1; pairs=[(i,j) for i in range(a) for j in range(i+1,a)]
    paths=[(0,)+q+(1,) for L in range(a-1) for q in permutations(range(2,a),L)]
    cuts=[S for L in range(1,a) for S in combinations(range(a),L)]
    m=[[0]*a for _ in range(a)]; best=[None,None]; n=[0,0]; below=0
    def leaf():
        nonlocal below
        n[0]+=1
        for S in cuts:
            T=[j for j in range(a) if j not in S]
            if len(S)+sum(m[i][j] for i in S for j in T)<=a: return
        n[1]+=1
        c=[0]*(a+1)
        for q in paths:
            pr=1
            for i in range(len(q)-1):
                pr*=m[q[i]][q[i+1]]
                if not pr: break
            c[len(q)]+=pr            # weight t^{len(q)-1+1}
        # value = sum c[j] k^{-j/2} = x + y/sqrt(k); scale by k^3: X + Y sqrt(k)/k ... keep integers
        X=sum(c[j]*k**(4-j//2) for j in range(0,a+1,2)); Y=sum(c[j]*k**(4-(j+1)//2) for j in range(1,a+1,2))
        # value*k^4 = X + Y*sqrt(k);   value>=1 iff X+Y sqrt k >= k^4
        z=k**4-X
        ok= z<=0 or Y*Y*k>=z*z
        if not ok: below+=1
        v=(X+Y*sqrt(k))/k**4
        if best[0] is None or v<best[0]: best[0]=v; best[1]=([r[:] for r in m],X,Y,z*z==Y*Y*k)
    def rec(idx,rem):
        if idx==len(pairs):
            if not any(rem): leaf()
            return
        i,j=pairs[idx]
        if j==a-1: # last entry of row i is forced
            v=rem[i]
            if v>rem[j]: return
            rng=(v,)
        else: rng=range(min(rem[i],rem[j])+1)
        for v in rng:
            if i==0 and j>=3 and v<m[0][j-1]: continue
            m[i][j]=m[j][i]=v
            rem[i]-=v; rem[j]-=v
            rec(idx+1,rem)
            rem[i]+=v; rem[j]+=v
        m[i][j]=m[j][i]=0
    rec(0,[k]*a)
    print("D",D,"a",a,"matrices",n[0],"with cut cond",n[1],"below 1:",below,"least",best,flush=True)
for D,a in [(5,3),(5,4),(6,4),(7,3),(7,4),(7,5),(7,6),(8,4),(8,6)]: run(D,a)
