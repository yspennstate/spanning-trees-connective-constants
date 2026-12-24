# Lemma 3.3, types (a,1). Lists all symmetric nonnegative integer a x a matrices with zero diagonal and
# row sum d=D-1 satisfying |S|+E(S,A-S)>a for nonempty proper S (vertices 1..a-1 are ordered by multiplicity to vertex 0). Here D is the degree Delta.
# Transitivity is not used. If a weight is below 1 the matrix is reported with its row multisets.
# usage: python check_atoms.py 5 6 7 8
# Weight of v: t*P_0v = sum over paths 0->v of (product of multiplicities) t^(steps+1). Written x+y*sqrt(d) with x,y rational; compared with 1 exactly.
import sys
from fractions import Fraction as Q
def ge1(x,y,d):      # x+y*sqrt(d)>=1 with y>=0
    return x>=1 or y*y*d>=(1-x)**2
def run(D,a):
    d=D-1;m=[[0]*a for _ in range(a)];st=[0,0,0,9.,[]]
    if a*d%2: print(D,(a,1),"impossible: a(D-1) odd");return
    pairs=[(i,j) for i in range(a) for j in range(i+1,a)]
    def leaf():
        st[0]+=1
        for S in range(1,(1<<a)-1):
            I=[i for i in range(a) if S>>i&1];O=[i for i in range(a) if not S>>i&1]
            if len(I)+sum(m[i][j] for i in I for j in O)<=a: return
        st[1]+=1
        cnt=[[0]*(a+1) for _ in range(a)]
        def go(x,vis,w,k):
            cnt[x][k]+=w
            for y in range(a):
                if m[x][y] and not vis>>y&1: go(y,vis|1<<y,w*m[x][y],k+1)
        go(0,1,1,0)
        for v in range(1,a):
            # t^(k+1): even power 2j -> 1/d^j ; odd 2j+1 -> sqrt(d)/d^(j+1)
            x=sum((Q(cnt[v][k],d**((k+1)//2)) for k in range(1,a,2)),Q(0));y=sum((Q(cnt[v][k],d**(k//2+1)) for k in range(2,a,2)),Q(0))
            st[3]=min(st[3],float(x)+float(y)*d**.5)
            if not ge1(x,y,d):
                same=len({tuple(sorted(r)) for r in m})==1
                st[2]+=1
                if same: st[4].append([r[:] for r in m])
    def rec(k,left):
        if k==len(pairs): leaf();return
        i,j=pairs[k];hi=min(left[i],left[j])
        lo=left[i] if j==a-1 else 0           # last free entry of row i
        if i==0 and j>1: hi=min(hi,m[0][j-1])
        for x in range(lo,hi+1):
            if i==a-2 and j==a-1 and (left[i]!=x or left[j]!=x): continue
            m[i][j]=m[j][i]=x;left[i]-=x;left[j]-=x
            rec(k+1,left);left[i]+=x;left[j]+=x
        m[i][j]=m[j][i]=0
    rec(0,[d]*a)
    print(D,(a,1),"matrices",st[0],"with cut condition",st[1],"least weight",round(st[3],6),"weights below 1:",st[2],"of these with equal row multisets:",len(st[4]),st[4][:2],flush=True)
for D in map(int,sys.argv[1:]):
    for a in range(3,D): run(D,a)
