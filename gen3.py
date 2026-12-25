# gen2.py M K J : certificate for Erdos #301 (three-summand inequality + divisor blocks), HiGHS + cutting planes.
import sys, json, time, itertools
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
def divs(M): return [d for d in range(1,M+1) if M%d==0]
def rels(D,M,K):
    w={M//d:d for d in D}; W=sorted(w); S=set(W); out=[]
    for k in range(2,K+1):
        for comb in itertools.combinations(W,k):
            t=sum(comb)
            if t in S: out.append((w[t],)+tuple(w[x] for x in comb))
    return out
def cells(D):
    pts={F(1)}
    for d in D:
        x=F(d)
        while x>=3: x/=3
        pts.add(x)
    ms=sorted(pts)+[F(3)]
    return list(zip(ms,ms[1:]))
def one(args):
    M,K,J,D,R,a,b=args
    if True:
        af=float(a)
        V=[(j,d) for j in range(J) for d in D if d<=3**j*a]; idx={v:i for i,v in enumerate(V)}; n=len(V)
        c=-np.array([3.0**-j for j,d in V])
        desc=[]; ri=[]; ci=[]; va=[]; rhs=[]
        def addrow(cols,vals,r,dsc):
            k=len(desc); desc.append(dsc); rhs.append(r)
            for cc,vv in zip(cols,vals): ri.append(k); ci.append(cc); va.append(vv)
        for (j,d) in V:
            cols=[idx[j,d]]; vals=[1.0]
            if (j+1,d) in idx: cols.append(idx[j+1,d]); vals.append(1/3)
            addrow(cols,vals,1.0,['cap',j,d])
        # relation pool per level: relation usable at level j iff all divisors present (max(s) <= 3^j a)
        pool=[(j,s) for j in range(J) for s in R if max(s)<=3**j*a]
        P_idx=[np.array([idx[j,d] for d in s]) for j,s in pool]; P_k=np.array([len(s)-1 for j,s in pool])
        used=np.zeros(len(pool),bool)
        while True:
            A=csr_matrix((va,(ri,ci)),shape=(len(desc),n))
            res=linprog(c,A_ub=A,b_ub=np.array(rhs),bounds=(0,1),method='highs')
            x=res.x
            if len(pool):
                viol=np.array([x[p].sum() for p in P_idx])-P_k; viol[used]=-1
                cand=np.argsort(-viol)[:400]; cand=[i for i in cand if viol[i]>1e-7]
            else: cand=[]
            if not cand: break
            for i in cand:
                used[i]=True; j,s=pool[i]; addrow(list(P_idx[i]),[1.0]*len(s),float(len(s)-1),['rel',j,list(s)])
        y=-res.ineqlin.marginals
        ys=[str(F(float(v)).limit_denominator(10**9)) if v>1e-13 else '0' for v in y]
        keep=[(dd,yy) for dd,yy in zip(desc,ys) if yy!='0']
        return {'a':str(a),'b':str(b),'rows':[k[0] for k in keep],'y':[k[1] for k in keep]}, -res.fun*(1/af-1/float(b))
def run(M,K,J,W=4):
    from multiprocessing import Pool
    D=divs(M); R=rels(D,M,K); print('divisors',len(D),'relations',len(R),flush=True)
    with Pool(W) as p: res=p.map(one,[(M,K,J,D,R,a,b) for a,b in cells(D)],chunksize=1)
    out={'M':M,'K':K,'J':J,'cells':[r[0] for r in res]}; total=sum(r[1] for r in res)
    sig=sum(D); print('float estimate C ~',M/sig*(total+len(D)*3.0**-J),flush=True)
    return out
if __name__=='__main__':
    M,K,J=map(int,sys.argv[1:4]); t=time.time(); o=run(M,K,J)
    fn=f'cert_M{M}_K{K}_J{J}.json'; json.dump(o,open(fn,'w')); print('written',fn,len(o['cells']),'cells',round(time.time()-t,1),'s')
