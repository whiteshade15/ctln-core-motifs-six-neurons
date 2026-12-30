# floating-point check of the decisions: solves the linear systems with W(eps,delta) on ALL classes (all6.bin), at least one point between
# consecutive thresholds. It reuses the enumeration and the thresholds of the main programs.
import numpy as np,json,itertools,sys
from multiprocessing import Pool
n=6;g=np.fromfile('all6.bin',dtype=np.uint32);pr=[(i,j) for i in range(n) for j in range(n) if i!=j]
M=json.load(open('m6.json'));s=sorted({a for r in M for _,a,_ in r['regions'][1:]})
ts=[(a+b)/2+.0003 for a,b in zip([2]+s,s)]+[3.0,6.1,40.3]
def run(q):
    t,u=q;e=(t-2)/(t-1)*u;d=e*(t-1);id_=np.arange(len(g));deg=0
    def A(ix):
        B=np.zeros((len(ix),n,n))
        for k,(i,j) in enumerate(pr): B[:,i,j]=np.where(g[ix]>>k&1,1-e,1+d)
        B[:,range(n),range(n)]=1;return B
    for m in range(1,n+1):
        for S in itertools.combinations(range(n),m):
            B=A(id_);x=np.linalg.solve(B[:,S][:,:,S],np.ones((len(id_),m,1)))[:,:,0]
            f=(x>0).all(1)
            for k in set(range(n))-set(S): f&=(B[:,k,S]*x).sum(1)>1
            id_=id_[f] if m==n else id_[~f]
    a=set(g[id_].tolist());b=set()
    for r in M:
        st=r['regions'][0][2]
        for _,z,x in r['regions'][1:]:
            if z<t: st=x
        if st: b.add(r['g'])
    return "t=%.5f eps=%.4f delta=%.4f float=%d exact=%d same_list=%s"%(t,e,d,len(a),len(b),a==b)
if __name__=="__main__":
    J=[(t,.5) for t in ts]+[(3.0,.95),(2.2,.03),(6.1,.97)]
    with Pool(4) as p:
        for l in p.imap(run,J): print(l,flush=True)
