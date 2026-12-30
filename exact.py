"""Exact step (python-flint; no floating point in any decision). For each graph left by filter.cpp: exact set of t = 1+delta/eps > 2
for which FP(G) = {[n]}. By Proposition 1 of NOTE.md, FP(G) depends only on t. Usage: python3 exact.py n candidates.txt output.json"""
import sys,json,itertools
from collections import Counter
from multiprocessing import Pool
from functools import lru_cache
from flint import fmpz_poly as Z, fmpq, fmpq_poly
n=int(sys.argv[1]) if len(sys.argv)>1 else 6; T=Z([0,1])
def det(A):
    if len(A)==1: return A[0][0]
    r=Z([])
    for c in range(len(A)):
        if A[0][c]!=0: r+=(-1)**c*A[0][c]*det([w[:c]+w[c+1:] for w in A[1:]])
    return r
@lru_cache(None)
def dp(Ns):
    m=len(Ns);A=[[Z([1]) if i==j else (T if Ns[i][j] else Z([])) for j in range(m)] for i in range(m)]
    return det(A),[det([[Z([1]) if j==c else A[i][j] for j in range(m)] for i in range(m)]) for c in range(m)]
sg=lambda x:(x>0)-(x<0)
@lru_cache(None)
def fac(co):
    p=Z(list(co)); assert p!=0
    return [tuple(int(c) for c in f.coeffs()) for f,_ in p.factor()[1] if f.degree()>0]
@lru_cache(None)
def sturm(f):
    S=[fmpq_poly(list(f)),fmpq_poly(list(f)).derivative()]
    while S[-1].degree()>0: S.append(-(S[-2]%S[-1]))
    return S
def nb(f,a,b):   # roots in (a,b]
    def var(x):
        v=[a for a in (sg(q(x)) for q in sturm(f)) if a];return sum(a!=b for a,b in zip(v,v[1:]))
    return var(a)-var(b)
def bisect(I):
    m=(I[0]+I[1])/2
    if nb(I[2],I[0],m)==1: I[1]=m
    else: I[0]=m
def isolate(facs):
    iso=[]
    for f in facs:
        st=[(fmpq(2),fmpq(2+max(map(abs,f))))]
        while st:
            a,b=st.pop();k=nb(f,a,b)
            if k==1: iso.append([a,b,f])
            elif k: m=(a+b)/2;st+=[(a,m),(m,b)]
    for I in iso:
        while I[0]<=2: bisect(I)
    ch=True
    while ch:
        ch=False;iso.sort(key=lambda I:(I[0],I[1]))
        for I,J in zip(iso,iso[1:]):
            while not (I[1]<J[0] or J[1]<I[0]): bisect(I);bisect(J);ch=True
    pts=[];lo=fmpq(2)
    for I in iso: pts.append((lo+I[0])/2);lo=I[1]
    return iso,pts+[lo+1]
def edges(g,n=n):   # e[i][j]=1 : edge j->i
    e=[[0]*n for _ in range(n)];k=0
    for i in range(n):
        for j in range(n):
            if i!=j: e[i][j]=g>>k&1;k+=1
    return e
def analyse(g):
    e=edges(g);sup=[];F=set()
    for s in range(1,n+1):
        for S in itertools.combinations(range(n),s):
            D,P=dp(tuple(tuple(int(i!=j and not e[i][j]) for j in S) for i in S))
            O=[T*sum((P[a] for a,j in enumerate(S) if not e[x][j]),Z([]))-D for x in range(n) if x not in S]
            sup.append((D,P+O))
            for p in [D]+P+O: F.update(fac(tuple(int(c) for c in p.coeffs())))
    iso,pts=isolate(F);reg=[];nfp=[]
    for t in pts:
        fp=[]
        for ix,(D,Q) in enumerate(sup):
            s=sg(D(t));assert s
            if all(sg(q(t))==s for q in Q): fp.append(ix)
        assert len(fp)%2==1          # check: the number of fixed points is odd
        reg.append(fp==[len(sup)-1])
    out=[]
    for i,r in enumerate(reg):
        if i==0 or r!=reg[i-1]:
            if i==0: out.append([None,None,r]);continue
            J=list(iso[i-1])
            while J[1]-J[0]>fmpq(1,10**9): bisect(J)
            m=(J[0]+J[1])/2;out.append([list(J[2]),round(int(m.p)/int(m.q),7),r])
    c='never' if not any(reg) else 'all' if all(reg) else 'by_r'
    return dict(g=g,type=c,regions=out,crit=sorted(f for f in {I[2] for I in iso}))
if __name__=="__main__":
    L=[int(x) for x in open(sys.argv[2])]
    with Pool(4) as p: R=p.map(analyse,L,chunksize=8)
    C=Counter(r['type'] for r in R)
    print("n=%d candidates=%d core_motifs=%d for_all_r=%d depends_on_r=%d never=%d"%(n,len(L),len(R)-C['never'],C['all'],C['by_r'],C['never']))
    json.dump(R,open(sys.argv[3],'w'))
