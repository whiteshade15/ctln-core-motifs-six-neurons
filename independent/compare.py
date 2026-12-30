import csv,pickle,re,sys
from itertools import permutations
from collections import Counter
from flint import fmpz_poly,arb,ctx
ctx.prec=300
def bp(n,i,j): return i*(n-1)+(j if j<i else j-1)
rows=list(csv.DictReader(open('../core_motifs.csv')))
deg=Counter()
for conv in ('ij = i->j',):
  tot=0
  for n in range(2,7):
    nums=pickle.load(open(f'nombres{n}.pkl','rb'))
    perms=list(permutations(range(n)))
    def can(E):
        return min(sum(1<<bp(n,p[i],p[j]) for i,j in E) for p in perms) # E: (i,j)= j->i
    mine={}
    for l in open(f'noyaux{n}.txt'):
        a,b=l.split('|'); g,iv=a.split(); g=int(g)
        mine[g]=(tuple(re.findall(r'\[(.*?),(.*?)\]',iv)),b.split())
    csvm={};bad=[]
    for r in rows:
        if int(r['n'])!=n: continue
        E=[]
        for e in r['edges'].split():
            a,b=int(e[0])-1,int(e[2])-1
            E.append((b,a) if conv.startswith('ij = i') else (a,b))
        k=can(E); 
        if k in csvm: bad.append('duplicate')
        csvm[k]=r
    common=set(csvm)&set(mine)
    ko=0
    if set(csvm)==set(mine):
      for k,r in csvm.items():
        iv,w=mine[k]
        # expected: endpoints -> (polynomial in r, value)
        def b(x,inf):
            if x=='-': return None
            q,i,_=nums[int(x)]
            pr=fmpz_poly(list(q))(fmpz_poly([1,1]))
            return tuple(int(c) for c in pr)[::-1], arb(nums[int(x)][2])-1
        got=[]
        parts=re.findall(r'\((.*?);(.*?)\)',r['intervals_of_r'])
        exp=[(b(x,0),b(y,1)) for x,y in iv]
        ok=len(parts)==len(exp); S=set()
        for (x,y),(X,Y) in zip(parts,exp):
            ok&= (x=='1')==(X is None) and (y=='inf')==(Y is None)
            for u,Uu in ((x,X),(y,Y)):
                if Uu is not None:
                    ok&= bool(abs(arb(u)-Uu[1])<arb('6e-8')); S.add(':'.join(map(str,Uu[0])))
        T=set() if r['threshold_polynomials']=='-' else set(r['threshold_polynomials'].split())
        ok&=(S==T); ok&=(r['type']=='all')==(iv==(('-','-'),))
        if not ok: ko+=1; print('DIFF',r,exp)
        if w: deg[n,r['type'],''.join(sorted(set(z[-1] for z in w)))]+=1
    print(conv,n,'csv',len(csvm),'independent',len(mine),'common',len(common),bad[:2],'different intervals',ko if set(csvm)==set(mine) else 'n/a')
print('core motifs with a degenerate point inside an interval:',dict(deg))
