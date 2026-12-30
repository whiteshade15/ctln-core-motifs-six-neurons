# Certified order of all roots > 2 (arb), for classes.cpp. Comments in French.
# racines > 2 de tous les polynomes, ordre global certifie (arb), identite des nombres par facteur irreductible
import sys,pickle
from flint import fmpz_poly,fmpq_poly,fmpq,ctx,arb
ctx.prec=400
n=sys.argv[1]; L=[list(map(int,l.split())) for l in open(f'poly{n}.txt')]
base=[]  # Lagrange aux points 0..5
for a in range(6):
    p=fmpq_poly([1])
    for b in range(6):
        if a!=b: p=p*fmpq_poly([-b,1])/(a-b)
    base.append(p)
P=[]
for v in L:
    p=fmpq_poly([0])
    for x,b in zip(v,base): p+=b*x
    assert p.denom()==1; P.append(fmpz_poly([int(c) for c in p.numer()]))
fac=[];F={}
for p in P:
    assert p!=0
    f=[(tuple(int(c) for c in q),m) for q,m in p.factor()[1]]; fac.append(f)
    for q,m in f: F.setdefault(q,None)
allr=[]
for q in F:
    r=[]
    for z,m in fmpz_poly(list(q)).complex_roots():
        assert m==1
        im=z.imag
        if im.contains(0):
            # reel : conjugue doit etre lui-meme -> arb isole; flint renvoie imag exactement nul pour les racines reelles
            assert im==0
            x=z.real
            if q==(-2,1) or x<2: continue
            assert x>2; r.append(x)
    F[q]=r
    for i,x in enumerate(r): allr.append((x,q,i))
allr.sort(key=lambda u:float(u[0]))
# tri fin et certification
for k in range(len(allr)-1):
    if not allr[k][0]<allr[k+1][0]:
        assert allr[k][0]>allr[k+1][0]; print('echange',k)
        allr[k],allr[k+1]=allr[k+1],allr[k]
for k in range(len(allr)-1): assert allr[k][0]<allr[k+1][0]
rank={(q,i):k for k,(x,q,i) in enumerate(allr)}
mid=arb(2)
if allr: first=(arb(2)+allr[0][0])/2
else: first=arb(3)
with open(f'rac{n}.txt','w') as f:
    for p,fa in zip(P,fac):
        v=p(first) if False else sum((arb(int(c))*first**k for k,c in enumerate(p)),arb(0)); assert v>0 or v<0
        rr=sorted((rank[(q,i)],m%2) for q,m in fa for i in range(len(F[q])))
        f.write(f"{1 if v>0 else -1} {len(rr)} "+' '.join(f'{a} {b}' for a,b in rr)+'\n')
pickle.dump([(q,i,str(x)) for x,q,i in allr],open(f'nombres{n}.pkl','wb'))
print(n,'polys',len(P),'facteurs',len(F),'nombres critiques >2',len(allr))
