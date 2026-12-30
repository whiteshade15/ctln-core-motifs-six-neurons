# exact decision: is a root of D or P_i of the full support interior to a region where the graph is a core motif?
import json,exact
from exact import *
def main(n):
    exact.n=n;bad=0;R=json.load(open(f'm{n}.json'))
    for r in R:
        e=edges(r['g'],n);D,P=dp(tuple(tuple(int(i!=j and not e[i][j]) for j in range(n)) for i in range(n)))
        F={f for p in [D]+P for f in fac(tuple(int(c) for c in p.coeffs()))}
        S=[tuple(x[0]) for x in r['regions'][1:]]
        for f in S: assert nb(f,fmpq(2),fmpq(2+max(map(abs,f))))==1   # only one root > 2, so the factor identifies the threshold
        assert len(set(S))==len(S)
        state=r['regions'][0][2];k=0
        for a,b,f in isolate(F|set(S))[0]:
            if f in S: assert f==S[k];k+=1;state=r['regions'][k][2]
            elif state: bad+=1
    print('n',n,'core motifs',len(R),'roots of the full support inside a core region:',bad)
for n in (2,3,4,5,6): main(n)
