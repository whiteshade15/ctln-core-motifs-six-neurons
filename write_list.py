"""Writes core_motifs.csv (n = 2..6), one line per isomorphism class; the columns are described in README.md."""
import json
from flint import fmpz_poly as Z
from exact import edges
def in_r(p): return [int(c) for c in Z(p)(Z([1,1])).coeffs()][::-1]   # p(t) -> polynomial in r = t-1, highest degree first
with open('core_motifs.csv','w') as f:
    f.write('n,code,edges,type,intervals_of_r,threshold_polynomials,gluing,prime\n')
    for n in range(2,7):
        for r in sorted(json.load(open(f'm{n}.json')),key=lambda r:(r['type']!='all',r['g'])):
            e=edges(r['g'],n);R=r['regions'];b=['1']+[f"{x[1]-1:.7f}" for x in R[1:]]+['inf']
            iv=' u '.join(f"({b[i]};{b[i+1]})" for i,x in enumerate(R) if x[2])
            f.write(','.join([str(n),str(r['g']),' '.join(f"{j+1}>{i+1}" for i in range(n) for j in range(n) if i!=j and e[i][j]),r['type'],iv,
                ' '.join(':'.join(map(str,in_r(x[0]))) for x in R[1:]) or '-',r['gluing'] or '-','yes' if r['prime'] else 'no'])+'\n')
