"""Structure of the core motifs found by exact.py. Reads e2.json..e6.json, writes m2.json..m6.json (core motifs only) and prints counts."""
import json,itertools
from collections import Counter
from exact import edges
def strong(e,V):
    def r(d):
        s={V[0]};q=[V[0]]
        while q:
            u=q.pop()
            for v in V:
                if v not in s and (e[v][u] if d else e[u][v]): s.add(v);q.append(v)
        return len(s)==len(V)
    return r(0) and r(1)
def state(r,t):   # core motif at t? (t not a threshold)
    s=r['regions'][0][2]
    for p,a,x in r['regions'][1:]:
        if a<t: s=x
    return s
core=set()
def canon(e,V):
    return min(sum(e[p[i]][p[j]]<<k for k,(i,j) in enumerate((i,j) for i in range(len(V)) for j in range(len(V)) if i!=j)) for p in itertools.permutations(V))
def is_core(e,V): return len(V)==1 or (len(V),canon(e,V)) in core
def partitions(V):
    if not V: yield [];return
    for p in partitions(V[1:]):
        yield [[V[0]]]+p
        for i in range(len(p)): yield p[:i]+[[V[0]]+p[i]]+p[i+1:]
def gluing(e,V):
    """clique union, cyclic union, or connected union of smaller core motifs (Curto-Morrison, arXiv:2301.12638, Cor. 6.9 and 6.10), else None"""
    comp=[];rest=set(V)      # components of the graph of pairs that are not bidirectional edges
    while rest:
        q=[rest.pop()];c=set(q)
        while q:
            u=q.pop()
            for v in list(rest):
                if not(e[u][v] and e[v][u]): rest.discard(v);c.add(v);q.append(v)
        comp.append(sorted(c))
    if len(comp)>1: assert all(is_core(e,c) for c in comp); return 'clique'
    for p in partitions(V):
        if len(p)<3: continue
        for o in itertools.permutations(p[1:]):
            q=[p[0],*o];m=len(q);ix={v:a for a,b in enumerate(q) for v in b}
            if all(e[y][x]==((ix[y]-ix[x])%m==1) for x in V for y in V if ix[x]!=ix[y]):
                assert all(is_core(e,c) for c in q); return 'cyclic'
    # two simply-embedded sets, both core motifs, with non-empty intersection and union V
    SE=[S for s in range(2,len(V)) for S in itertools.combinations(V,s) if all(len({e[s][x] for s in S})==1 for x in V if x not in S)]
    if any(set(a)&set(b) and set(a)|set(b)==set(V) and is_core(e,a) and is_core(e,b) for a,b in itertools.combinations(SE,2)): return 'connected'
def main():
    for n in range(2,7):
        R=[r for r in json.load(open(f'e{n}.json')) if r['type']!='never'];C=Counter();V=list(range(n))
        for r in R:
            e=edges(r['g'],n)
            C['strongly connected']+=strong(e,V)
            C['no bidirectional edge']+=all(not(e[i][j] and e[j][i]) for i in V for j in V)
            C['tournament']+=all(e[i][j]^e[j][i] for i in V for j in V if i<j)
            C['uniform in-degree']+=len({sum(x) for x in e})==1
            r['prime']=not any(all(len({e[x][s] for s in S})==1 and len({e[s][x] for s in S})==1 for x in V if x not in S) for s in range(2,n) for S in itertools.combinations(V,s))
            C['prime (no non-trivial module)']+=r['prime']
            r['gluing']=gluing(e,V);C['gluing: '+str(r['gluing'])]+=1;C[f"{r['type']}, gluing {'yes' if r['gluing'] else 'no'}"]+=1
        core.update((n,r['g']) for r in R)
        print('n =',n,' core motifs',len(R))
        for k in sorted(C): print('   ',k,C[k])
        print('    at r=2 (eps=1/4, delta=1/2):',sum(state(r,3) for r in R),' r->1:',sum(r['regions'][0][2] for r in R),' r->inf:',sum(r['regions'][-1][2] for r in R))
        S=Counter((a,tuple(p[::-1])) for r in R for p,a,x in r['regions'][1:]);print('    thresholds (t = r+1, polynomial in t, number of graphs):',len(S))
        for (a,p),k in sorted(S.items()): print('       ',a,p,k)
        print('    pattern of the region from r=1 to infinity (1 = core motif):',sorted(Counter(''.join('01'[x] for _,_,x in r['regions']) for r in R).items()))
        json.dump(R,open(f'm{n}.json','w'))
if __name__=="__main__": main()
