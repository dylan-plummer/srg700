"""Python 3.10+ standard library certificate for the graph and family.

No imports from the generator. A minus sign in the tables means a fixed
difference equation. All coordinates and triple indices start at zero.
"""
from pathlib import Path
from itertools import combinations, permutations, product
from math import factorial, comb, perm, prod
from collections import Counter
import sys

HOME = Path(__file__).resolve().parent


def check(p,msg):
    if not p:
        raise ValueError(msg)


def reduce3(rows):
    d = {}
    for r in rows:
        z = [v%3 for v in r]
        while any(z):
            p = next(i for i,x in enumerate(z) if x)
            if p not in d:
                d[p] = [v*z[p]%3 for v in z]
                break
            z = [(a-z[p]*b)%3 for a,b in zip(z,d[p])]
    return len(d)


def triplane():
    D = [{i for i,x in enumerate(row) if x=='1'}
         for row in (HOME/'triplane.txt').read_text().splitlines()]
    check(len(D)==25 and all(len(r)==9 and max(r)<25 for r in D),'triplane')
    check(all(len(a&b)==3 for a,b in combinations(D,2)), 'block pairs')
    N = [{j for j,x in enumerate(D) if i in x} for i in range(25)]
    check(all(len(a)==9 for a in N) and all(len(a&b)==3 for a,b in combinations(N,2)),
          'point pairs')
    check(len(N[17]&set(range(7)))==5,'five internal neighbors')
    adj = [[25+i for i in v] for v in D]+[list(x) for x in N]
    c = [0]*21+[1]*4+[2]*25
    sizes = [3]
    while sizes[-1]<50:
        key = [(c[i],tuple(sorted(c[t] for t in adj[i]))) for i in range(50)]
        order = dict(zip(sorted(set(key)),range(50)))
        check(len(order)>sizes[-1],'color refinement stalled')
        sizes.append(len(order))
        c = [order[h] for h in key]
    print('PASS triplane, point 17, color class counts',sizes)
    return D


def fano(t):
    return max(t)<21 and min(t)//7==max(t)//7


def axis(v):
    w = tuple(a%3 for a in v)
    return min(w,tuple(-a%3 for a in w))


def spread(T,F):
    check(len(T)==100 and len(F)==100 and
          sorted(tuple(sorted(p)) for t in T for p in combinations(t,2))==
          list(combinations(range(25),2)),'Steiner triples')
    check(Counter(min(t)//7 for t in T if fano(t))=={0:7,1:7,2:7},'three planes')
    for i in range(25):
        axes = {(0,0,1)}
        for h,t in enumerate(T):
            if i not in t:
                continue
            v = F[h][t.index(i)]
            check(any(v) and all(0<=a<3 for a in v),'nonzero form')
            check(i>=21 or (v[0]==0)==fano(t),'internal/external')
            axes.add(axis(v))
        check(len(axes)==13,'direction repetition')


def embed(i,v):
    return [0]*(3*i)+list(v)+[0]*(72-3*i)


def family():
    T,F,flags = [],[],[]
    for line in (HOME/'forms.txt').read_text().splitlines():
        k,i,j,l,u,v,w,z = line.split()
        t = list(map(int,(i,j,l)))
        check(t==sorted(t) and (k=='F')==fano(t),'triple format')
        T.append(t)
        F.append([list(map(int,r)) for r in (u,v,w)])
        flags.append(z)
    spread(T,F)
    for g in range(3):
        rows = []
        for t,f in zip(T,F):
            if fano(t) and min(t)//7==g:
                for j in [1,2]:
                    a = embed(t[0],f[0])
                    b = embed(t[j],f[j])
                    rows.append([x-y for x,y in zip(a,b)])
        check(reduce3(rows)==14,'coarse rank')
    fixed, edges, free, pinned = [],[],[0]*25,[[] for _ in range(25)]
    for t,f,z in zip(T,F,flags):
        if fano(t):
            continue
        pinned[t[0]].append(f[0])
        for j,tag in enumerate(z,1):
            check(tag in '-ab','flag')
            if tag=='a':
                free[t[j]] += 1
            else:
                pinned[t[j]].append(f[j])
            if tag=='-':
                a = embed(t[0],f[0])
                b = embed(t[j],f[j])
                fixed.append([x-y for x,y in zip(a,b)])
                edges.append({t[0],t[j]})
    check(len(fixed)==reduce3(fixed)==75,'fixed row basis')
    S = {0}
    for _ in range(25):
        S |= {a for e in edges if e&S for a in e}
    check(len(S)==25, 'fixed edges')
    for i,L in enumerate(pinned):
        if i>=21:
            L.append([0,0,1])
        check(any(all(reduce3(y)==3 for y in combinations(x,3))
                  for x in combinations(L,4)),'projective frame')
    S = set(range(21,25))
    sizes = [4]
    while len(S)<25:
        S |= {x for t in T if max(t)>=21 and len(S.intersection(t))>=2 for x in t}
        check(len(S)>sizes[-1],'source closure')
        sizes.append(len(S))
    lines = [t for t in T if max(t)<7]
    check(len({tuple(sorted(tuple(sorted(p[i] for i in t)) for t in lines))
               for p in permutations(range(7))})==30,'plane labelings')
    print('PASS STS(25), Fano ranks 14, external basis rank 75, connected')
    print('PASS closure from the single sites',sizes,'and 25 projective frames')
    print('Movable forms by site',free)
    m = sum((-1)**i*comb(7,i)*perm(7,i)*factorial(9)**i*factorial(63-9*i)
            for i in range(8))
    count = (30*m//2)**3*2**83*prod(factorial(i) for i in free)*((3**83-1)//2)
    check(count>2**1206 and count*80>81*2**1206, 'class bound')
    print('Number of asymmetric classes in indexed family',count)
    print('PASS more than 2^1206 classes even after the partial geometry bound')
    return count


def graph6(path,k,lam,mu):
    g = path.read_bytes()
    n = 700
    check(g[:4]==bytes([126,63,73,123]) and g[-1:]==b'\n','graph6 header')
    size = n*(n-1)//2
    check(len(g)==5+(size+5)//6 and all(63<=b<=126 for b in g[4:-1]),'length')
    r = [0]*n
    bits = [((b-63)>>j)&1 for b in g[4:-1] for j in range(5,-1,-1)]
    check(not any(bits[size:]),'padding')
    pos = 0
    for i in range(n):
        for j in range(i):
            if bits[pos]:
                r[i] |= 1<<j
                r[j] |= 1<<i
            pos += 1
        check(r[i]>>i==0,'loop')
        check(r[i].bit_count()<=k,'partial degree')
    for i,x in enumerate(r):
        check(x.bit_count()==k,'degree')
        for j in range(i):
            check((x&r[j]).bit_count()==(lam if (x>>j)&1 else mu),'common neighbors')
    print('PASS',(n,k,lam,mu),n*k//2,'edges,',size,'pairs')
    return r


def witness(folder,D):
    A = graph6(folder/'700_243.g6',243,90,81)
    B = graph6(folder/'700_456.g6',456,293,304)
    check(all((x^y)==(1<<700)-1-(1<<i) for i,(x,y) in enumerate(zip(A,B))),'complement')
    # A graph-only obstruction to any old core. In its neighborhood the
    # number of local codegrees divisible by 9 in every row would be 27.
    candidates = []
    for u,N in enumerate(A):
        V = [r&N for j,r in enumerate(A) if (N>>j)&1]
        if all(sum((v&w).bit_count()%9==0 for w in V)==27 for v in V):
            candidates.append(u)
    print('Old-core candidates from local codegrees',len(candidates))
    check(len(candidates)<25,'graph-only obstruction inconclusive')
    T,F,C = [],[],[]
    for line in (folder/'labels.txt').read_text().splitlines():
        z = list(map(int,line.split()))
        check(len(z)==15,'record')
        T.append(z[:3])
        F.append([z[j:j+3] for j in (3,6,9)])
        C.append(z[12:])
    spread(T,F)
    maps = [list(map(int,line.split())) for line in (folder/'matching.txt').read_text().splitlines()]
    check(len(maps)==3,'matching count')
    for m in maps:
        check(sorted(m)==list(range(63)) and m[1]<m[2],'orientation')
        check(all(len({t//9 for t in m[k:k+9]})>=2 for k in range(0,63,9)),'mixed sites')
    # Evaluate each edge separately using nominal or source coordinates.
    labels = {}
    K = []
    for t,f,c in zip(T,F,C):
        for i,j in permutations(range(3),2):
            labels[t[i],t[j]] = (*f[i],c[i])
        if not fano(t):
            K.append([sum(e) for e in zip(*(embed(i,v) for i,v in zip(t,f)))]+[sum(c)])
    def value(v,w):
        i,x,y,c = v
        a,b,d,e = labels[i,w[0]]
        return (a*x+b*y+d*c+e)%3
    positions = list(product(range(25),range(3),range(3),range(3)))
    def source(v):
        i,x,y,c = v
        if i>=21:
            return v
        g,r = divmod(i,7)
        j,q = divmod(maps[g][9*r+3*y+c],9)
        return (7*g+j,x,q//3,q%3)
    old = list(map(source,positions))
    check(not any(r & ((1<<25)-1) for r in A[:25]),'core')
    for u,a in enumerate(positions):
        i = a[0]
        check((A[25+u]&((1<<25)-1))==sum(1<<p for p in D[i]),'core attachment')
        for v in range(u):
            b = positions[v]
            j = b[0]
            if i==j:
                edge = a[3]!=b[3]
            else:
                x,y = (a,b) if i<21 and i//7==j//7 else (old[u],old[v])
                edge = value(x,y)==value(y,x)
            check(((A[25+u]>>(25+v))&1)==edge,'edge disagrees with coordinates')
    print('PASS every edge reconstructed from source and nominal coordinates')
    r,s = reduce3([v[:-1] for v in K]),reduce3(K)
    print('External label sum ranks',r,s)
    if s>r:
        print('PASS no independent transversal, complement is not pg(24,18,16)')


if __name__=='__main__':
    D = triplane()
    total = family()
    path = Path(sys.argv[1]) if len(sys.argv)>1 else HOME/'data'
    check(0<=int((path/'rank.txt').read_text())<total,'index')
    witness(path,D)
