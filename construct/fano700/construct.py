"""Fano rematching, 20 Dec 2026. Requires Python 3.10+ and NumPy.

Every legal rank produces an asymmetric SRG and its complement. See proof.pdf.
"""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, perm, prod
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def load():
    D = np.array([list(map(int,r)) for r in (HERE/'triplane.txt').read_text().split()])
    T,F,J = [],[],[]
    for row in (HERE/'forms.txt').read_text().splitlines():
        kind,a,b,c,x,y,z,flags = row.split()
        T.append([int(a),int(b),int(c)])
        F.append([list(map(int,f)) for f in (x,y,z)])
        J.append(list(kind+flags))
    return D,np.array(T),np.array(F),np.array(J)


@lru_cache(None)
def avoid(n,f,g):
    """n slots, f untouched destination sites, g untouched source sites."""
    return sum((-1)**j*comb(f,j)*perm(g,j)*factorial(9)**j*factorial(n-9*j)
               for j in range(min(f,g)+1))


MIXED = avoid(63,7,7)//2
SHIFT = (3**83-1)//2


def ways(prefix):
    """Completions of the current partial matching avoiding all pure sites."""
    n = 63-len(prefix)
    f,r = divmod(n,9)
    if not r and len(prefix)>=9 and len({x//9 for x in prefix[-9:]})==1:
        return 0
    g = 7-len({x//9 for x in prefix})
    ans = avoid(n,f,g)
    if r:
        tail = prefix[-(9-r):]
        source = tail[0]//9
        if all(t//9==source for t in tail) and all(t//9!=source for t in prefix[:r-9]):
            ans -= factorial(r)*avoid(n-r,f,g)
    return ans


def unrank_matching(k):
    # Choose an unordered pair for positions 1 and 2, then position 0 and 3..62.
    # Global inversion of (y,c) interchanges 1 and 2 at the first site.
    seq = []
    remaining = list(range(63))
    if not 0<=k<MIXED:
        raise ValueError('invalid matching rank')
    while remaining:
        for chunk in combinations(remaining,2 if not seq else 1):
            count = ways(seq+list(chunk))
            if k<count:
                seq.extend(chunk)
                for x in chunk:
                    remaining.remove(x)
                break
            k -= count
        else:
            raise ValueError('unranking failure')
    return np.array([seq[2],seq[0],seq[1],*seq[3:]])


def unrank_permutation(n,k):
    a = list(range(n))
    out = []
    while a:
        k,j = divmod(k,len(a))
        out.append(a.pop(j))
    return out


@lru_cache(None)
def planes():
    lines = [t for t in combinations(range(7),3) if (t[0]+1)^(t[1]+1)==t[2]+1]
    seen = {}
    for p in permutations(range(7)):
        signature = tuple(sorted(tuple(sorted(p[i] for i in t)) for t in lines))
        seen.setdefault(signature,p)
    if len(seen)!=30:
        raise ValueError('unexpected plane count')
    return list(seen.values())


def options(T,J):
    return [[(h,j) for h,j in zip(*np.where((T==i)&(J=='a')))] for i in range(25)]


def count():
    _,T,_,J = load()
    return (30*MIXED)**3 * prod(factorial(len(u)) for u in options(T,J))*2**83*SHIFT


def parameters(rank):
    D,T,F,J = load()
    if not 0<=rank<count():
        raise ValueError('rank outside the family')
    # Orientations and constants. Choose one of each opposite pair of
    # nonzero vectors by requiring the highest
    # nonzero trit +1. The encoding below uses leading blocks of size 3^j.
    rank,idx = divmod(rank,SHIFT)
    u = 0
    while idx>=3**u:
        idx -= 3**u
        u += 1
    b = np.zeros((100,3),dtype=np.int64)
    for k,(h,j) in enumerate(zip(*np.where((J=='a')|(J=='b')))):
        if k<u:
            idx,b[h,j] = divmod(idx,3)
        if k==u:
            b[h,j] = 1
    for group in options(T,J):
        rank,m = divmod(rank,factorial(len(group)))
        fixed = [F[h,j].copy() for h,j in group]
        for (h,j),i in zip(group,unrank_permutation(len(group),m)):
            F[h,j] = fixed[i]
    for h,j in zip(*np.where((J=='a')|(J=='b'))):
        rank,neg = divmod(rank,2)
        F[h,j] *= 1-2*neg

    maps = []
    for g in range(3):
        rank,j = divmod(rank,30)
        p = np.array(planes()[j])
        internal = (J[:,0]=='F') & (T[:,0]//7==g)
        T[internal] = 7*g+p[T[internal]%7]
        rank,m = divmod(rank,MIXED)
        maps.append(unrank_matching(m))
    if rank:
        raise ValueError('unconsumed digits')
    return D,T,F%3,b,np.array(maps)


def site(i):
    return slice(25+27*i,52+27*i)


def direct(D,T,F,b):
    xyz = np.indices((3,3,3)).reshape(3,-1)
    A = np.zeros((700,700),dtype=np.int64)
    for i in range(25):
        v = site(i)
        A[v,:25] = D[i]
        A[:25,v] = D[i,:,None]
        A[v,v] = xyz[2,:,None]!=xyz[2]
    for t,f,e in zip(T,F,b):
        values = (f@xyz+e[:,None])%3
        for i,j in combinations(range(3),2):
            v,w = site(t[i]),site(t[j])
            A[v,w] = values[i,:,None]==values[j]
            A[w,v] = A[v,w].T
    return A


def rematch(A,maps):
    G = A.copy()
    for g,p in enumerate(maps):
        start = 25+189*g
        U = (start+np.arange(189)).reshape(7,3,9).transpose(0,2,1).reshape(63,3)
        V = np.r_[25:start,start+189:700]
        G[U[:,:,None],V] = G[U[p][:,:,None],V]
        G[V[:,None],U.ravel()] = G[U.ravel()][:,V].T
    return G


def graph6(A):
    n = len(A)
    head = bytes([126]+[63+((n>>i)&63) for i in (12,6,0)])
    bits = A[np.tril_indices(n,-1)]
    digits = 63+np.pad(bits,(0,(-len(bits))%6)).reshape(-1,6)@(1<<np.arange(5,-1,-1))
    return head+digits.astype(np.uint8).tobytes()+b'\n'


def generate(rank,out):
    D,T,F,b,maps = parameters(rank)
    G = rematch(direct(D,T,F,b),maps)
    E = np.eye(len(G),dtype=int)
    if not ((G==G.T).all() and (G.sum(0)==243).all() and not G.diagonal().any()
            and (G@G==162*E+9*G+81).all()):
        raise ValueError('SRG check failed')
    out.mkdir(parents=True,exist_ok=True)
    (out/'rank.txt').write_text(str(rank)+'\n')
    np.savetxt(out/'matching.txt',maps,fmt='%d')
    np.savetxt(out/'labels.txt',np.c_[T,F.reshape(100,9),b],fmt='%d')
    (out/'700_243.g6').write_bytes(graph6(G))
    (out/'700_456.g6').write_bytes(graph6(1-E-G))


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--rank',type=int,default=0)
    p.add_argument('--out',type=Path,default=HERE/'data')
    p.add_argument('--count',action='store_true')
    args = p.parse_args()
    if args.count:
        print(count())
    else:
        generate(args.rank,args.out)
