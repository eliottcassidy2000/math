"""Fixed-spine contrast and the all-length cyclic enclosure certificate."""
from itertools import combinations, permutations
from math import comb, gcd
from chan_pak_independent_questions import check, covers, slots, content, relays


def board(n, rev):
    out = [0]*n
    for i,j in combinations(range(n), 2):
        if (i,j) in rev:
            i,j = j,i
        out[i] |= 1<<j
    return tuple(out)


def via_orders(B):
    n = len(B)
    freq = [0]*n
    for v in permutations(range(n)):
        freq[sum(1-((B[i]>>j)&1) for i,j in zip(v,v[1:]))] += 1
    return [sum(m*comb(x+n-1-b,n) for b,m in enumerate(freq))
            for x in range(7)]


def forest(n, edges):
    adj = [[] for _ in range(n)]
    for i,j in edges:
        adj[i].append(j)
        adj[j].append(i)
    if max(map(len,adj))>2:
        return 0
    used = set()
    sizes = []
    for i in range(n):
        if i in used or len(adj[i])>1:
            continue
        z = 0
        while i not in used:
            used.add(i)
            z += 1
            i = next((j for j in adj[i] if j not in used),i)
        sizes.append(z)
    if len(used)<n or any(s%2==0 for s in sizes):
        return 0
    return 2**sum(s>1 for s in sizes)


def all_faces(n):
    d = 2*((n-1)//2)
    chords = [e for e in combinations(range(n),2) if e[1]-e[0]>1]
    tab = []
    for a in range(1<<len(chords)):
        B = board(n,[e for j,e in enumerate(chords) if a>>j&1])
        c = covers(B)
        tab.append(tuple(slots(c,z) for z in (1,2,3)))
    counts = {0:0,2:0,4:0}
    for I in combinations(range(len(chords)),d):
        S = sum(1<<j for j in I)
        amp = forest(n,[chords[j] for j in I])
        ns = []
        for a in range(S+1):
            if a&S==a:
                ns.append((a,(-1)**a.bit_count()))
        vals = set()
        for freeze in range(len(tab)):
            if freeze&S:
                continue
            w = tuple(sum(sign*tab[freeze+a][z] for a,sign in ns) for z in range(3))
            check(abs(w[0])==amp and all(v==w[0]*z**(n-d)
                                        for z,v in enumerate(w,1)), (n,I,freeze,w))
            vals.add(w)
            counts[amp] += 1
        check(len(vals)==1, (n,I))
    print('order and faces by absolute contrast',n,counts)


def test_tower(P):
    D = [P[i+1]-P[i] for i in range(6)]
    A = [0]+[P[i+1]+P[i-1]-3*P[i] for i in range(1,6)]
    F, B = [0,1], [0,1]
    for i in range(1,6):
        F.append(A[i]*F[i]+D[i-1]**2*F[i-1])
        B.append(B[i]*D[i])
    def resultant(r):
        b = 1
        for i in range(r,2*r):
            b *= D[i]
        return B[2]*F[2*r]-F[2]*F[r]*b
    g = gcd(resultant(2),resultant(3))
    check(g in (1,7), (P,g))
    for q in (3,5,7):
        for s in range(1,q):
            check(any((D[i]*(i+1)**s-A[i]*i**s-D[i-1]*(i-1)**s)%q
                      for i in range(1,(q+1)//2)), (q,s,P))
    return g


def face():
    flips = [(0,2),(2,4),(1,4),(1,5)]
    H, K, G, lines, res = [], [], [], set(), {}
    for i in range(16):
        a = i^(i>>1)
        B = board(6,[(0,3),(0,5)]+[e for j,e in enumerate(flips) if a>>j&1])
        P = via_orders(B)
        f = covers(B)
        check(P==[slots(f,z) for z in range(7)],(i,P))
        h,k = P[1:3]
        H.append(h)
        K.append(k)
        G.append(content(f))
        lines.add((k-h,k-3*h))
        if G[-1]==1:
            res[h] = test_tower(P)
        else:
            check(G[-1]==3,i)
        for s in (1,2):
            T = relays(B,board(s,[]))
            ft = covers(T)
            check(ft[1]==(k-h)*2**s+3*h-k and content(ft)==G[-1],(s,i,ft))
    print('Gray H',H,'G',G)
    print('slopes and offsets',sorted(lines),'resultant gcds',res)
    check(G.count(1)==12 and not any(x+2 in H for x in H),H)
    def alt(a):
        return sum((-1)**i*x for i,x in enumerate(a))
    check(alt(H)==-2 and alt(K)==-8,(H,K))
    row = H[:]
    while len(row)>1:
        row = [abs(x-y) for x,y in zip(row,row[1:])]
    check(row==[2],row)
    gaps = [(b-a,y-x) for (a,x),(b,y) in zip(sorted(lines),sorted(lines)[1:])]
    check((12,4) in gaps and all(d>=12 and 2*d-e>=20 for d,e in gaps),gaps)


if __name__=='__main__':
    for n in (4,5,6):
        all_faces(n)
    face()
