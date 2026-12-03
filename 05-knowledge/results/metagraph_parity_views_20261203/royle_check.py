"""Exact checks for the coloured line kernel, its highest Walsh level, and the reflection fold."""
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial


def coords(n):
    edges = list(combinations(range(n), 2))
    return edges, {edge: 1 << i for i, edge in enumerate(edges)}


def flag_data(n, word):
    edges, ix = coords(n)
    backwards = 0
    nonpath = []
    paired = []
    path = 0
    matching = 0
    for i, j in edges:
        a, b = word[i], word[j]
        e = ix[tuple(sorted((a, b)))]
        if a > b:
            backwards |= e
        if j == i + 1:
            path |= e
        else:
            nonpath.append(e)
            h, k = n-1-j, n-1-i
            if (i, j) <= (h, k):
                mate = ix[tuple(sorted((word[h], word[k])))]
                paired.append(e | mate)
        if i+j == n-1:
            matching |= e
    return backwards, path, nonpath, paired, matching


def subset_xors(basis):
    seen = [0]
    for bit in basis:
        seen.extend([x ^ bit for x in seen])
    return seen


def walsh(values):
    values = list(values)
    stride = 1
    while stride < len(values):
        for start in range(0, len(values), 2 * stride):
            for j in range(start, start+stride):
                a, b = values[j], values[j+stride]
                values[j], values[j+stride] = a+b, a-b
        stride *= 2
    return values


def pair_check(n):
    """Both relabelling-independent kernels on every pair of labelled Walsh characters."""
    edges, _ = coords(n)
    size = 1 << len(edges)
    full = size-1
    for blue in (False, True):
        matrix = [[0]*size for _ in range(size)]
        predicted = [[0]*size for _ in range(size)]
        for word in permutations(range(n)):
            inv, path, free, orbits, _ = flag_data(n, word)
            coords_used = orbits if blue else free
            for choice in subset_xors(coords_used):
                t = inv ^ choice
                matrix[t][t ^ (full ^ path)] += 1
            eligible = [d for d in range(size) if all((d & chunk).bit_count() % 2 == 0 for chunk in coords_used)]
            for f in range(size):
                sign_fin = (f & (full ^ path)).bit_count()
                for d in eligible:
                    value = (-1)**((sign_fin + (d & inv).bit_count()) % 2)
                    predicted[f ^ d][f] += value << len(coords_used)
        rows = [walsh(row) for row in matrix]
        exact = list(zip(*(walsh(col) for col in zip(*rows))))
        assert all(list(x)==y for x,y in zip(exact,predicted))


def pfaff(x, labels):
    if not labels:
        return 1
    a = labels[0]
    return sum((-1)**(k-1) * x[a, b] * pfaff(x, labels[1:k]+labels[k+1:])
               for k, b in enumerate(labels[1:], start=1))


def top_level(n):
    edges, ix = coords(n)
    size = 1 << len(edges)
    blue = [0] * size
    total = [0] * size
    match_sign = {}
    for word in permutations(range(n)):
        inv, path, free, orbits, matching = flag_data(n, word)
        for t in subset_xors(orbits):
            blue[t ^ inv] += 1
        for t in subset_xors(free):
            total[t ^ inv] += 1
        g = size-1 ^ matching
        phase = (-1)**((g & inv).bit_count() % 2)
        assert match_sign.setdefault(g, phase) == phase
    r = n//2
    beta_hat, h_hat = walsh(blue), walsh(total)
    deg_b = len(edges) - r
    deg_h = 2*((n-1)//2)
    assert max(i.bit_count() for i,v in enumerate(h_hat) if v) == deg_h
    top = {i:v for i,v in enumerate(beta_hat) if v and i.bit_count() >= deg_b}
    m = (n-1)*(n-2)//2
    b = (m+(n-1)//2)//2
    assert top == {i: s*(2**(b+r))*factorial(r) for i,s in match_sign.items()}
    if n >= 4:
        assert max(i.bit_count() for i in range(size) if beta_hat[i]!=h_hat[i]) == deg_b
    x = {e:1 for e in edges}
    if n%2:
        x.update({(i,n):1 for i in range(n)})
    # Checking every input through n=5 suffices to calibrate the Pfaffian signs;
    # at n=6 the coefficient check above still covers all 32768 inputs.
    if n <= 5:
        for t in range(size):
            x.update({e:1-2*int(bool(t & ix[e])) for e in edges})
            prod_sign = (-1)**(t.bit_count()%2)
            phi = prod_sign*pfaff(x, tuple(range(n+n%2)))
            if n%2:
                phi *= (-1)**r
            direct = sum(s*(-1)**((i&t).bit_count()%2) for i,s in match_sign.items())
            assert direct==phi
    print("sites",n,"degrees (total, blue)",(deg_h,deg_b),"top graph supports",len(top))


def determinant(matrix):
    """Exact fraction-free elimination; I+2M has odd nonzero leading principal minors."""
    a = [row.copy() for row in matrix]
    denom = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot != 0
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                num = pivot*a[i][j] - a[i][k]*a[k][j]
                assert num%denom==0
                a[i][j] = num//denom
        denom = pivot
    return a[-1][-1]


def reflection_check(n):
    r=n//2
    edges, ix = coords(n)
    rev=lambda i: n-1-i
    orbits=sorted(set(min(edge,(rev(edge[1]),rev(edge[0]))) for edge in edges))
    counts=Counter()
    # The 4^binom(r,2) values on different pairs are unrestricted.
    # Internal signs can be held positive for the value spectrum because
    # every signed folded tournament already occurs with all these signs +.
    internal={e for e in orbits if e[0]+e[1]==n-1}
    for labels in product((1,-1), repeat=len(orbits)-len(internal)):
        signs=dict(zip([e for e in orbits if e not in internal],labels))
        signs.update({e:1 for e in internal})
        def compute(reverse_free):
            x={}
            whole=1
            for e in edges:
                i,j=e
                v=signs[min(e,(rev(j),rev(i)))]
                if reverse_free and j!=i+1:
                    v=-v
                x[e]=v
                x[j,i]=-v
                whole*=v
            folded=[[int(i==j) for j in range(r)] for i in range(r)]
            for i,j in permutations(range(r),2):
                folded[i][j]=-x[i,rev(i)]*(x[i,j]-x[i,rev(j)])
            assert determinant(folded)==whole*pfaff(x, tuple(range(n)))
            cyclic = sum(bool(folded[i][j] and folded[j][k] and folded[k][i])
                         or bool(folded[j][i] and folded[k][j] and folded[i][k])
                         for i,j,k in combinations(range(r),3))
            value=determinant(folded)
            assert (value-1-8*cyclic)%16==0
            return value,folded

        value,matrix=compute(False)
        counts[value]+=1
        _,other=compute(True)
        assert all((bool(matrix[i][j]) != bool(other[i][j])) == (abs(i-j)==1)
                   for i,j in permutations(range(r),2))
    print("sites",n,"self-converse Pfaffian values",sorted(counts))


def folded_spectrum(r):
    """Conjugation by a diagonal sign matrix makes all signs at site zero positive."""
    pairs=list(combinations(range(r),2))
    perms=list(permutations(range(r)))
    seen=set()
    values=set()
    for t in range(1<<len(pairs)):
        if t in seen:
            continue
        matrix=[[0]*r for _ in range(r)]
        arcs=[]
        for k,(i,j) in enumerate(pairs):
            a,b=(j,i) if (t>>k)&1 else (i,j)
            matrix[a][b]=1
            arcs.append((a,b))
        seen.update(sum((matrix[p[j]][p[i]]<<k) for k,(i,j) in enumerate(pairs)) for p in perms)
        variable=[arc for arc in arcs if 0 not in arc]
        for signs in product((1,-1),repeat=len(variable)):
            folded=[[int(i==j) for j in range(r)] for i in range(r)]
            for a,b in arcs:
                folded[a][b]=2
            for (a,b),v in zip(variable,signs):
                folded[a][b]=2*v
            values.add(determinant(folded))
    print("sites",2*r,"all signed quotient determinants",sorted(values))
    return values


def diamonds_congruence(n):
    edges, ix = coords(n)
    quads = list(combinations(range(n), 4))
    four_site_tests = []
    for sites in quads:
        quad_edges = list(combinations(sites, 2))
        quad_mask = sum(ix[e] for e in quad_edges)
        diamond_masks = set()
        for subset in range(64):
            score = dict.fromkeys(sites, 0)
            encoded = 0
            for k,(a,b) in enumerate(quad_edges):
                if (subset>>k)&1:
                    score[b] += 1
                    encoded |= ix[a,b]
                else:
                    score[a] += 1
            if sorted(score.values()) in ([0,2,2,2], [1,1,1,3]):
                diamond_masks.add(encoded)
        four_site_tests.append((quad_mask,diamond_masks))
    for t in range(1<<len(edges)):
        x = {e: 1-2*int(bool(t&ix[e])) for e in edges}
        j = (-1)**(t.bit_count()%2)*pfaff(x,tuple(range(n)))
        delta = sum((t & mask) in diamonds for mask,diamonds in four_site_tests)
        assert (j-1-4*delta)%8==0
    print("sites",n,"all signed Pfaffians modulo 8 agree with induced diamond parity")


def blue_partition_count(n):
    """Exact binary adjacency on all self-converse nodes via a marked reversing involution."""
    from array import array

    edges, _ = coords(n)
    def representative(a,b):
        i,j=sorted((a,b))
        return min((i,j),(n-1-j,n-1-i))
    orbits=sorted({representative(i,j) for i,j in edges})
    codes={e:i for i,e in enumerate(orbits)}
    k=len(orbits)
    bits=[1<<i for i,(a,b) in enumerate(orbits) if b>a+1]
    gens=[]
    p=list(range(n))
    p[0],p[-1]=p[-1],p[0]
    gens.append(p)
    for j in range(n//2-1):
        p=list(range(n))
        p[j],p[j+1]=p[j+1],p[j]
        p[-1-j],p[-2-j]=p[-2-j],p[-1-j]
        gens.append(p)
    actions=[]
    for p in gens:
        offset=0
        tab=[[0]*256 for _ in range(4)]
        for i,(a,b) in enumerate(orbits):
            x,y=p[a],p[b]
            offset|=int(x>y)<<i
            source=codes[representative(x,y)]
            for v in range(256):
                if (v>>(source%8))&1:
                    tab[source//8][v]|=1<<i
        actions.append((offset,*tab))
    # Every desired class contains a fixed-spine presentation. Only fill its
    # centralizer orbit on first encounter, caching all its reflected boards.
    labels=array('H',[0])*(1<<k)
    count=0
    def get(board):
        nonlocal count
        if labels[board]:
            return labels[board]-1
        count+=1
        stack=[board]
        labels[board]=count
        for x in stack:
            a,b,c,d=x&255,(x>>8)&255,(x>>16)&255,x>>24
            for off,t0,t1,t2,t3 in actions:
                y=off^t0[a]^t1[b]^t2[c]^t3[d]
                if not labels[y]:
                    labels[y]=count
                    stack.append(y)
        return count-1
    adj=[]
    all_bits=sum(bits)
    for x in subset_xors(bits):
        y=x^all_bits
        if x>y:
            continue
        i,j=get(x),get(y)
        adj.extend([0]*(count-len(adj)))
        if i!=j:
            adj[i]^=1<<j
            adj[j]^=1<<i
    assert all(row.bit_count()%2 for row in adj)
    pivots={}
    for row in adj:
        while row:
            col=row.bit_length()-1
            if col not in pivots:
                pivots[col]=row
                break
            row^=pivots[col]
    print("sites",n,"blue nodes",count,"binary rank",len(pivots),"Gallai allocation exponent",count-len(pivots))
    free_columns=[j for j in range(count) if j not in pivots]
    signature=[0]*count
    for k,j in enumerate(free_columns):
        signature[j]=1<<k
    for j in sorted(pivots):
        dependencies=pivots[j]^(1<<j)
        while dependencies:
            bit=dependencies&-dependencies
            signature[j]^=signature[bit.bit_length()-1]
            dependencies^=bit
    multiplicities=Counter(signature)
    movable=count-multiplicities[0]
    if n>=7:
        classes=len(set(signature)-{0})
        assert (movable,classes)=={7:(60,22),8:(171,167),9:(2728,2724),10:(8780,8780)}[n]
        print("movable nodes",movable,"distinct nonzero membership readings",classes)
    if n==7:
        weights=Counter(sum(freq for u,freq in multiplicities.items() if (u&v).bit_count()%2)
                        for v in range(1<<len(free_columns)))
        assert weights=={0:1,8:2,16:27,24:28,32:171,40:26,48:1}
    return count,len(pivots)


if __name__ == "__main__":
    for n in (3,4):
        pair_check(n)
    for n in (3,4,5,6):
        top_level(n)
    for n in (4,6,8):
        reflection_check(n)
    assert folded_spectrum(4)=={-31,-15,-7,1,9,17,33}
    ten = folded_spectrum(5)
    assert (len(ten),min(ten),max(ten))==(36,-183,161)
    for n in (4,6):
        diamonds_congruence(n)
    expected = [(2,2),(2,2),(8,8),(12,12),(88,80),(176,148),(2752,2558)]
    assert [blue_partition_count(n) for n in range(3,10)] == expected
    import sys
    if "--ten" in sys.argv:
        assert blue_partition_count(10)==(8784,8700)
