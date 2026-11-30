"""Exact constructions. Run with Python 3, standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt

F = range(5)
PERMS = [(0,) + s for s in permutations(range(1, 5))]
ORIG = tuple(h*i % 5 for h, i in product(F, repeat=2))


def tables():
    """Generate gauge-normalized shifts by the four-cycle exclusion itself."""
    found = set()
    def extend(rows):
        if len(rows) == 5:
            found.add(sum(rows, ()))
            return
        for s in PERMS:
            if all(len({(x-y) % 5 for x, y in zip(s, t)}) == 5 for t in rows):
                extend(rows + (s,))
    extend(((0,)*5,))
    return found


def graph(m):
    adj = [set() for _ in range(50)]
    def link(v, w):
        adj[v].add(w)
        adj[w].add(v)
    for h, j in product(F, repeat=2):
        link(5*h+j, 5*h+(j+1)%5)
        link(25+5*h+j, 25+5*h+(j+2)%5)
        for i in F:
            link(5*h+j, 25+5*i+(j+m[5*h+i])%5)
    return adj


def graphcheck(m):
    a = graph(m)
    assert all(len(s) == 7 for s in a)
    pairs = list(combinations(range(50), 2))
    assert all(not(a[x] & a[y]) for x, y in pairs if y in a[x])
    cycles4 = sum(len(c)*(len(c)-1)//2 for c in (a[x]&a[y] for x,y in pairs))//2
    return cycles4


def directed_squares(m):
    """Orient every HS edge by its two distinct punctured-Paley labels."""
    residues = [pow(3,j,11) for j in F]
    squares = set(residues)
    labels = [residues[v%5]*(1 if v<25 else -1) % 11 for v in range(50)]
    outs = [{w for w in row if (labels[w]-labels[v])%11 in squares}
            for v,row in enumerate(graph(m))]
    return sum(v in outs[z] for v,row in enumerate(outs) for w in row
               for y in outs[w] for z in outs[y])//4


def reads(bank, edges):
    cells = tuple(sorted({5*(p % 5)+q % 5 for p, q in edges}))
    return Counter(tuple(m[j] for j in cells) for m in bank)


def square_edges(vals):
    return [(p, q) for p, q in combinations(vals, 2) if isqrt(p+q)**2 == p+q]


def word(x, length):
    bits = []
    for _ in range(length):
        assert x.denominator % 2
        bits.append(x.numerator % 2)
        x = (3*x+1)/2 if bits[-1] else x/2
    return tuple(bits), x


if __name__ == "__main__":
    bank = tables()
    tensor = {tuple(x*y % 5 for x, y in product(a, b)) for a, b in product(PERMS, repeat=2)}
    assert len(bank) == 144 and bank == tensor
    assert graphcheck(ORIG) == 0
    for v in range(25):
        m = list(ORIG)
        m[v] = (m[v]+1) % 5
        assert graphcheck(m) == 20

    altered = list(ORIG)
    altered[6], altered[9] = altered[9], altered[6]
    assert Counter(altered) == Counter(ORIG)
    assert (graphcheck(altered), directed_squares(altered), directed_squares(ORIG)) == (35,20,0)
    print("Transposing cells (1,1),(1,4) gives 35 quadrangles, including 20 directed.")
    inner = tuple(product(range(1, 5), repeat=2))
    counts4 = Counter(len(reads(bank, s)) for s in combinations(inner, 4))
    assert max(counts4) == 120
    assert len(reads(bank, [(1,1), (1,2), (1,3), (2,1), (3,1)])) == 144
    print("Normalized admissible HS tables:",len(bank),"; best four-cell count:",max(counts4))

    early = (2, 3, 5, 7, 11, 13)
    middle, late = (17,19,23,31,47), (29,41,59,71)
    def cut(shores):
        return [(p,q) for p,q in product(early,shores) if isqrt(p+q)**2 == p+q]
    ogg = cut(middle+late)
    assert all(altered[5*(p%5)+q%5]==ORIG[5*(p%5)+q%5] for p,q in ogg+[(11,53)])
    assert len(cut(middle)) == 4 and len(cut(late)) == 2
    assert Counter(reads(bank,ogg).values()) == {2:72}
    add = cut((37,43,53,61,67,73,79,83,89,97))
    extra = [(p,q,len(reads(bank,ogg+[(p,q)]))) for p,q in add]
    assert sorted(extra) == [(2,79,72),(3,61,72),(3,97,72),(11,53,144),(11,89,144)]
    print("Ogg cut:",ogg,"; each of 72 responses has two tables. Extra readings:",extra)
    counts = [len(reads(bank,square_edges(range(1,n+1)))) for n in range(1,26)]
    assert counts == [1,1,4,4,4,16,64,64,120,120,120,120]+[144]*13
    prefix = square_edges(range(1,13))
    assert len(reads(bank,prefix+[(3,13)])) == 136
    assert len(reads(bank,prefix+[(12,13)])) == 144
    print("Integer square-sum prefix readings:",counts)

    for r in range(48):
        bits, end = word(Fraction(r), 4)
        assert word(Fraction(r+48), 4) == (bits,end+3**(sum(bits)+1))
    assert len({(word(Fraction(n),4)[0], n%3) for n in range(48)}) == 48
    for x, last in [(Fraction(1,53),Fraction(37,53)),(Fraction(1,53)+48,Fraction(1468,53))]:
        assert word(x,4) == ((1,0,0,1),last)
    print("Collatz residues: 48 words-with-tags; 1/53 and 2545/53 return 37/53 and 1468/53.")
    # The affine square-sum relation forces opposite Gaussian splitting for odd endpoints.
    typ = lambda p: "R" if p==2 else ("I" if p%4==3 else "S")
    assert Counter((typ(p),typ(q)) for p,q in ogg)=={("R","I"):2,("S","I"):3,("I","S"):1}
