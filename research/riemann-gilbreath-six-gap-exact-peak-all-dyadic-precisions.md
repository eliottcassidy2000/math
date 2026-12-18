# Sharp six-gap deck peak at every dyadic precision k>=3

[Fourier sampling thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797610733438619)
and [the actual precision-16 consecutive-prime example](https://github.com/eliottcassidy2000/math/blob/f4dae52490105e9c62c4dc6a8f96283fa87ec89d/research/gilbreath-six-gap-deck-sharp-21-mod16-actual-primes.md).

Let q=2^k, k>=3. Consider two positive-integer half-gap words of
length six with the same first and last terms, same multiset of directed
neighbors, identical full absolute-difference triangles modulo q (input
row included), different integer apices, and admissible seven-site
prime wheels for both words. Their least possible peak half-gap is
```
q+4   if k is odd;
q+5   if k is even.
```
This is exact for the wheel model. In particular it is a uniform
lower bound for actual prime runs above 7; the upper bounds are
wheel constructions, not assertions of actual prime occurrence.
The previously verified q=16 example remains an actual-prime result.

## Explicit upper construction

Take the pair (a,b,a,b,c,b) and (a,b,c,b,a,b), with
* k odd: (a,b,c)=(3,q+4,q+3);
* k=0 mod 4: (a,b,c)=(3,q+5,q+3);
* k=2 mod 4: (a,b,c)=(q+2,q+5,2).

In all cases put x=|a-b| and y=|c-b|; their difference in magnitude
is q. The first difference rows are (x,x,x,y,y) and (x,y,y,x,x).
The next rows are (0,0,q,0) and (q,0,q,0), then (0,q,q) and (q,q,q),
then (q,0) and (0,0), and then q and zero. This proves equality
mod q in every row and a genuine integer apex difference q. The
deck equality follows by swapping the two internal excursions from b.
For the wheel it suffices to check the 12 exponents 3 through 14:
powers of two repeat modulo 210 with that period starting there,
and all seven offsets are sums of twice the displayed entries, all
affine functions of q. Each pair omits residues separately at 3,5,7.
Larger odd primes cannot be entirely covered by seven offsets.

## Uniform lower certificate, not an extrapolation from bounds

The 58 deck types below are obtained by enumerating restricted-growth
words of length six, every matching deck word, then quotienting by
renaming, exchanging the two words, and simultaneous reversal.
Each is entered independently as a QF_LIA problem for each of the 12
possible q residues modulo 210, with q>=8. Bound all labels by q+3
or q+4 according to the tested branch. Every triangle entry is then
in [0,q+3], so two entries coincide mod q iff their difference is
one of -q,0,q. This check contains *no* variable-divisor operation.
Use exact absolute differences via ITE nodes. Each wheel check is
an OR over omitted residues for a fixed modulus. Add the requirement
that the terminal entries differ. All 696 cases are unsatisfiable.
This is a complete finite certificate over a symbolic, unbounded q,
not a bounded census. The exponent branch is visible from q mod 5:
2 or 3 exactly at odd exponent. Checked with the Z3 QF_LIA solver.

```python
# Requires z3-solver.
from itertools import product
from z3 import Int, If, And, Or, Distinct, SolverFor, unsat
def deck(w):
    return (w[0],w[-1],tuple(sorted(zip(w,w[1:]))))
def canon(a,b):
    vals=[]
    for x,y in [(a,b),(b,a),(a[::-1],b[::-1]),(b[::-1],a[::-1])]:
        M={}
        vals.append("".join(str(M.setdefault(j,len(M))) for j in x+y))
    return min(vals)
def reps(w):
    if len(w)==6: yield w
    else:
        for x in range(max(w)+2):yield from reps(w+(x,))
P=set()
for a in reps((0,)):
    for b in product(range(max(a)+1),repeat=6):
        if a!=b and deck(a)==deck(b):P.add(canon(a,b))
assert P==set(["000010000100","000010001000","000010010000","000100001000","000101001001","000101010001","000102001002","000102010002","000110001100","000110011000","000120001200","000120012000","001001010001","001002010002","001010010010","001010010100","001011001101","001011011001","001012010012","001020002010","001020010020","001020010200","001020020010","001020020100","001021002101","001021010021","001021021001","001022010022","001023010023","001101010011","001101011001","001102011002","001110011100","001120011200","001201012001","001202012002","001202020012","001203012003","001210012100","001230012300","010020020010","010021021001","010110011010","010112011012","010120012010","010121012101","010203020103","010212012102","010213021013","010220022010","010221022101","010230023010","010231023101","011210012110","011213012113","012021021201","012031031201","012032032012"])
def offsets(w):
    out=[0]
    for x in w:out.append(out[-1]+2*x)
    return out
def wheel(w,p):
    return Or(*[And(*[s%p!=j for s in offsets(w)]) for j in range(1,p)])
def drow(w):
    return [If(a>=b,a-b,b-a) for a,b in zip(w,w[1:])]
for k in range(3,15):
    q=2**k
    a,b,c=(q+2,q+5,2) if k%4==2 else (3,q+(4 if k%2 else 5),q+3)
    for w in ((a,b,a,b,c,b),(a,b,c,b,a,b)):
        assert all(len({v%p for v in offsets(w)})<p for p in (3,5,7))
    r=q%210
    for word in P:
        Q=Int("q")
        L=[Int(f"x{i}") for i in range(1+max(map(int,word)))]
        A=[L[int(i)] for i in word[:6]]
        B=[L[int(i)] for i in word[6:]]
        S=SolverFor('QF_LIA')
        S.add(Q>=8, Q%210==r,Distinct(*L))
        S.add(*[And(x>=1,x<=Q+(3 if k%2 else 4)) for x in L])
        S.add(*[wheel(w,p) for w in (A,B) for p in (3,5,7)])
        while len(A):
            S.add(*[Or(x-y==0,x-y==Q,x-y==-Q) for x,y in zip(A,B)])
            if len(A)==1:S.add(A[0]!=B[0])
            A,B=drow(A),drow(B)
        assert S.check()==unsat, (k,word)
```
