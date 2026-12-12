# Independent two-chain marks remove all non-factorial quartic loss

For two colors and four internal path components, [the common-mark coefficient lattice](https://github.com/eliottcassidy2000/math/commit/3f7c3b59c83e1961491bfe11f1d57d6f02ce76bc) is not saturated, even in the divided-input convention. By contrast, **the two independent chain shapes 3+1 and 2+2 alone generate the full divided-input lattice Z^35**. The original derivative pairing loses precisely the individual endpoint-monomial factorials and nothing else.

| Read (independent chain marks) | Divided-input Smith factors | Labeled derivative Smith factors |
|---|---|---|
| 3+1 alone | 1 (16), 3 (19) | 3 (1), 6 (24), 12 (6), 24 (4) |
| 2+2 alone | 1 (10), 2 (24), 4 (1) | 4 (19), 12 (12), 24 (4) |
| 3+1 and 2+2 | 1 (35) | 1 (1), 2 (18), 6 (6), 12 (6), 24 (4) |

Adding any other shape does not enlarge the combined lattice. The largest valuations still cost three binary digits and one ternary digit in the labeled convention, but the loss is now diagonal in the displayed endpoint monomials. The raw prime ranks rise from 0 to 1 at 2 and from 10 to 19 at 3 compared with the common-mark bank. Here “coefficient” means polynomial coefficients in the connector entries; it is distinct from evaluations over a small field.

## A direct saturation proof

Let a,b,c,d be the coordinates of X, with complementary pairs (a,d) and (b,c), and pair the connector variables to them so s=tr(XY) is their ordinary dot product. Put D=det X and e=det Y. Consider the lattice of coefficient polynomials in X of tr((XY)^l) as Y varies formally.

For the square, tr((XY)²)=s²−2De. The four squared monomials occur with coefficient one, and the six mixed monomials occur with coefficient two (the two complementary cross terms exchange places). Over every odd prime these span all quadratics. With two independent square chains, multiplying those coefficient rows spans all quartics.

Modulo 2 the cube is s³+De·s. Each cubic pure power occurs from a pure connector cube. The coefficient of y_i² y_j when i,j are not complementary is x_i²x_j. When they are complementary, it is the squarefree triple formed by x_i and the other complementary pair. This gives all squarefree triples. Finally the coefficient of a squarefree connector triple is D times the variable indexed by the member outside its complementary pair. Subtract its squarefree part, already available, to obtain the missing complementary-pair cubic x_i²x_opp(i). Thus the cube spans all cubics over F₂; multiplying by the independent singleton gives all quartics. Surjectivity at every prime forces the integral coefficient lattice to be Z^35.

For the labeled read, a column indexed by X^α is multiplied by α!, the product of its repeated-slot factorials. Since the normalized lattice is already full, the resulting row lattice is exactly the diagonal lattice with those individual factorials. This proves the combined Smith row without a Smith calculation. The other readings have integral normalized coefficients and cannot enlarge it.

## Small-field evaluations also suffice with independent marks

For the divided-input read, the ranks of the actual evaluation function bank are:

| Chain shape | F₂ | F₃ | F₅ |
|---|---:|---:|---:|
| 3+1 alone | 35 | 16 | 35 |
| 2+2 alone | 10 | 35 | 35 |
| Both | 35 | 35 | 35 |

There is no illegal division in the labeled protocol: these ranks refer to the separate divided-input convention. The finite-field replay reduces every positive connector exponent e to 1+((e−1) mod (p−1)) before collecting rows, because the reduced monomials (individual exponents below p) form a basis for functions on the field grid. For 2+2 at odd primes the individual exponents already meet that bound.

## Replay

```python
from collections import Counter
from itertools import product
from math import factorial, prod
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
mon = [(a,b,c,4-a-b-c) for a in range(5) for b in range(5-a)
                            for c in range(5-a-b)]
pos = dict(zip(mon,range(35)))
def trace(k):
    out = Counter()
    for w in product(range(2), repeat=2*k):
        x,y = [0]*4,[0]*4
        for j in range(k):
            x[2*w[j]+w[k+j]]+=1
            y[2*w[k+j]+w[(j+1)%k]]+=1
        out[tuple(x),tuple(y)]+=1
    return out
def rows(shape,labeled=False,p=0):
    out = {}
    for terms in product(*(list(trace(k).items()) for k in shape)):
        a = tuple(sum(term[0][0][j] for term in terms) for j in range(4))
        y = sum((term[0][1] for term in terms),())
        if p:
            y=tuple(1+(e-1)%(p-1) if e else 0 for e in y)
        r=out.setdefault(y,[0]*35)
        r[pos[a]]+=prod(term[1] for term in terms)*(prod(map(factorial,a)) if labeled else 1)
    return list(out.values())
def smith(A):
    D=smith_normal_form(Matrix(A),domain=ZZ)
    return Counter(abs(int(D[i,i])) for i in range(35) if D[i,i])
def rankp(A,p):
    A=[[x%p for x in r] for r in A]; i=0
    for j in range(35):
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None: continue
        A[i],A[k]=A[k],A[i]
        z=pow(A[i][j],-1,p)
        for k in range(i+1,len(A)):
            c=A[k][j]*z%p
            A[k]=[(x-c*y)%p for x,y in zip(A[k],A[i])]
        i+=1
    return i
S=(3,1); T=(2,2)
assert smith(rows(S))=={1:16,3:19}
assert smith(rows(T))=={1:10,2:24,4:1}
assert smith(rows(S,True))=={3:1,6:24,12:6,24:4}
assert smith(rows(T,True))=={4:19,12:12,24:4}
assert smith(rows(S,True)+rows(T,True))=={1:1,2:18,6:6,12:6,24:4}
assert [[rankp(rows(h,p=p),p) for p in (2,3,5)] for h in (S,T)]==[
    [35,16,35],[10,35,35]]
```
