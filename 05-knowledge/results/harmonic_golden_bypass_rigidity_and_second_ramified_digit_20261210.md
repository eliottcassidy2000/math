# Golden bypass extremizers and the second ramified digit

The [rational extremal chain](https://github.com/eliottcassidy2000/math/commit/fff1e15f5abbc43cf1584bf6c7549fd938c0f178) is rigid at seven nonsign binary blocks. The golden comparison in [the signed budget](https://github.com/eliottcassidy2000/math/commit/835e9fb243fccbdcfcc4bf18cecc88bf967242d1) is not rigid before marking a sign pair, but becomes rigid at maximum length after the mark. There is an exact prime-square readout of the jump that explains what reduced transport at 5 misses.

Let \(R=\mathbb Z[\phi,1/2]\), \(\phi=(1+\sqrt5)/2\). The unit-difference hypotheses are as in the preceding notes. Normalize binary gains individually to \(\{1,a\}\) by dividing by the gain of smaller absolute value in the positive real embedding. This makes \(|a|>1\) well-defined for non-sign blocks. Retain \(e=1/b\) for the induced reciprocal bypass.

## Unsigned normal forms

The maximum number of nonsign binary blocks is three. The twelve normalized extremizers, up to reordering, are exactly the rows below. Set \(A=\phi^2,\ B=2/\phi,\ C=-2\phi\).

| Ratios | Allowed reciprocal bypass \(e\) |
|---|---|
| AAA | \(\phi^{-3},-\phi^{-3}\) |
| AAB | \(\phi^{-1},\phi^{-2}/2\) |
| ABB | \(1/2\) |
| BBB | \(1/2,\phi^3/4\) |
| AAC | \(\phi^{-2}/2,-\phi^{-3}\) |
| ACC | \(\phi^{-2}/2\) |
| CCC | \(1/2,-\phi^{-3}/4\) |

In particular no maximal solution mixes \(B\) and \(C\), which are Galois conjugate, although both appear separately. Only the two AAA solutions extend to include sign pairs. Unlike the rational saturation mechanism, requiring sign does not lower the maximum number of nonsign binaries; it removes ten of the twelve normalized witnesses. Allowing a sign pair makes the two remaining reciprocal bypasses equivalent, since the sign-pair can be renormalized using either of its gains.

Proof of the enumeration: use [Slilaty, Thm. 4.1](https://combinatorialpress.com/jcmcc-articles/volume-124/the-p-smooth-and-p-golden-partial-fields/) for the complete set \(E=\{x\in R^\times:1-x\in R^\times\}\) of 27 elements. The code below uses exact algebraic comparisons, not rounded \(\phi\)-values. Sorting ratios removes block permutations while the condition \(|a|>1\) removes the choice of binary anchor. At each step the set of all possible normalized products is extended; it must stay in \(E\) because future choices can all be 1. Conversely each resulting record is a genuine unit-difference solution. The [signed four-point proof](https://github.com/eliottcassidy2000/math/commit/835e9fb243fccbdcfcc4bf18cecc88bf967242d1) gives sign extension exactly for the two AAA solutions.

~~~python
from sage.all import AA, QuadraticField

K = QuadraticField(5, 's', embedding=AA(5).sqrt())
phi = (1+K.gen())/2
E, todo = set(), [K(2),phi,2*phi**2,phi**3,phi**6]
while todo:
    x = todo.pop()
    if x not in E:
        E.add(x)
        todo.extend([1-x, 1/x])
assert len(E) == 27
ratios = sorted((a for a in E if abs(AA(a)) > 1), key=AA)
A,B,C = phi**2,2/phi,-2*phi
def seq(*X):
    return tuple(sorted(X,key=AA))
target = {
    seq(A,A,A): {phi**-3,-phi**-3},
    seq(A,A,B): {phi**-1,phi**-2/2},
    seq(A,B,B): {K(1)/2},
    seq(B,B,B): {K(1)/2,phi**3/4},
    seq(A,A,C): {phi**-2/2,-phi**-3},
    seq(A,C,C): {phi**-2/2},
    seq(C,C,C): {K(1)/2,-phi**-3/4},
}
def visit(P, lo, X):
    if len(X) == 3:
        actual.setdefault(X,set()).add(e)
    assert len(X) < 4
    for j in range(lo,len(ratios)):
        a = ratios[j]
        Q = P | {a*x for x in P}
        if Q <= E:
            visit(Q,j,X+(a,))
actual = {}
for e in E:
    visit({e},0,())
assert actual == target
~~~

## The first nontrivial bit over 5

With a sign block, each nonsign ratio can be anchored as either \(\phi^2\) or \(\phi^6\), by the preceding four-point budget. Let \(\lambda=\sqrt5=2\phi-1\). Both ratios look exactly like the sign ratio \(-1\) modulo \(\lambda\), since
\[
1+\phi^2=\lambda\phi,\qquad
1+\phi^6=2\lambda\phi^3.
\]
Both have valuation of \(a+1\) exactly one at the ramified prime, in particular neither looks like a sign ratio modulo \(\lambda^2=(5)\). The residual mark \(m(a)=(1+a)/\lambda\bmod\lambda\) is \(0,3,4\) for the actual sign ratio, an atomic golden step, and a triple jump, respectively. Reanchoring inverts \(a\), which negates the mark, so the unordered nonzero classes \(\{\pm 2\}\) and \(\{\pm1\}\) still distinguish the two kinds.

Precisely, use the normalized return \(-a\), which is 1 modulo \(\lambda\) for all three options. Modulo \(\lambda^2\), the first coefficient in \(1-\lambda m\) adds under product. The triple jump has mark \(3\cdot3=4\bmod5\), matching its exact endpoint identity \(\phi^6=(\phi^2)^3\). Endpoint data alone still cannot distinguish the compressed jump from three atomic steps; the ordered prefix marks \(0,3,1,4\) do. Thus the mod-5 chart distinguishes sign from apparent sign and the path chart distinguishes a long edge from its factorization. These are two distinct losses, with separate small readouts.
