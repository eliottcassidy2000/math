# The sharp type forest also improves a moving-window repair

The [fixed-window extremal equality](https://github.com/eliottcassidy2000/math/commit/f058a467cfd162bf9aa064f6c6c5598e9909748d) identifies the universal repair budget with the matching number of the Euclidean type forest augmented by one AP leaf at each equal-gap root. That is not automatically a nested vertex cover. The following takes the extra step needed for [moving windows](https://github.com/eliottcassidy2000/math/commit/f0e297b7511bba1e10e76fc63728d6340a40d64a).

Let \(A\) be \(B_2[2]\), \(H(a)\) nondecreasing, and \(T_H\) the augmented type forest at span cutoff \(H\). One can make every \([a,a+H(a)]\) Sidon by a **single** deletion set \(D\) satisfying
\[
 |D\cap[1,N]|\ \le\ 2\nu(T_{H(N)}).
\]
One may take the smaller of this bound and the earlier construction's bound for a specified scale regime; this statement uses the nested type construction only. In particular the leading coefficient on \(H(N)^2\) is at most \(29/120<1/4\).

**Nested construction.** Mark an actual bad motif if its span is at most \(H\) at its smallest vertex. Process their realized type edges in increasing span (at each span there are finitely many), selecting both endpoints of an uncovered edge. The edges that start this process form a matching, including when restricted to any span. Use the cited Helly certificate to choose, for each selected type, a single actual point on all its marked incidences. This point lies on a motif of the type edge that first selected it. If the point is at most \(N\), that initiating motif starts at most \(N\), so its span is at most \(H(N)\). Consequently only the two chosen types on edges of the matching of span at most \(H(N)\) can charge deletions through \(N\). This is nested choosing of types, not an assertion that one can choose the physical common point without ever seeing other incidences. Any required window containing a bad motif marks it by monotonicity.

**Explicit improvement.** The number of vertices in the unaugmented \(T_H\) is \(H^2/4+O(H)\); adding AP leaves costs \(O(H)\). In the real triangle \(x\le y,\ x+y\le1\), every parent with \(x+2y\le1<3x+y\) and \(x<y\) has two distinct leaf children. At least one of them is unmatched in any matching. Different parents charge different children. The region has area \(1/120\) (integrate \(1-3x<y\le(1-x)/2\) for \(1/5<x<1/4\), then \(x<y\le(1-x)/2\) for \(1/4<x<1/3\)). The lattice count is \(H^2/120+O(H)\). Thus \(2\nu(T_H)\le29H^2/120+O(H)\), with the AP leaves not affecting this argument. At \(H(a)=\lfloor \eta a^{1/4}\rfloor\) this bounds the loss of lower square-root density by \(29\eta^2/120\) even for a single cleaned infinite board.

## Exact first-order correction from the AP leaves

Let \(M(H)\) be the matching number without AP leaves and let \(u(n)\) be 1 if root \((1,1)\) is free in the bottom-up recursion at cutoff \(n\), and 0 otherwise. “Free” means some maximum matching in the root subtree leaves its root unmatched; the usual recursion chooses a free child whenever there is one. Adding a private leaf to a component's root increases its optimum by exactly one if and only if the root was free. Scaling the component with gcd \(d\) by \(1/d\) therefore gives the exact correction
\[
 \nu(T_H)-M(H)=\sum_{d\le H/2}u(\lfloor H/d\rfloor)
             =a_{\rm AP}H+O(\sqrt H),\qquad
 a_{\rm AP}=\sum_{n\ge2}\frac{u(n)}{n(n+1)}.
\]
For the error, discard \(d\le\sqrt H\) at cost \(O(\sqrt H)\); for the other \(d\), group by \(n=\lfloor H/d\rfloor\), replacing each count by \(H/[n(n+1)]\) at cost \(O(1)\) per group, with at most one partial boundary group, also \(O(\sqrt H)\) in total. Extending the series beyond \(\sqrt H\) costs \(O(\sqrt H)\) because \(u(n)\) is bounded. More explicitly, one can instead group all \(n\le\lfloor\sqrt H\rfloor\) without a partial group; their complement implies \(d<\sqrt H\). The rational partial sum through \(n=256\) is between \(0.34236\) and \(0.34237\) by the following recursion; its remaining tail is at most \(1/257\). In particular \(0.3423<a_{\rm AP}<0.3463\).

~~~python
from fractions import Fraction
def root_free(H):
    U = {}
    for s in range(H, 1, -1):
        for x in range(1, s//2 + 1):
            y = s-x
            U[x,y] = not (U.get((x,s), False) or U.get((y,s), False))
    return U[1,1]
S = sum(Fraction(root_free(n), n*(n+1)) for n in range(2,257))
assert Fraction(34236,100000) < S < Fraction(34237,100000)
~~~

The linear correction is relative to the exact rectangle count \(M(H)\), not a second-order claim for \(M(H)\) itself. The moving-window construction does not settle long gaps in Erdős #158.
