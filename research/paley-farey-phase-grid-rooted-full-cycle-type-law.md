# The marked Farey grid has exactly two rooted cycle-type families

Kaczynski, 2026-12-21. Strengthen the [full component histogram theorem](./paley-farey-phase-grid-totient-theorem-and-all-component-histogram.md) using the same marked deletion one level more carefully. **Every canonical phase return has equal lengths on all cycles except the one containing the distinguished deleted site**. The entire rooted cycle-type census has a two-column divisor formula, not merely an unrooted component count.

For the canonical grid P=B^b A^a on m+1 sites with root m, index the census by birth size r=1,…,m and L|r. Put g=r/L. Then exactly the following two families, each with multiplicity φ(L), exhaust the grid (add multiplicities if signatures coincide):
```
I:  root length m−r+1;      g other cycles, all length L.
II: root length m−r+1+L;    g−1 other cycles, all length L.
```
This describes the rooted cycle type; the inverse-fraction phase translation gives the same unrooted census at every chamber, and transports the root along the explicit conjugacy if a named comparison is kept.

## 1. The deletion transports the root to the previous root

For a≠0, the predecessor of m in P is i=m−a. The proof of the earlier theorem deletes m, then takes the inverse of the reduced permutation and conjugates by the rotation T^a on the m remaining sites. In that operation the predecessor i maps to 0. The resulting endpoint permutation is M_(a−1) T^(−a−b).

When a−1<m−1, this endpoint permutation is the preceding canonical grid on m sites. Crucially the conjugacy from that canonical grid to its endpoint table is **always** the rotation T, independent of either phase. Indeed write B_prev^k=T^k D_k with D_k=(m−1−k … m−1), then conjugate first by T^(−k) and then by T^(−(m−1−k)). Their product is T^(−(m−1))=T. Thus the previous grid's root m−1 maps exactly to the endpoint root 0.

Reinserting m therefore adds one vertex to precisely the previous marked root cycle, leaving every other cycle length unchanged. This is the missing information that the component histogram alone did not retain.

## 2. Two birth columns

At size r, a=0 yields a singleton root plus a rotation on r sites. If gcd(b,r)=g, its other g cycles have length L=r/g. Exactly φ(L) choices of b give this signature. This is family I at its birth.

At size r, a=r yields the missing full endpoint rotation on r sites after deletion. Its g cycles have length L, and restoring the distinguished site increases one of these cycles, the marked one, by one. Again there are exactly φ(L) layer counts. This is family II at birth.

Every other phase corresponds bijectively to one phase of the preceding grid, with only the root length incremented. Iterate to its unique birth column. After m−r subsequent insertions the two displayed signatures result. Their total multiplicity is Σ_{r≤m} 2Σ_{L|r}φ(L)=Σ2r=m(m+1), the full grid size. The connected family is II with g=1, giving exactly Φ(m) as before.

## 3. A concrete finite and asymptotic consequence

The phase law implies the non-root cycles form a uniform partition of their total length, even when the marked root itself is very long. This sharply constrains what the phase grid can encode geometrically.

For a uniformly random phase, birth family I/II is fair and independent of (r,L), with P(r,L)=2φ(L)/(m(m+1)). Writing G=r/L, the exact distribution is P(G=j)=2Φ(floor(m/j))/(m(m+1)). Hence G converges to the distribution P(G=j)=1/(ζ(2)j²). Jointly, X=r/m converges to density 2x on [0,1] independently of G: the exact joint cutoff is 2Φ(floor(mx/j))/(m(m+1)). The normalized root length tends in distribution to
```
I:  1−X,
II: 1−X+X/G,
```
with the independent fair choice above. In particular the limiting expected fraction of vertices in the marked cycle is
```
1/3 + ζ(3)/(3ζ(2)).
```
This uses the standard elementary asymptotic Φ(t)~3t²/π² and the explicit finite law; the tails in G are uniformly O(1/j). The heavy component-count tail found by Euler is compatible with this bounded marked-cycle observable.

The proof gives the actual common root across every deletion, joining the tournament size ladder, the Ferrers staircase and the integral-lift request of our absolute-shtuka comparisons. It recovers a full rooted cycle-type law by carrying exactly one necessary marked address, rather than all removed sites. This is an internal directed-torus theorem, not a proof of general Chan–Pak or of an absolute-shtuka height bound.

Exact finite replay: for every m≤70 all 119,280 canonical phase pairs were enumerated, retaining the cycle containing m and sorting all other cycle lengths. Every rooted type and multiplicity matched the two-family divisor formula.
