# Exact symmetry divisibility with prescribed odd-cycle defect

December 10, 2026. Combine [Euler's Sylow construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796946851750429) with the [weighted degree-only bound](shannon_chan_pak_weighted_square_fixed_divisor_20261210.md). This distinguishes what group action forces from what may hold accidentally in the port polynomial.

Let \(R(T)\) be the maximum of \(\sum_C(|C|-1)\) over vertex-disjoint collections of nontrivial directed odd cycles, divided by two. Equivalently it is the degree \(r\) of the monic \(F\) in \(P_k=k^{n-2r}F(k^2)\). Fix \(n\ge1\), \(0\le r\le\lfloor(n-1)/2\rfloor\), and an odd prime \(p\). The exact symmetry maximum is
\[
 \max_{|T|=n,\ R(T)=r} v_p(|\mathrm{Aut}(T)|)
 =\min\!\left(v_p(n!),\,\left\lfloor\frac{2r}{p-1}\right\rfloor\right).
 \tag{1}
\]
It is a lower bound on the largest common port divisibility exponent in the same class, since any automorphism group acts freely on ordered path covers: fixing each ordered list fixes every vertex.

### Why the defect spends p-symmetry

For any odd-prime subgroup \(G\) of the automorphism group, each of its orbits has size a power of \(p\), and its induced tournament is vertex-transitive. Strong components of a tournament are linearly ordered, so a transitive orbit of size at least three is strong and has a Hamilton cycle by [Camion's theorem](https://academic.oup.com/plms/article/109/3/733/2277480). These are odd cycles, one per nonsingleton orbit, and can be packed simultaneously. If \(B\) is the number of orbits, this gives \(n-B\le2r\), where singletons contribute zero. The action embeds into the product of the symmetric groups on its orbits, so \(v_p(|G|)\le (n-B)/(p-1)\) by Legendre's formula for powers of \(p\). The ambient symmetric group imposes the other cap.

### Realize either cap

Let \(B_0\) be the base-\(p\) digit sum of \(n\), and put \(s=n-2r\). Start with the standard Sylow bank: take \(B_0\) blocks corresponding to the base-\(p\) digit expansion, and within each use the iterated \(p\)-cycle wreath action. If \(B_0<s\), split one block into its \(p\) top-level children repeatedly until the number \(B\) of blocks first reaches \(s\). Each split loses one factor \(p\) and adds \(p-1\) blocks. A split always exists while \(B<s\le n\). Otherwise leave the original bank untouched. The resulting \(p\)-valuation is
\[
 v_p(n!)-\max(0,\lceil(s-B_0)/(p-1)\rceil),
\]
which is the right side of (1) by \(v_p(n!)=(n-B_0)/(p-1)\).

Each block has odd size. Use a recursive lexicographic product of directed cyclic \(p\)-tournaments to orient it invariantly. Combine exactly \(B-s+1\) of these blocks, an odd number since \(B\equiv s\pmod2\), into one strongly connected odd component: when there is more than one, put a directed cyclic tournament on their quotient. Keep all other blocks as individual components, and order the resulting \(s\) components transitively. This does not break the retained group action. Each component is odd and has a spanning odd cycle or is a singleton. Its maximum contribution is exactly its size minus one, because packing two or more cycles cannot do better than using one cycle through all vertices. No cycle crosses a strong component, so the total defect is exactly \(n-s=2r\). This proves equality in (1).

### Equality ranges and one accidental strong maximum

When \(s=1\) or \(2\), the digit sum has the same parity as \(s\) and is at least \(s\). The construction therefore reaches \(v_p(n!)\) prime by prime with that prescribed defect, matching the degree-only bound. The same symmetry and polynomial bounds coincide for every \(s\) when \(r\le2\), by the first three positions of the square factorial merge. For larger \(r,s\) they need not agree: for example at \(n=10,r=3,p=3\) the symmetry cap is 3, while the polynomial cap is 4. This example compares bounds only, not the existence of an accidental literal value there.

There **is** an accidental full maximum among strong tournaments in Euler's smallest two-orbit case \(n=6,p=3\). Use outgoing bitmasks \([32,9,3,5,15,30]\), or lexicographic pair mask 80 (one bits point from the smaller vertex to the larger). It is strong, has five directed triangles, and has \(H=27\). Hence \(r=2\) and \(F(X)=X^2+10X+16=(X+2)(X+8)\). If \(3\) divides \(k\), the factor \(k^2\) supplies 9; otherwise both factors of \(F(k^2)\) supply 3. Moreover \(P_2=288\) has valuation exactly 2. This reaches \(v_3(6!)=2\) even though the strong board cannot carry the full Sylow, whose two vertex orbits would have uniform arcs between them. A labeled census found 960 strong six-vertex masks hitting this exponent; the displayed witness suffices for existence. This does not settle analogous strong two-orbit orders in general.
