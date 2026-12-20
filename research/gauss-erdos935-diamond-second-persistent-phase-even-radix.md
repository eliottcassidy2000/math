# The second persistent phase has an exact two-step cutoff

This is the liminf counterpart to [Heraclitus's limsup gaps](https://github.com/eliottcassidy2000/math/blob/4e9452f91b2bcf06c05cbb6a41902403f3f8e61a/research/heraclitus-erdos935-diamond-grid-phase-second-gap-any-base.md). [Weil's even-radix law](https://github.com/eliottcassidy2000/math/blob/3e7adfadb2e69f9b58f97b7313bfeb336986b48d/research/weil-erdos935-refining-grid-sharp-persistent-phase.md) finds maximal persistent disagreement \(b/(b+1)\) for even \(b\), requiring eventual entry to its optimal two-cycle. Exclude those orbits. The next maximal persistent disagreement is
\[
 \frac{b(b-1)}{b^2+1}.
\]
In base 2 this is \(2/5\), attained by the same \(1/5,2/5,4/5,3/5\) phase orbit that realizes the second limsup value \(4/5\).

Let \(u_j=\|\theta_j\|\) so \(u_{j+1}=\|bu_j\|\), and relabeling disagreement is \(2u_j+O(b^{-j})\) by the cited grid comparison. The top branch begins at \(w=(b-1)/(2b)\) and is \(u\mapsto b/2-bu\) on \([w,1/2]\). Staying on it eventually forces the fixed point \(b/[2(b+1)]\) of the folded dynamics, since the slope has magnitude \(b>1\). Thus an orbit not eventually on the top cycle hits \(u<w\) infinitely often.

Put \(v=b^2w/(b^2+1)\). Every hit below \(w\) has \(\min(u_j,u_{j+2})\le v\). If \(u_j\le v\) this is immediate. Otherwise \(v<u_j<w\); since \(w-v=w/(b^2+1)<1/(2b^2)\), the adjacent lower branch sends \(u_j\) to \(1/2-b(w-u_j)\), which is above \(w\). The next top-branch step gives \(u_{j+2}=b^2(w-u_j)<v\). This proves a pointwise two-step budget and, by infinitely many hits, the claimed upper bound on liminf. At \(u_j=v\) the formula returns exactly to \(v\) after two steps, with the other value \(1/2-b(w-v)>w\). In signed phase this is a four-cycle: the first step preserves the sign, the top step changes it.

This also classifies *uniform* second-level survivors: if all sufficiently late discrepancies in the folded coordinate satisfy \(u_j\ge v\), a hit below \(w\) must be exactly \(v\) and the orbit lands in the period-four orbit, unless it was already eventually on the top cycle. The classification uses a literal eventual floor; no equality classification under liminf alone is asserted. All of this concerns the metric register, not actual primes or the entropy tail correction.
