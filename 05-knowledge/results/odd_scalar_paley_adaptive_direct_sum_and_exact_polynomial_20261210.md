# Sharp adaptive and polynomial probe counts in the odd scalar tower

December 10, 2026. Write \(r_p\) for the [Paley resolving number](odd_scalar_paley_resolving_exact_query_complexity_20261210.md) of the three-label character comparison on \(\mathbb F_p\) for odd primes. Write \(a_p\) for its *adaptive* decision-tree depth. In the same single-weight exact Fourier model at \(Q=p^J\):
- The adaptive affine cost is **\(J a_p\)**, for all \(J\ge1\).
- The predetermined ordinary polynomial cost is **\(p^{J-2}r_p\)** for \(J\ge4\), attained at degree at most \(2p-1\).

## Direct sum for adaptive affine queries

For a set \(S\) of possible single digits, let \(a(S)=0\) at \(|S|\le1\). Otherwise \(a(S)=1+\min_b\max\{a(S\cap\{\chi(z-b)=1\}),a(S\cap\{\chi(z-b)=-1\})\}\); the zero branch contains at most one candidate. Uninformative queries are omitted. Then \(a_p=a(\mathbb F_p)\). To achieve \(Ja_p\), use the optimal single-digit tree after zooming into each low prefix by querying at the conductor that reads exactly the next digit.

For the lower bound maintain all extensions of a known low prefix \(c\bmod p^i\), with the next digit in \(S\). A query restricted to \(w=c+p^iz\) is affine in \(z\). Strip the common power of \(p\) from its two coefficients. If the slope is then nonunit, the constant coefficient is a unit, leaving the whole class unchanged; a probe entirely killed mod \(Q\) is likewise uninformative. If the slope is a unit, the adversary never enters its single zero digit. For either nonzero-character subset, every higher digit is unrestricted, whether or not the conductor has odd exponent and actually reads the sign. The adversary retains whichever sign subset gives the larger remaining depth; if the sign is not observed this is still a valid candidate subset. Thus \(a(S)\) falls by at most one each query. Whenever the digit becomes determined, the remaining suffix is still unrestricted, so the potential \((J-i-1)a_p+a(S)\) cannot fall faster than one. Its starting value is \(Ja_p\). Exact finite decision trees give \(a_p=1,2,2,3,3,4,4,4,4,4,5\) at \(p=3,5,7,11,13,17,19,23,29,31,37\). Each hits the alphabet lower bound \(p\le 2^{a_p+1}-1\) in this finite range; this is not asserted for all \(p\).

## Tagging the companion rows

The previous counting lower bound \(p^{J-2}r_p\) is unchanged. Write a weight as \(w=r+ph+p^{J-1}z\), \(0\le r<p\), \(0\le h<p^{J-2}\), \(0\le z<p\). For each group \(h'\) and each anchor \(b\) of a minimum Paley resolving set, use
\[
 P_{h',b}(w)=g_{h'}(w)\prod_{s=0}^{p-1}(w-s-ph'-p^{J-1}b).
\]
Take a nonsquare unit \(\nu\bmod p\). Choose \(g_{h'}\) by interpolation over \(\mathbb F_p\), lifted to integer coefficients of degree at most \(p-1\), taking value \(\nu\) when its input residue equals the highest base-\(p\) digit of \(h'\), and 1 otherwise. The tag is a unit everywhere, so it changes no conductor.

The unique group with conductor at most \(p\) is \(h'=h\). Among the companion groups choose, in advance within the printed list, one \(h'\) for each possible highest digit, with the same bottom \(J-4\) digits as \(h\) and a different next digit. Then \(v_p(h-h')=J-4\). At any such \(h'\) the probe argument has conductor \(p^3\) and numerator unit
\[
 p^{-(J-3)}P_{h',b}(w)\equiv
 -g_{h'}(r)\,(h-h')/p^{J-4}\pmod p .
\]
Indeed the factor with \(s=r\) gives the indicated valuation and unit; the product of the other factors mod \(p\) is the derivative of \(X^p-X\), namely \(-1\). The fixed unit of the Gauss coefficient and the numeric multiplier in this display are known. The remaining character flips at the one companion whose highest digit equals \(r\), reading the low digit with no extra query. Finally the target group's \(r_p\) coefficients recover \(z\) after correcting for the now known unit \(g_h(r)\). Thus the same predetermined rows give both the low and high labels, at distinct conductors and without extra probes. Exact phase replay separates all labels at \((p,J)=(3,4),(3,5),(5,4),(7,4)\).

For comparison, at \((p,J)=(3,3)\) the optimum is four. A three-row solution would require each row to cover three terminal blocks, one per initial residue, with the rows' block sets disjoint. On each assigned row's nine labels, both other rows have even conductor exponent two and hence a single value. The assigned row has only three possible outputs at conductor 1 or 3, so cannot distinguish the nine. The preceding construction with an extra conductor-three affine read gives four.
