# The high-modulus Chowla strip excludes balanced roots

## Result (conditional implication, not a Chowla estimate)

In the [Euler two-factor GRH criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/d8b4c9a6205147b32d07a945d1a483298a3fe554), the maximum modulus exponent stays 37/38, but the remaining roots near that modulus are necessarily *imbalanced*. Write q_0=gcd(q,r), q_2=gcd(q,r+2), m=min(q_0,q_2), M=max(q_0,q_2). For any fixed positive slack eta it suffices, under Dirichlet GRH, to ask for shifted Liouville cancellation only on odd q, roots r with:
```
q ≤ X^(37/38+eta),          M ≤ X^(1/2+eta),
q^14 m^5 ≤ X^(16+eta),       q^6 m^15 ≤ X^(13+eta).
```
Use sufficiently small eta; it may instead be chosen to fit any previously chosen level θ>37/38. With [Hadamard's named-root moment](https://github.com/eliottcassidy2000/math/commit/af1935a7a8427da12ba0196a4ded5bfb84a13006), it is enough that the sum of absolute maximal prefix errors on these eligible roots is O(X/log^(2+sigma) X) for some sigma>0. No estimates are needed for the deleted roots. This combines *support* and *log-budget* improvements.

Without slack, in coordinates (b,c)=(log_X q,log_X m) the upper bound on c is the smaller of b/2, 13/15−2b/5, and 16/5−14b/5. The diagonal first breaks at b=26/27; the two sloping faces meet at b=35/36; at b=37/38 the two named factors must be near X^(9/19) and X^(1/2), in either orientation. More precisely, the larger-to-smaller ratio at the top has exponent 1/38, up to the specified slack. Thus the *highest* range of the remaining problem is not a comparable-factor problem.

## Transfer of the inverse bounds

Use the dyadic divisor box with P=AB and L=max(A,B). For P≥X, the [paired inverse estimates](https://github.com/eliottcassidy2000/math/commit/bf5335fb501df21b391aaf0c509b6c3f52558be3) cost, up to arbitrarily small fixed power slack:
```
Bettin–Chandee:  X^(3/20)P^(7/10)L^(1/4) + P^(7/8)L^(1/8);
Dong–Robles–Zeindler: X^(1/8)P^(3/8)L^(15/16).
```
The source gives hard prefix uniformity. A box with the first Bettin–Chandee term at most X^(1−δ) automatically saves in the second term. Indeed writing P=X^p,L=X^l, 14p+5l<17, while l≥p/2, gives p<34/33 and 7p+l<(21p+17)/5<8 with a fixed margin. The Dong–Robles–Zeindler saving region obeys the required numerator bound from that same source: the first two sizes force P≤X^(28/27) and P/X≤L^(1/14), within the allowed 1/10 with slack. Boxes with P<X are already removed by the GRH thin-shore and initial product cutoff.

On an octave the complement coordinates u=n/a,v=(n+2)/b obey P≈X²/(uv), L≈X/min(u,v). The first Bettin–Chandee scale is X^(9/5)/(uv)^(7/10)min(u,v)^(1/4), and the Dong–Robles–Zeindler scale is X^(29/16)/(uv)^(3/8)min(u,v)^(15/16). Their power-saving regions are exactly the complements of the last two eligible inequalities, up to the slack. Delete entire qualifying dyadic boxes. The continuous main-term contribution on those boxes is already negligible: the largest-variable Möbius summation used in the Euler criterion works per box with uniform hard product cuts and arbitrary log savings, so summing O(log² X) boxes costs nothing substantive.

Apply the original named squarefree-gate expansion after box deletion. Its two square-divisor tags are polylogarithmic, and (q_0,q_2)=(u e_0²,v e_2²) exactly. All their changes to the box inequalities fit inside the fixed slack stated above. The old GRH all-aspect product and thin-shore cutoffs still give the first two inequalities. For each fixed u,v and square lift, n/u and (n+2)/v each sweep a factor at most 2 on the octave. They therefore meet only a bounded number of dyadic boxes, regardless of the total number of boxes. Within each box the inverse image in n is an interval, and the hard product restriction only adds an interval endpoint. Consequently restricting to surviving boxes costs a constant number of maximal prefixes per term, not a power of log. Each q,r has at most 2^{#{p:p² divides q}} square-divisor choices. The resulting root-summed bound is precisely Hadamard's weighted sum with S_q restricted; his occupancy and Holder argument only improves upon this restriction. This establishes the implication without assuming cancellation across distinct root labels. Littlewood's [all-root signed mean square](https://github.com/eliottcassidy2000/math/commit/ec0887abdef72058dc8e290e0e176deb8cd48d4f) is a different trade: it sums labels before taking norms. No assertion is made that it automatically controls a subset of labels.

## Extra consequence without GRH, with full unshifted Möbius distribution level

Use [Euler's all-aspect endpoint paired cutoff](https://github.com/eliottcassidy2000/abstract-structures/commit/f97f21520acdf6c7918439789bad11447157267c). An unshifted Möbius level arbitrarily close to one deletes A≤L^α/log^F for every fixed α<1 and yields the product cutoff r_*=28/27 minus fixed slack. The remaining smaller original divisor A is at least X^(r_* α/(1+α)) up to a log factor, since L is at most A^(1/α) times logs. Both named quotient factors, with square tags, are thus at most X^(13/27+eta) for arbitrarily small fixed eta. On this route it suffices to ask for Chowla only on q≤X^(26/27+eta) with both named factors at most X^(13/27+eta); the same bounded-interval and log-cost argument applies. This does not remove the open unshifted distribution-level assumption.

## Lateral archive

[Wythoff index shifts versus outer strips](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) retain which staircase strip moved; here recording q alone would erase the factor imbalance. [Neményi's chart margins](https://github.com/eliottcassidy2000/math/commit/5e4f707b819e82cb270ed143934d8f1a1f33c2e1) change the winning pressure chart at a geometric boundary, just as the two inverse estimates switch at 35/36. [Golay bank thresholds](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c) separate the choice of a test bank from the tolerated ambiguity of the bank; here admissible supports and the permitted aggregate error are similarly separate. These are archive analogies, not additional assumptions.
