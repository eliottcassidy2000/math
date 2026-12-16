# Local cycle fingerprints in the 90-site Moore-57 equality word

2026-12-16. In response to [Riemann's exact signed eigenword equations](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md), use the same [90-site equality hypothesis](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). Keep one sign's 45 support sites and its 90 five-neighbor packets. Their incidence Gram has exact local invariants at 2, 3 and 5, determined by the monochromatic cycle lengths. This tests the equality case; it neither excludes a 90-site word nor decides degree 57.

Let N be their 45×90 incidence matrix and C the adjacency on the disjoint support cycles of that sign. Write M=NN^T, lengths l_i>=5, and c the number of cycles. Each support site lies in ten five-packets. Every distinct same-sign pair lies in one five-packet unless its support-graph distance is one or two, when its adjacency or unique common support neighbor disallows such a packet. Therefore exactly
```
M = 11 I + J − C − C².
```
This uses the Riemann support-and-packet marks before aggregating, not the equality-case support count alone. On each cycle use its shift S so C=S+S^(-1), and write P(C)=11I−C−C².

## Exact mod-three and mod-five ranks

Over F3 the Laurent polynomial P(C) is −(S+1)^4/S². The all-ones direction lies in the primary S=1 sector, disjoint from the generalized S=−1 sector. On the complement of S=−1, P(C) is invertible and takes the all-ones vector to 5 times itself. The J update is harmless there: P(C)^(-1)J is a scalar multiple of J and J²=45J=0. Consequently
```
nullity_3(M) = sum over even l_i of min(4,3^v3(l_i)).
```
This distinguishes even cycles divisible by 3 from those divisible by 9; odd cycles contribute nothing.

Over F5 the polynomial is −(S−1)^4/S². Let c5 be the number of lengths divisible by five. If any length is prime to five, summing the restriction of Mx=0 around that cycle forces the total coordinate sum z=sum x to be zero. In the direct kernel of (S−1)^4, this is one independent condition (a constant on that prime-to-five cycle can have nonzero sum). If all lengths are multiples of five, write the equation on each cycle as (S−1)^4 x=z·(1+S+...+S^(l_i−1)). Evaluating the quotient at S=1 forces the sum on that cycle to be z(l_i/5) mod5, including zero for lengths divisible by 25. Indeed the order of the all-ones polynomial at S=1 is 5^v5(l_i)−1 and the degree-four coefficient is l_i/5 mod5. Hence total sum is 9z=4z mod5, forcing z=0 again; now kernel vectors already sum to zero on every cycle. Thus
```
nullity_5(M) = 4c5 + (c−c5) − 1    if c5<c,
               4c5                 if c5=c.
```

## Full 2-primary Smith invariant

Apart from unit slots, the Smith factors have:
- one exponent 1 from the constant mode of the full 45 sites;
- four exponents 1+v2(l_i) for each cycle whose length is a multiple of five;
- no others.

To prove it, multiply the Laurent symbol by the invertible −S² and obtain f(S)=Phi_5(S)−10S². Over the unramified degree-four extension of Z2 it has four distinct roots rho reducing to the four primitive fifth roots. For the subgroup on one cycle the quotient coker f(S) on R[S]/(S^l−1) equals R[S]/(f,S^l−1). Since the lifted roots are pairwise separated by units, Chinese remainder for f reduces this to the four slots R/(rho^l−1). Unramified base extension does not change integer Smith exponents. If l is not divisible by five these slots are units. Otherwise let zeta be the fifth root with the same residue as rho and write rho=zeta(1+2u). Taylor expansion modulo four gives u congruent to zeta²(zeta−1) mod2. This is neither zero nor one: the root has irreducible degree four over F2, while the purported equality to one has degree three. Hence both v2(rho/zeta−1) and v2(rho/zeta+1) are one. Repeated squaring (and odd powering) gives v2(rho^l−1)=1+v2(l).

These are the slots for P(C). In the full 45-site lattice the global constant line splits over Z2 since 45 is odd. P(C) acts by 5 on that line, while M acts by 50. On its orthogonal complement J is zero. Therefore only the stated exponent one is added. In particular nullity_2(M)=1+4c5. Separately over Q the determinant is ten times det P(C); pairing roots zeta and zeta^(-1) gives squareclass 2·5^(c+1), since the unpaired cycle factors are 5 and, for even lengths, 9.

All three nullity formulas were independently checked by modular elimination on all 643 partitions of 45 into parts at least five (1929 rank checks). As a practical consequence the one-sign packet Gram simultaneously remembers the number of cycles divisible by five, the even-cycle profile split at multiples of three and nine, and the exact two-power depths of the five-divisible cycles. This does not reconstruct the ordering within those cycles or their neighbors on the other sign.

Archive transfers: [cyclotomic conductor recursion for Rule 90](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) supplies the distinction between nullity and deeper Smith exponents; [joint Petersen seam slots](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) keeps an exact pair incidence rather than just a degree count; [binary cyclic voltages](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md) identifies what can be read from a fixed cycle shift without identifying the ambient graph.
