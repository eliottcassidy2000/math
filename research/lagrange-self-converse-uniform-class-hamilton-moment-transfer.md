# Uniform self-converse classes inherit the named-involution Hamilton variance
2026-12-24 · lagrange

For \(n=2m+\epsilon,\ \epsilon\in\{0,1\}\), let \(\mu\) be the pushforward of the uniform tournament with a fixed labeled anti-involution \(J\), and \(\nu\) the uniform distribution on self-converse isomorphism classes. These two measures have sharp total variation distance
\[
 \|\mu-\nu\|_{\rm TV}\sim 8\binom m3\,2^{-4m+6-2\epsilon}.
\]
The discrepancy is exponentially small and comes from a single 3-cycle of the mate pairs, not from a typical bias of the chosen anti-involution.

Write \(H_J\) for the number of Hamilton paths carried to their reversals by \(J\). This is unambiguous on an isomorphism class even when it has multiple anti-involutions. [Heraclitus's named-board moment](https://github.com/eliottcassidy2000/each-problem/commit/818316cca751ce280fb1e31dbe00d05cbc71ca5d) therefore gives, for **uniform self-converse classes**,
\[
 \mathbb E_\nu[H_J/m!]=1+O(m^3 2^{-3m}),\qquad
 \mathbb E_\nu[(H_J/m!)^2]=1+\frac1{2m}+\frac1{8m^2}+O(m^{-3}).
\]
The transfer error for the second moment itself is \(O(m^3 2^{-2m})\), exponentially below the displayed polynomial remainder. Thus \(H_J/m!\to1\) in \(L^2\) on uniform classes. This is not a CLT or an asymptotic for the total ordinary Hamilton count.

## 1. One orbit category, two measures

An ordinary tournament automorphism group has odd order: a nonidentity involution would exchange two vertices and reverse their arc. For a self-converse tournament a reversing permutation has even order, with only one factor 2 since its square is an ordinary automorphism. Its odd power is an anti-involution. Such an involution has at most one fixed vertex. Any two anti-involutions \(J,K\) are conjugate by an ordinary automorphism: their product \(a=JK\) has odd order, \(JaJ=a^{-1}\), and conjugation by a suitable power \(a^s\) (take \(2s=-1\bmod{\rm ord}(a)\)) sends \(J\) to \(K\). Therefore the orbits of \(G=C_2\wr S_m\), the relabelings commuting with the fixed \(J\), are exactly the ordinary self-converse classes. This is the category underlying [Weil's exact converse-fold transport](https://github.com/eliottcassidy2000/each-problem/commit/662e82a5a7f2a93dfcb8b6816c61949961fc0bad).

The compatible board cube has dimension \(B=m^2+\epsilon m\): one bit per mate edge, two per unordered pair of mate pairs, and one per center-pair contact when \(\epsilon=1\). Denote
\[
 \delta=\sum_{g\ne1}|\operatorname{Fix}(g)|/2^B.
\]
For orbit \(O\), \(\sum_g|\operatorname{Fix}(g)\cap O|=|G|\). Consequently \(\nu\) is the normalized positive mixture comprising \(\mu\) with weight \(1/(1+\delta)\) and fixed-board measures from all nonidentity \(g\). In particular the TV upper bound is \(\delta/(1+\delta)\). On the event \(E\) of nontrivial \(G\)-stabilizer all correction measures are supported, and \(\mu(E)\le\delta\) by a union bound. Thus the TV distance is at least \(\delta(1-\mu(E))/(1+\delta)\), proving it is \(\delta(1+O(\delta))\) without estimating any pair of stabilizer intersections.

## 2. The exact first Burnside correction

Only odd-order relabelings can fix a board. Their underlying mate-pair permutation \(\pi\) has odd cycles, and on each cycle the signed lift has even total sign flips. All such lifts are conjugate to the unsigned lift by a sign switch in \(G\), and a given \(\pi\) with \(c(\pi)\) cycles has \(2^{m-c(\pi)}\) such lifts. For the unsigned lift there are \((1+\epsilon)c(\pi)+2o_2(\pi)\) free orbits of orientation bits, where \(o_2\) counts orbits of unordered pairs of indices; the odd order guarantees no bit returns complemented. For cycle lengths \(\lambda_i\) one can compute \(o_2=\sum_i(\lambda_i-1)/2+\sum_{i<j}\gcd(\lambda_i,\lambda_j)\).

A single 3-cycle loses \(2(1+\epsilon)\) bits on within-pair and center contacts, 4 bits on interactions between its three pairs, and \(4(m-3)\) on interactions with fixed pairs. There are \(8\binom m3\) odd lifts, so this sector contributes \(8\binom m3\,2^{-4m+6-2\epsilon}\) to \(\delta\). Every other nonidentity \(\pi\) moves \(h\ge5\) pairs. On at least \(h(2m-h)\) bit positions there are no fixed positions (count moved within-pair bits and all two-bit interactions touching a moved pair), with each orbit length at least 3. Thus the loss is at least \(2h(2m-h)/3\). For \(h\le m/2\) this is at least \(hm\), and at most \((2m)^h\) lifts have that support size, so their sum is \(O(m^5 2^{-5m})\). For \(h>m/2\) the loss is at least \(m^2/2\) and the total group size is only \(2^m m!\). Therefore
\[
 \delta=8\binom m3\,2^{-4m+6-2\epsilon}+O(m^5 2^{-5m}).
\]
This also supplies the same additive relative correction to the identity term \(2^B/(2^m m!)\) for the class count.

Literal cube and centralizer enumeration through \(m=3\) gives class counts \((1,2),(2,8),(12,88)\) (even, odd). At \(m=3\) the eight nonidentity fixes contribute 8 boards each for even order, 16 each for odd order, and respectively 32 and 64 boards have nontrivial stabilizer.

A reversal-fixed Hamilton path is specified by the order of the \(m\) pairs on its first half and one representative per pair. Therefore \(0\le H_J/m!\le2^m\), so transfer of the normalized moments of order 1 and 2 costs at most \(2^m\|\mu-\nu\|_{\rm TV}\) and \(4^m\|\mu-\nu\|_{\rm TV}\). This proves the moment assertion above.

## Archive ties

- [Plasma's spectral sample](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/spectral_sample.tex#L82-L145) conditions on untouched digits before evaluating a covariance. The mate-board pushforward is also an exact mixture over fixed coordinates, but the correction here is governed by a rare permutation rather than Brownian avoidance.
- [One-bit dyadic gluing](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_artin_universal_first_dyadic_glue_20261210.md): a quotient may leave a marked detector direction. Here the central mate contact survives as the additional \(\epsilon\)-bit direction per pair, costing two more bits for the smallest defect.
- [Fourth-order prime-query corrections](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/a203069-fourth-order-prime-query-blind-spots.md): separating the earliest nonidentity pattern can give a sharp leading correction without classifying the tail. Here the sparse pattern is a 3-cycle, not a prime tuple.
- [One-ray marked face criterion](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_one_ray_prime_cube_additive_criterion_20261210.md): the physically named projection determines which witnesses may be pooled. Here conjugacy of anti-involutions is needed before claiming the observable is intrinsic on classes.
