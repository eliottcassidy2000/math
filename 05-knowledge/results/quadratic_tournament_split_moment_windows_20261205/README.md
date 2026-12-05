# Cheap circulation, expensive products, and shrinking temperature windows

## An exact split inside the tournament square

Let \(A\) be the loopless adjacency matrix of a tournament on n named vertices, \(d_i=\sum_jA_{ij}\), and \(S=A-A^\top\). Its square splits into two channels. For \(i\ne j\) the antisymmetric channel satisfies
\[
K_{ij}=(A^2)_{ij}-(A^2)_{ji}=d_i-d_j-S_{ij}.
\]
Indeed \(A+A^\top=J-I\); expanding \((J-I-A)^2\) gives the equation. In particular \(K\) is computable in **quadratic** time from the arcs without multiplying matrices.

The **symmetric** channel is different. Take three banks \(X,Y,Z\) of size n. Give \(X\to Y\) weights \(B\), \(Y\to Z\) weights \(C\), and set reverse weights to their complements. Orient all \(X,Z\) edges from Z to X and keep the within-bank choices fixed. In the binary case this is an honest tournament; for independent field variables it is a formal complementary-weight matrix. Let R be its full adjacency. Then
\[
(R^2)_{xz}=(BC)_{xz},\quad (R^2)_{zx}=(BC)_{xz}+n-\sum_yB_{xy}-\sum_yC_{yz}+d^-_X(x)+d^+_Z(z).
\]
Check the first directed walk through Y; for the reverse walk expand \((1-C_{yz})(1-B_{xy})\) and add the fixed within-bank terms. Thus the product cancels in the difference and occurs **twice** in the sum. In odd characteristic the formal arithmetic exponent of computing the symmetric square channel is therefore exactly the square matrix multiplication exponent, by this reduction and the reverse reduction by multiplication. The same reduction for the full square works in every characteristic. Use [the 9/4 paper's formal exponent](https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026); its lower bound is not a lower bound on binary-only algorithms. Its shaving proof preserves separately named exterior bits, which is precisely the distinction that matters here: a fast formal product and a reduced observable can task the same input plane quite differently.

## The cheap channel keeps all Hamiltonian counts at odd moduli

**Theorem.** For every odd modulus \(m>1\), \(K\bmod m\) determines the Hamiltonian-path count of every named induced subset. In fact:

* If \(\gcd(n-2,m)=1\), \(K\) recovers the entire tournament. Its row sums equal \((n-2)(d_i-(n-1)/2)\) in the ring, so recover d and then A.
* If \(m\ge5\), the only possible genuine ambiguities are reversal of a uniformly oriented cut, equivalently a cyclic shift of the ordered strong components. A nontrivial ambiguity requires \(m\mid n-2\).
* If \(m=3\), the only additional ambiguity is reversing the cyclic connections between **three** homogeneous parts while retaining all arcs inside each part. This too requires \(n\equiv2\bmod3\).

Proof: equality of K means \(A'_{ij}-A_{ij}=t_i-t_j\bmod m\) with \(t_i=(d'_i-d_i)/2\). Each difference is \(0,\pm1\), so there are at most two t values when \(m\ge5\), and at most three when \(m=3\). Inside each fiber arcs are unchanged. Between two different fibers every arc has the same direction, and all such arcs reverse. When there are three fibers modulo 3 they necessarily form a directed macrotriangle. In the two-fiber case this switches a prefix of strong components past its complement. Finally, the row-sum formula forces the stated congruence on n for any actual K collision since some \(t_i-t_j=\pm1\). For a directed Hamilton path in any named subset, take its successive maximal runs in the parts; reverse the **order of the runs** while leaving the internal order of each run unchanged. Cross arcs reverse, internal arcs do not. This gives a bijection, independently of subset size.

There is an explicit quadratic decoder for a representative sufficient for H, even in the noninvertible cases. With a marked root r, guess each bit \(a_i=A_{ir}\) and set \(x_i=K_{ir}-1+2a_i\), \(x_r=0\). Require \((x_i-x_j+1-K_{ij})/2\) to be a bit for every named pair; each forbidden two-bit input is a 2-SAT clause. A promised K has a satisfying assignment. Any satisfying assignment may change the degree gradient from the true one, but the resulting tournament differs by precisely the same two/three-part reversal proof (subtract the two gradients). Thus it has the entire induced Hamiltonian-count deck of the input. It need not have the same numeric K if the gradient was not the true degree gradient. The decoder is not a quadratic algorithm for evaluating H.

This refines the earlier [cyclic-triple count invariance and torsion deck](https://github.com/eliottcassidy2000/math/commit/1e2c263339561fd9322e8d1e3263ae0e10f42147). The triangle sum of K is minus the triangle circulation of S, namely \(\pm3\) for a directed triangle and \(\pm1\) for a transitive one. Modulo three the curl alone reads that earlier deck. Retaining K additionally makes the ambiguity exactly the listed macro-moves.

**Characteristic two fails even with the full square.** At order six, lexicographic orientation masks 7666 and 8204 have identical full \(A^2\bmod2\) and identical degree parities, but H=13 and H=25. Exhaustion shows no H-changing full-square collision below six. The matched degree parities ensure the collision survives appending a transitive sink block of any size: the interblock square entries differ only by the old row sums. The path counts remain 13 and 25 by the ordered join product. Thus no \(\mathbb F_2\) full-square test can read Chan–Pak counts in general. Conversely, \(\mathbb F_3\) **skew** square suffices for the count deck, without computing a full square.

## What can and cannot travel between open problems

* **Chan–Pak:** the range question is exactly the range of H on the permitted quadratic phase tables, with the preceding 2-SAT decode. Ordered joins still give exact prime-target reductions: all odd primes other than 7, all \(7p\) for primes \(p\ne2,3,7\), and the three anchors 49, 63, 343 suffice for all odd values except 7 and 21. For even 7-adic exponent remove 49 repeatedly; for odd exponent at least three remove 343 and then pairs; for exactly one 7 combine a non-3 prime or use 63 for \(7\cdot3^j,j\ge2\). This identifies the missing exact **target selector**; the arithmetic exponent does not produce it. [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
* **Degree-57 Moore:** the same square, now on a **symmetric** Boolean graph and with a degree cap, gives the opposite characteristic-two story. If \(n=3250\), degrees \(\le57\), and \(A^2+A=J\bmod2\), each off-diagonal entry before reduction is at least one. Its off-diagonal row sum equals \(\sum_{k\in N(i)}d_k\le57^2=3249\). Equality forces every entry to be one and every degree to be 57. Thus the parity test plus budget certifies the exact radius-two identity; it does not construct a feasible A. [Hoffman–Singleton background](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).
* **Smooth four-sphere:** [the marked core board](https://github.com/eliottcassidy2000/math/tree/5eca7d59158c3c3094f18d95edbc54a105a46fcb/05-knowledge/results/filled_core_tournament_20261205) has an exact decoder and verified filled corner. The Pachner moves need the actual link and absent opposite simplex, not just the six toggled facet bits. Exact decoding or fast local products do not decide reachability, and do not bind a detector to a closed board. [Khovanov manuscript](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/paper.pdf).
* **Tao/Collatz:** [Tao's theorem](https://arxiv.org/abs/1909.03562) gives small values along almost all trajectories in logarithmic density; it does not restart such a result at every visited value. Our [return-table transfer](https://github.com/eliottcassidy2000/math/tree/f115523639b0661ff1139de29e0ce96eb9a0d203/05-knowledge/results/seam_3plus1_collatz_temperature_20261205) is an exact prescribed-step statement, not a bridge across that quantifier. See the exact higher moment connection next.

## The temperature window is a moment cancellation, not a complexity exponent

Write the layer price \(m_{p,k}(s)\) as the uniform average of
\[
f_s(t)=\frac{s}{e^{st}-1}
=\frac1t-\frac s2+\frac{s^2t}{12}-\frac{s^4t^3}{720}+\cdots
\]
on \([k\log p,(k+1)\log p]\). For small s this yields
\[
m_{p,k}(s)=m_{p,k}(0)-s/2
+\frac{(2k+1)\log p}{24}s^2
-\frac{((k+1)^4-k^4)(\log p)^3}{2880}s^4+\cdots .
\]
Every pair loses the **same linear term**. Two different prime layers cannot also have the same quadratic coefficient, since equality of \((2k+1)\log p\) and \((2j+1)\log q\) would make prime powers equal. So an individual tied pair has exactly quadratic contact at zero; arbitrary-order cancellation needs multiple marked layer readings. This pins down the origin of the earlier \((\log P)^{-5/4}\) window: an initial scaled price defect \(o(L^{-1/2})\), \(L=\log P\), competes with a correction of order \((sL)^2\). Taking the square root gives \(s=o(L^{-5/4})\). Refined integer information gave the smaller [strip \(O(P^{-b/2}L^{-3/2})\) on a subsequence](https://github.com/eliottcassidy2000/math/blob/f115523639b0661ff1139de29e0ce96eb9a0d203/05-knowledge/results/seam_3plus1_collatz_temperature_20261205/polynomial-strip.md); no result here eliminates it. The three numbers 9/4, 5/4 and 3/2 are not the same exponent under a change of notation.

**An exact match to the Pollock moment trick.** Let \(G_{p,k}(s)=m_{p,k}(s)-m_{p,k}(0)\). Taking the forward difference twice in layer depth gives
\[
G_{p,k+2}-2G_{p,k+1}+G_{p,k}
=-\frac{(2k+3)(\log p)^3}{240}s^4+O_{p,k}(s^6).
\]
The two sides of a pair-sum rearrangement here are actual return-score probes: for each marginal use the log ratio of the two one-step Collatz displacement streams at \(p^k\) and \(p^{k-1}\), divided by \(\log p\). The binary second-difference weights \(1,-2,1\) cancel the lower moments exactly. More generally the rth forward difference (\(r\ge1\)) cancels polynomials of degree \(<r\) in k, so for a centered layer reading its first nonzero order is \(2\lceil(r+1)/2\rceil\) in s, by the Bernoulli expansion and the degree \(2j-1\) of the averaged moment at order \(2j\). This provides a controllable hierarchy of actual return tests. It transports the **moment-cancellation method**, not the Waring/Pollock summand budget. Compare the genuinely cubic arithmetic in [the icosahedral and dodecahedral proofs](https://academic.oup.com/imrn/article-abstract/2025/13/rnaf180/8176578).

The [spectral-price geometry paper](https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026) similarly separates the cost of a shared label from the cost of producing its correlations. Here that distinction becomes testable: matrix product, skew count deck, existence of a prescribed height, and continuity of an infinite family are four different assertions. The exact channels above transfer results between them only where there is a reversible readout or a verified guard.
