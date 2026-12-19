# A missing prime after any verified prefix has an exact Pascal wake

Extend [Shannon's anchor-2,3 construction](https://github.com/eliottcassidy2000/math/blob/5c8947d9d6538cd7cdbb3084c526d8e7ecc118d7/research/shannon-gilbreath-one-broken-adjacency-unbounded-apex.md) from two initial primes to an arbitrary *genuine initial segment*. This also determines which depths can see an arbitrarily large skipped jump, even when the other depths still have large apices.

## Statement

Fix a genuine prime prefix p_0=2,p_1=3,…,p_(m-1), with m≥2, a length L≥1 and a height H≥1. In any reduced residue class, there are arbitrarily far-out consecutive-prime blocks q_0,…,q_L in that class such that the spliced tape

    p_0,…,p_(m-1),q_0,…,q_L

retains all its old left apices through depth m−1, but every new apex at depths d=m,…,m+L is greater than H. Its only missing adjacency is p_(m-1) to q_0. These are all actual prime labels. The one missing *adjacency* can skip many individual primes.

Moreover the tail gaps can be fixed across infinitely many occurrences of the block. Writing G=q_0−p_(m-1), the apex at depth d then equals

    G · [binom(d−1,m−1) odd] + B_d

for all sufficiently large G in that family. The B_d are fixed real integers (in fact integer signed corrections), not merely bounded functions of G. This holds simultaneously over the whole finite extension. The unbounded-sensitivity depths are exactly the depths whose binary expansion of d−1 contains the one-bits of m−1. If 2^s>m−1, the mask is periodic mod 2^s and has density 2^(-popcount(m−1)) on that clock. For prefix length 2^s it sees G only once per 2^s rows. For m=2 it reduces to Shannon's alternating mask.

## Proof

Take first differences of the spliced prime tape. These are the old fixed prefix gaps, then G at address k=m−1, then the new tail gaps. Fix a left-apex depth d. For d=m the newest entry in its input cone of length d is G. The tape with only G at this position gives G at the apex; the Lipschitz estimate below bounds the deviation by a fixed constant.

For d>m write t=d−1 and let X be the newest tail gap at address t. Remove all other entries except the two spikes at k and t. Assume G>X. The single-G ancestor cells are exactly 0 or G, because the absolute difference of two such values acts as XOR. Along the leftmost path from X, the other parent is always such a single-G cell. Each fold acts either by identity on X∈[0,G] or by the reflection X↦G−X. Over the t folds the parity of reflections is binom(t,k) mod 2: this is the difference of the output of the linear binary stencil with input G (viewed as a single bit at k) and without it, following the unique rightmost-input path. Equivalently successive other parents have coefficients binom(j,k−(t−j−1)), j=0,…,t−1, whose sum is binom(t,k). The resulting exact reference apex is X for a zero bit, G−X for a one bit.

For a general input gap tape the influence of the discrepancy at address i on its depth-t apex is bounded by binom(t,i) times that discrepancy. This follows by expanding ||a−b|−|c−d||≤|a−c|+|b−d| backwards along the ancestor cone. Let A be the maximum old prefix gap. Arrange that successive new gaps grow by a factor ≥R−1, with R−1≥16(m+L), and that the first new gap exceeds max(4H, 8·2^(m+L)A, 8). Then inside the depth-t cone the old terms cost ≤2^t A < X/8. Earlier tail entries cost at most

    X[(1+1/(R−1))^t−1] < X/8.

The actual apex is consequently within X/4 of its two-spike value, which is >H at every zero-bit depth and ultimately >H at every one-bit depth. Earlier depths do not depend on the splice at all.

The required fixed tail comes from [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples): use sufficiently many shifts a+MQR^i in the prescribed reduced class a mod M, with the scale Q divisible by every small prime through the tuple size. This is an admissible tuple, its shifts are prime to M, and the theorem selects a fixed ordered L+1 subset which occurs as consecutive primes infinitely often. Their successive positive gaps grow by ≥R−1 regardless of the selected indices. Choose Q large to pay the first-gap threshold. Thus X at each row is fixed and G tends to infinity.

Finally the apex for each finite cone is a continuous piecewise-affine function of G with finitely many breakpoints (it is obtained by a finite composition of differences and absolute values). It is eventually affine, with slope 0 or 1 from the bounded-distance comparison to the reference. This proves both the slope mask and the constant intercept claim.

## What the certificate must see

A proof that scans a fixed genuine prefix and verifies all but one later adjacency can still be made to accept arbitrarily many anchored failures, even with every label prime. A check that merely looks for an unbounded signal from the missing relation may also miss most depths, because the exact mask is governed by Lucas/Pascal parity, not by the size of the skipped jump. The true prime sequence has no such jump. The [sharp geometric root-sum threshold](https://github.com/eliottcassidy2000/math/commit/f5d1c40308bd93b0ad3136d6e53f16229aa458aa), which keeps selected signed interior comparisons, and the [marked Pascal rib support](https://github.com/eliottcassidy2000/math/blob/0a6b40a1c7bbc51b9b858aa84c7f7b299a4cc095/research/weil_gilbreath_pascal_rib_pareto_by_top_support_degree_20261214.md), which keeps the boundary address, explain why these are separate marks. This extension is not a counterexample to Gilbreath and does not cover omission of just one prime.
