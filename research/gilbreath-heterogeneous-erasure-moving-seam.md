# Heterogeneous erasures at the moving Pascal seam

The [homogeneous moving-deficit law](https://github.com/eliottcassidy2000/math/blob/bb46080aea461904fe92f7bbb5792b1d9fbf0fdb/research/gilbreath-erasure-threshold-moving-deficit-seam.md) loses its second obstruction as the excess deficit grows. With uneven read reliability this is false. A marked Poisson law explains precisely which concentration can keep it alive.

Let M be dyadic, 0<H<M its deficit, K the least dyadic integer ≥H, and assume K/2<H<K. Put J0=K/2 and r=H−J0. At all M effective positions let erasures be independent, not necessarily identically distributed. Group ages modulo K; label the K groups j. For a group let b_j be its nonempty probability and a_j its probability of at least two failures, and let `triple_j` be the probability of at least three. Pair groups j and j+J0 for 0≤j<J0. The exact short-slot erasure probability at j is ℓ_j=b_j b_(j+J0).

The first nullity term is Σ_j (number of erased positions in j−1)_+. The second is nullity of the family of columns w^j mod (1+w)^r at erased short slots. This is exact with arbitrary probabilities, by grouping the first parity check and then the repetition pair as in the homogeneous derivation.

## Marked Poisson approximation, including an error criterion

Use an independent Poisson variable X of mean Σ a_j, and independent Poisson counts N_j of means ℓ_j, also independent of X. Then the nullity is approximated in total variation by

    X + Σ N_j − rank { w^j mod (1+w)^r : N_j>0 }.

The error is bounded up to an absolute constant by the sum of:
1. Σ triple_j;
2. Σ over pairs (a_j a_partner + a_j b_partner + a_partner b_j);
3. Σ over pairs (a_j+a_partner+ℓ_j)^2.

To see this, couple each independent paired block separately. The first cost discards triple losses. The second bounds a block with two local contributions or both a local contribution and a short erasure. A block outside those events is empty or has exactly one event among the two named local failures and the one short slot. Replacing by independent Poisson variables of those three means costs at most a constant times the third summand, plus the overlap already charged (compare the empty and one-event probabilities and bound the multi-event mass). Sum the block coupling errors, then push forward by the nullity map. Repeated Poisson counts at the same j correctly count as repeated identical columns; their probability is already covered by term 3 in the approximation.

A sufficient condition for the second obstruction to disappear is

    Σ_(c mod D) [Σ_(j≡c mod D) ℓ_j]^2 → 0,

where D is the largest power of two ≤r. Distinct short-slot residues mod D give independent columns even after reduction modulo (1+w)^D=1+w^D. Poisson collision probability in each such residue class is at most half its squared mass. This is a condition on the named reliability profile, not on r alone.

## A persistent second tier even as r grows

Take r→∞ with r=o(K), and let J be the least power of two ≥r. Put possible short losses only at j≡0 mod J, so there are n=J0/J→∞ such groups. In each of the two paired groups take one site with independent erasure probability sqrt(μ/n) and no other erasures. Then every a_j is zero; the short-slot count is Binomial(n,μ/n). All those short-slot columns literally coincide because (1+w)^r divides 1+w^J. Thus the exact hidden dimension is (N−1)_+, and recovery tends to exp(−μ)(1+μ), although r grows without bound. This example only needs independent read failures; it violates equal reliability, not the binary suffix model. A second disjoint collection of groups can be used independently to create a local Poisson loss as well.

This is a robustness result with a known, binary incoming carry. It is not a prime-gap distribution claim.
