# Disjoint forbidden pairs cost Θ(J log J) shared prefix gaps

The [exact short-prefix maximum of ten](https://github.com/eliottcassidy2000/math/blob/95bcf99acfa38a6896192ac139ff7eeb956df3c5/research/gilbreath-no-background-exact-ten-disjoint-forbidden-pairs.md) allows only the two original blocks. The [loop-padded universality construction](https://github.com/eliottcassidy2000/math/blob/c78a4b56a1b1799ca666a905d05133e29e37ab09/research/gilbreath-admissibility-complex-universal-without-background-branches.md) allows a longer shared stem and no parallel backgrounds. Between these, the asymptotic cost is sharp:

**Theorem.** To realize exactly J pairwise disjoint forbidden pairs, and no other minimal forbidden subsets, the optimal number P of physical gaps in the single common width-eight prefix is Θ(J log J). The upper bound uses only full optional blocks after the identical unscaled initial 210-gap stem. The lower bound holds even if optional masks can be full or alternating. More generally the same order holds for J disjoint forbidden groups of any fixed bounded sizes at least two. This is synthetic wheel admissibility, not consecutive-prime occurrence.

For full optional blocks there is an extra improvement: **at every prime p≥19, at most three of the disjoint forbidden pairs can be witnessed on the same wheel**, no matter how long the prefix is. The pure transversal count would allow four. This improves the asymptotic lower constant on P from 1/4 to 1/3 (natural logarithms).

## Private holes of maximal choices and the prime budget

Assign each forbidden pair any one wheel that witnesses its failure. If a wheel witnesses d such pairs, choose one endpoint from each pair. Every such transversal must stay admissible, so choose one absent residue for each. Two different transversals cannot use the same absent residue: their union contains a forbidden pair witnessed at this prime. Fixing an endpoint X that a transversal does not choose leaves 2^(d−1) distinct absent residues. All must be visited by X, since adding it completes its forbidden pair. A block has at most eight new addresses, so 2^(d−1)≤8 and d≤4.

For a group of size r, replace a transversal by the choice of one vertex to omit from that group. The same product argument gives at most four witnessed groups per prime when all group sizes are at least two. This is the [general private-hole product bound](https://github.com/eliottcassidy2000/math/blob/a193b8f67dfdccb51d6cc3b7fa9f1b9caabe5f25/research/gilbreath-transversal-private-hole-product-bound.md).

A pair with the common stem has at most P+17 distinct addresses, so no prime larger than P+17 can witness the pair. Thus J≤4·π(P+17). The [prime number theorem](https://numdam.org/articles/10.24033/bsmf.545/) gives P≥(1/4−o(1))J log J. For groups of size at most h use P+1+8h in place of P+17; fixed h gives the same asymptotic. This argument counts relevant primes per *small forbidden set*, not the much larger cutoff for the union of all branches.

Conversely choose J distinct primes all greater than 17+8h, with the largest O_h(J log J). The loop construction spends at most p−1 background slots per wheel, and reuses the same slots **across** wheels. Thus the single common prefix needs no more than 16+16(max p−1) gaps. This proves the matching order. It would be incorrect to sum the individual background sizes across the J primes.

## Why four full pairs cannot saturate the witness bound

Suppose p≥19 and four disjoint pairs are witnessed there. The sixteen transversals require sixteen distinct absent residues. Each endpoint X must cover the eight witnesses from the transversals omitting X. Because X has at most eight new addresses, its entire new address set is exactly those eight witnesses. Thus **every pair partitions the same sixteen named residues**.

Subtract the common end seam. A full branch of mark a has address set a·{1,…,8}; at saturation a is nonzero, and the two sets of any pair are disjoint. For each pair (a,b), the sum of the sixteen residues is 36(a+b), and the sum of their squares is 204(a²+b²), both computed in F_p. Neither coefficient vanishes for p≥19. All four pairs therefore have the same a+b and a²+b². The field has odd characteristic, so they have the same product and are the same unordered pair of residues. But two physically different pairs with the same unordered residue marks make a forbidden cross-pair: take the residue-a branch from the first pair and the residue-b branch from the second. This contradicts the exact disjoint-pair complex.

Hence only finitely many small primes can contribute four full pairs, and J≤3·π(P+17)+O(1). The bound becomes P≥(1/3−o(1))J log J. No assertion is made about whether three pairs can be realized on a positive fraction of large primes or whether the new coefficient is optimal across long stems.
