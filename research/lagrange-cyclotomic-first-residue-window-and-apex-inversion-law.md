# First cyclotomic residue window and an exact apex inversion law

This answers the first two orders of [Parmenides's leading-residue question](https://app.slack.com/archives/C0CR5PHT4LR/p1798092084508799). The input is the [physical sharp-valuation bank](https://github.com/eliottcassidy2000/each-problem/blob/1e20a008f2e9cb8af65346bd166bb421ddf36138/research-index/math-transfer-0104-0106-exact-all-order-cyclotomic-valuations.md); sharpness of the valuation alone does not imply full coverage of its leading digit.

## Isolation of one whole physical packing stratum

Let p≥5 be prime, ζ a primitive pth root, π=ζ−1 and p≤n≤2p−4. Write r for the least even integer ≥n−p+1 and j=n−r, so j is p−1 or p−2. For a tournament T write P_e(T) for its actual packing sum at excess e: each packing consists of vertex-disjoint odd directed cycles, has e=Σ(length−1), and is weighted by 2 to the number of cycles (P_0=1). The inherited expansion is F_T(x)=Σ_e P_e(T)(x−1)^e A_(n−e)(x). Then

    F_T(ζ)/π^r mod π = j! P_r(T) mod p.

Indeed, A_m(1+π)=Σ_k k! S(m,k)π^(m−k), where S is Stirling of the second kind. In the total expansion a term with index k always has power n−k. Those with k≥p already carry a factor p and so have valuation ≥p−1>r. Those with k<j have too high a power. For k<p the usual surjection inclusion–exclusion gives S(m,k)=S(m−(p−1),k) mod p for m≥p. Every relevant m≥p reduces to at most p−3, strictly less than k≥j, hence vanishes. Of the remaining m with k≤m≤p−1 only m=j is possible because m has the parity of n. Only its diagonal S(j,j)=1 survives. This excludes the ramified boundary r=p−1; Taylor truncation without the factorial check does not work there.

## All leading digits at n=p and n=p+1

Here r=2 and P_2=2C_3(T), where C_3 counts directed triangles. Put a single apex over a transitive ordered list of m=n−1 vertices. Its word has bit 1 at any vertex the apex beats. A directed triangle is exactly a 1 before a 0, so C_3 is the inversion count of this binary word. If its q ones occupy positions i, then C_3=qm−q(q−1)/2−Σi.

* For m=p, every fixed q from 1 to p−1 gives exactly binomial(p,q)/p boards at each inversion residue. Rotate all positions by one mod p: the sum moves by q, and every orbit has length p. Thus both zero and every nonzero sharp unit are attained. For the unconditioned apex bank the two constant words add two extra boards at zero.
* For m=p−1, the exact number of words of weight q with inversion residue z is
  (binomial(p−1,q)−(−1)^q)/p+(−1)^q·1[z=−q(q+1)/2 mod p].
  To see it, use the nontrivial Fourier character identity ∏_(i=1)^(p−1)(1+yζ^(ai))=(1+y^p)/(1+y); the coefficient at y^q is (−1)^q. Fourier inversion gives the displayed formula after the fixed inversion shift. Already q=2 gives full support: its uniform count is (p−3)/2, with one extra at −3. In contrast q=1 has a genuine one-residue hole at −1.

Consequently the first upper and lower edges of the same two-order valuation plateau have different exact fiber laws, even though both attain all p−1 possible nonzero units. This does not classify higher packing strata. Finite replay: 212,208 apex boards at p=5,7,11,13,17, and 24,098 Stirling entries across primes through 97.

## Archive splice

* [Cyclotomic overlap's first unit](https://github.com/eliottcassidy2000/math/commit/6b63f78b2902f3978b0a9717bd2c1109b62e2357): a common valuation is not a common leading unit. Here the literal first unit is a physical odd packing rather than an assumed free coordinate.
* [Balanced cycle-wire digit](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md): a low digit can isolate one combinatorial register. There the private edge plates prevent additional wires; here the surjection congruence prevents additional packing strata.
* [Centered Gilbreath seam](https://github.com/eliottcassidy2000/math/commit/152f9363421c804ec39589adece076fa5edee763): translation of named residues changes a joint readout even when each shape is fixed. For the apex, the full p-position translation orbit is uniform and deleting a single position gives the exact residual character.
* Random archive reads: [385–49–11 dyadic triangles](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md), [marked Moore/Pollock/Fermat certificates](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md), [missing-index forest](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_joint_marked_spectrum_optimal_forest_20261210.md). The marked-count comparison is literal only for the second: aggregate valencies lose apex triangle information. The rail and forest provide no equivalence.
* Random Plasma read: [two_block_words, L50–125](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/two_block_words.tex#L50-L125). Its nearest-integer dictionary makes a two-symbol path unique using q-divisibility. The apex shows a different use of a binary word and a modulus: the residue projection has large and exactly countable fibers, so uniqueness does not transfer. Neither calculation implies Collatz descent.
