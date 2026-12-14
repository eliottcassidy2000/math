# At every precision, dyadic sign certificates need only singletons and pairs

This extends the [mod-32 leading endpoint result](https://github.com/eliottcassidy2000/math/blob/28dfcdc54ce75eb0f4747604882ef991d9b2b7ee/research/gilbreath_mod32_pure_cubic_threshold_and_dyadic_endpoint_compression_20261214.md) to every binary precision, even on a nonflat board. It is a theorem about independent frozen sign reads, not about prime realizability or the cost of parity probes.

Write v for the two-adic valuation, including infinity for 0. If u_1,...,u_k are nonnegative step lengths whose binary 1-blocks are disjoint, and 0≤d_i≤u_i, then
```
v C(sum u_i, sum d_i) ≤ sum_i v C(u_i,d_i).
```
Indeed Legendre gives v C(u,d)=s(d)+s(u-d)-s(u), with s the binary digit sum. This is additive on the u_i and subadditive on both the displacements and their complements. Thus the Lucas argument survives with valuations, not just on odd paths.

For two dyadic gates g<h, let B(g,h) be the signed Pascal bridge on an arbitrary reference board, excluding the endpoint signs and including the fixed signs at intervening gates. Its valuation equals that of the unsigned binomial bridge. Expand each reference sign as 1-2m. The empty chain gives the unsigned term. Every nonempty chain subdivides the layer gap into disjoint binary blocks, so its binomial product has at least the unsigned valuation by the inequality above; its additional factor of two raises it strictly. An impossible displacement is impossible for every chain, so that case gives zero on both sides.

Now center edits at an arbitrary board. For a chronological chain of k gates the exact squarefree coefficient is, up to sign, 2^k times its signed source suffix, signed wall prefix, and product of signed bridges. The endpoints of any such chain of length k≥3 have a two-gate coefficient with the *same* source suffix and wall prefix. Its bridge valuation is at most the sum of the chain bridge valuations by the preceding bridge result. Hence
```
v(coefficient of endpoint pair) ≤ v(coefficient of chain) - (k-2)
```
whenever the chain coefficient is nonzero. This works coordinatewise with multiple readouts and arbitrary integer source values; extra common source factors do not matter. No valuation identity for the prefix from the wall or suffix to the source is needed.

For any modulus 2^m, to certify the reading of a specific frozen board: force the gates with nonzero centered singleton coefficient. Delete them and take the graph of all remaining nonzero centered pair coefficients. The minimum number of named sign reads is the forced count plus the vertex-cover number of that graph. Necessity follows by flipping one gate or taking a two-gate finite difference. Sufficiency follows because any surviving nonzero higher coefficient would leave its endpoint edge uncovered. For the same reason the certificate families (not just their optimum size) are identical to those specified by singletons and pairs. This does not assert that the graph is bipartite at all precisions or that minimum certificates can be found before knowing the board.

The theorem applies to any chronological layer bank in which the successive available gaps are pairwise disjoint bitmasks, including all subbanks of the minimal dyadic layers N-2^r. In contrast, using all layers allows hidden cubic and arbitrarily high interactions. It is the carry obstruction in the gaps, not saturation of a response span or the mere fact that the cone is Pascal-shaped, that distinguishes these cases.

## The residual pair graph is a comparability graph

Let p_g,s_g,b_gh be valuations of prefix, suffix and bridge; take s_g to be the minimum over source masks. A nonforced gate has p_g+s_g≥m−1 at modulus 2^m. A chronological edge g→h satisfies p_g+b_gh+s_h≤m−3. If g→h→k, adding the edge tests and subtracting the finite p_h+s_h gives p_g+b_gh+b_hk+s_k≤m−5. Merging the dyadic bridges gives b_gk≤b_gh+b_hk, hence the graph has the edge g→k. It is a strict partial order. A certificate's unread residual gates form an antichain, and any antichain can be left unread. By Dilworth its maximum size is n−ν, where ν is the maximum matching on left and right copies of the n residual gates with an arc g_left→h_right for each order relation g→h. Thus the answer is the forced count plus ν at every precision. This is a poset matching, not a claim that the pair graph itself is bipartite. For unequal read costs use maximum-weight antichain. A replay checked the exact signed-bridge valuation on 428,800 entries at depths 15,31,63,127. Signs on layers outside the bank are flat throughout the theorem.
