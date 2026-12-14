# Polynomial-cost admissible mixed strips by robust boxes

[Gauss's exact mixed mod-three/binary envelope](https://github.com/eliottcassidy2000/math/blob/d3ee5ee9aa8b72ffe2c8b2da04bba8ff5ad5246f/research/gilbreath_mixed_mod3_prescribed_binary_tape_sharp_gap_budget_20261214.md) gives the minimum gap word with just its two residue registers and the neighboring comparison signs. It then scales by a primorial to make a finite strip admissible for every prime. We can avoid that exponential scale. The following is unconditional for integer admissibility and conditional for consecutive-prime realization.

Fix n≥3 prescribed label residues a_i (mod M), M=3·2^s, all units, and the orientation of the neighboring-gap comparisons for one feasible mixed strip. Use Gauss's b_i (least positive gap residues) and w_uv (least positive increments along oriented edges). Let D be its exact coordinatewise least gap word, and h_i the greatest number of edges on a directed path ending at gap i. Let B_0=max_i D_i and S_0=sum_i D_i.

## Exact robust boxes

For a positive integer K choose base labels z_i in the prescribed residue classes. Allow corrections z_i+M u_i, 0≤u_i<K, independently at each site. The base gaps are valid for **every** correction iff their positivity lower limits are b_i+M(K−1) and their oriented comparison lower limits are w_uv+2M(K−1). Necessity is sharp: a single gap can lose M(K−1), and its difference from its distinct neighbor can lose 2M(K−1) by choosing the interval endpoints of the three involved labels. These extrema are attainable separately, which is all that the universal quantifier requires. Sufficiency follows from exactly the same bounds. The residues are unchanged.

Hence the coordinatewise minimal robust base gaps D'_i are obtained by replacing b and w by those padded quantities in the same longest-path calculation. They obey
```
 D_i ≤ D'_i ≤ D_i + M(K−1)(1+2h_i).
```
The base word is exact for this robust-box problem, not necessarily the least admissible word. This also works for an acyclic directed comparison graph of distinct gaps, since any distinct pair of oriented gap differences has the same worst two-unit loss under independent label corrections.

## Make all primes admissible with only polynomial displacement

Let W be the product of the primes at most n not dividing M. Because M is invertible modulo W, the set of u for which z_i+M u is coprime to W is a translate of the reduced residues mod W. [Iwaniec's Jacobsthal theorem](https://www.researchgate.net/publication/247044626_On_the_problem_of_Jacobsthal) gives a uniform available block length K≪n²: its bound is O((ω(W) log(2ω(W)))²), and Chebyshev's bound converts this to O(n²) (the W=1 case uses K=1). Thus each label box independently contains a choice coprime to W. The prescribed unit residues handle primes dividing M. All resulting labels avoid zero modulo every prime at most n, and n labels cannot saturate any larger prime. Therefore the resulting finite word is admissible for **all** primes.

The final cap and span are bounded by
```
 cap  ≤ B_0 + 2M(K−1)(1+max_i h_i)
 span ≤ S_0 + M(K−1)(1+Σ_i(1+2h_i)).
```
The last extra unit in span comes from the two endpoints, not n independent extra gaps. In the worst case these are additive O(M n³) and O(M n⁴) bounds, respectively, rather than multiplying by a primorial. On tapes with h=O(log n), including the [stated random-tape model](https://github.com/eliottcassidy2000/abstract-structures/blob/896f33a620da0c9eb3c59242465803be1473b447/cards/marked-ray-escape/gilbreath-mixed-tape-golden-cap-law.md), the polynomial cap overhead improves to O(M n² log n). That does not say such a padded tape is typical of actual primes.

To realize this **same** gap word as consecutive primes under Dickson, set H_i to offsets from its first label and pin the actual starting prime modulo M and W to the first label's residue. At each unselected even offset in the corridor, choose its own fresh odd prime larger than the full span and every modulus prime already used, and pin the starting residue to make this unselected position composite. This never hits a selected offset. The selected forms along the resulting progression are still admissible: at pinned primes they are all units, and every other prime exceeds n. Dickson gives the wanted consecutive run without further scaling of the gaps. It is not an unconditional next-prime argument.

## An arithmetic floor even without a marked tape

Every n-label admissible pattern has span ≫n log n, hence cap ≫log n. Indeed translate the pattern simultaneously modulo all primes ≤n so the n shifted labels avoid zero at each such prime, using the missing class guaranteed by admissibility. In an interval of length S+1 those n labels survive the ordinary one-dimensional upper sieve through z=n^(1/8). At divisor level S^(1/2), the ratio log D/log z is at least a fixed constant since S≥n−1, and the standard [upper linear sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) with unit-density residue remainders gives O(S/log n+sqrt(S)) survivors, uniformly in the translate. If S already exceeds n log n there is nothing to prove; otherwise the error is o(n), giving the bound. Thus a uniformly bounded cap would have been impossible for all admissible tapes even before enforcing their two residue registers.

## Finite witness and checks

For mode c=1 and mod-12 label residues (11,7,1,5,1,1), the unconstrained minimum base labels (11,19,37,65,97,133) fill the mod-5 wheel, hence are not admissible. Here K=2 suffices for W=5. The robust base labels are (11,31,85,173,289,433). Correct only 85 to 97. The resulting gaps (20,66,76,116,144) retain the exact comparisons and both residue registers, and the labels avoid 2,3,5; larger primes cannot be saturated by six labels. In 57,600 additional finite endpoint assignments on sampled length-seven tapes, independent extreme corrections retained all the prescribed comparisons. This tests the robust envelope, not Dickson.

The actual remaining target is to control the price of admissibility at the genuinely short gap scales, and then to connect the resulting arithmetic patterns to the hot fold address. Neither a polynomial cap nor any finite wheel graph proves the all-depth Gilbreath bound.
