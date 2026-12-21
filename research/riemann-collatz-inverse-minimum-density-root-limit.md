# The exponential decay rate of inverse-minimum density exists

The [exponential upper bounds](riemann-collatz-inverse-minimum-densities-exponentially-vanish.md) and [fixed-depth exact census](https://github.com/eliottcassidy2000/math/blob/dfb42f158746c4c2cd87a297efcc7b85ad6fce51/research/erdos-collatz-multidepth-inverse-minimum-reciprocal-density.md) do not alone ensure that D_d^(1/d) converges. There is an elementary block composition proof that it does.

For each residue y mod 3^(d+1) coprime to 3, choose an inverse word with minimum total valuation A, breaking ties by largest affine carry, as in the census. Let T_d(s,t) sum 2^(−A) over these residues with terminal shore s=y mod 3 and chosen start shore t, using shores 1 and 2. Then D_d=1^T T_d 1/6.

**Exact row ratio.** The second row of T_d is twice the first. Pair a terminal residue on shore 2 with its half on shore 1 modulo 3^(d+1). At the half-residue every eligible first reverse valuation is even, and at the original it must be odd. Adding one to that first reverse valuation on the half-residue makes the very same intermediate residue modulo 3^d. This is a bijection between all positive allowed first exponents. It increases the total budget by one and does not alter the tie-breaking carry or the starting shore. Thus write T_d as rows (u_d,v_d) and (2u_d,2v_d); in particular T_d 1 = 2D_d·(1,2)^T.

**Composition gives a lower bound, not an upper bound.** Compose a chosen rank-r inverse word with a chosen rank-s inverse word on its starting residue. For each fixed terminal residue modulo 3^(r+1), the remaining higher ternary digits are in bijection with the possible depth-s chart addresses on the corresponding starting shore: the first chart divides by exactly 3^r and its dyadic multiplier is a unit. The resulting feasible words contribute the product matrix T_r T_s. The globally minimal-budget choices at depth r+s have weights at least as large as these feasible weights (without claiming they select the same shore). Consequently

    D_(r+s) ≥ 1^T T_r T_s 1/6 ≥ 2D_r D_s.

Hence 2D_d is supermultiplicative and Fekete's lemma gives a genuine limit of D_d^(1/d), equal to sup_d (2D_d)^(1/d). This tells us that the exact rate exists, not its exact value. It is bounded strictly below 1 by the low/high-budget proof.

**A constructive lower bound on the limit.** Repeating a fixed chosen chart block of length d gives D_(jd)≥1^T T_d^j 1/6, so the limit is at least (u_d+2v_d)^(1/d). The one-step table gives 13/16. A depth-eight table improves it to **(347015/1048576)^(1/8) = 0.8709005…**. Exact reproduction: run the linked census recursion, retaining the final starting shore t of each chosen word along with (A,E); initialize t=1 and t=2 at depth zero, inherit t from the chosen child, and sum the weights in each shore. At depth eight the first row is (136193,105411)/1048576, checked by exact dyadic accumulation. This lower bound does not contradict exponential decay: it controls how fast the density *cannot* vanish.

The block composition is an arithmetic version of keeping both sides of a cut bank: the transition carries a named ternary shore, so two scalar densities cannot simply be multiplied as though the intermediate labels were independent.
