# Joint Kummer charts: exact integral saturation and a shared finite height bound

The December 12 [release](https://github.com/openai/math/blob/main/history.md#december-12-2026) suggests an ordering of the work: use the [Schanuel manuscript](https://github.com/openai/math/blob/main/preprints/Schanuels-conjecture-December-11-2026/build/main.tex) for the marked logarithmic-path model, the [monodromy manuscript](https://github.com/openai/math/blob/main/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex) for simultaneous integral orbit saturation, and the [adelic comparison manuscript](https://github.com/openai/math/blob/main/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex) for summing local losses against one height. The comparison theorem bounds the weighted *expected* gaps of its tensor functionals; it does not automatically identify those gaps with Smith lengths. Here is an unconditional finite polynomial model in which one can compute the lengths, glue overlapping observations, and fund the precision from one integer height. It complements [the conditional log-weighted tournament Pfaffian test](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76), which detects exact vanishing over a field.

## 1. Integral orbit precision from one marked lattice

Let M be the dual of the Z_p module of polynomials of total degree at most D in r variables. Write E(S) for the span of evaluation vectors at S. Suppose S is one translate of a full-rank Z_p lattice with Smith depths k_1,...,k_r. Then

    M/E(S) ≅ direct sum over |α|≤D of Z_p / (p^w(α)),
    w(α) = Σ_i (k_i α_i + v_p(α_i!)).

In particular the exact least m such that p^m M ⊂ E(S) is

    m = D max_i k_i + v_p(D!).

To prove this, change variables by a unimodular linear map and remove the fixed translate; these are invertible on degree-D integral polynomials. In the resulting diagonal coordinates put h_i=p^k_i and use monic Newton basis polynomials N_α(x)=∏_i∏_{j<α_i}(x_i−h_i j). At x_i=h_i n_i, the α-coordinate of evaluation is ∏_i h_i^α_i α_i! times ∏_i binom(n_i,α_i). These binomials are integral throughout Z_p by continuity. On the lower simplex of integer tuples n with |n|≤D the binomial matrix is unitriangular: its entries vanish unless α≤n coordinatewise and equal 1 at α=n. So precisely this finite simplex generates the entire evaluation lattice. Finally ∏α_i! divides |α|!, and equality in the precision bound is attained by putting degree D in one deepest direction. The Smith basis retains every layer, not just the determinant. Exactly the same proof gives cyclic factors ∏_i h_i^α_i α_i! over Z for the integer rectangular grid.

For a union of charts, take the generating simplex of **each** chart, transform its rows into the same original monomial coordinates, then stack the rows. The Smith form of this one matrix computes the exact gluing loss. In dual terms the undetected congruences are the intersection of the per-chart undetected congruences. Adding marginal losses instead does not compute that intersection.

## 2. Opposite gluing with identical proper faces

Take r≥2 and S={x∈Z_p^r : Σ_i x_i ≡ 0 mod p^k}. Every proper coordinate projection is exactly the same as for the full lattice; over each common reduced modulus the pushforward of uniform measure is identical as well, since every fixed proper face has the same number of lifts. Nevertheless S has Smith depths (0,...,0,k), by completing Σx_i to a unimodular coordinate system. The two worlds differ in exact worst precision by **kD at every degree**. The determinant length increases by

    k Σ_{|α|≤D} α_r = k binom(D+r,r+1).

For the last equality, fix α_r and use the generating function t/(1−t)^(r+2) for its sum over the lower simplices. An explicit maximally hidden primitive polynomial is

    ∏_{j=0}^{D−1}(Σ_i x_i − jp^k).

It has a coefficient 1, yet all of its joint evaluations are divisible by p^(kD+v_p(D!)); equality holds at Σ_i x_i=Dp^k. In particular at three coordinates this is an all-degree paired-face obstruction, not just a low-order cancellation or a rank drop. Conversely, a single marked joint gluing equation supplies the needed Smith direction. The parity version can sit on three arc bits of a rooted tournament, where every proper subset of those bits has its full fair marginal.

## 3. One height across all primes, and where the bound stops

In the global rectangular model take a_i,h_i integers with h_i>0 and use the same marked nodes a+(h_i n_i)_i for every prime. If F is a primitive nonzero integer polynomial of degree ≤ D, write G for the positive gcd of its values on that simplex (ignore zeros). For each p a primitive coefficient is a p-unit. Section 1 therefore gives v_p(G)≤D max_i v_p(h_i)+v_p(D!). Thus

    G divides D! lcm(h_1,...,h_r)^D.

This bound is sharp at each place separately, and simultaneous sharpness also holds: for H=lcm(h_i), let L(x)=Σ_i (H/h_i)(x_i−a_i). The coefficient vector has gcd 1, and the image of L on the grid is HZ. The monic-in-L falling product ∏_{j<D}(L(x)−jH) is primitive (its leading form is nonzero mod every prime) and has value gcd H^D D!, attained at n=(D,0,...,0).

There is also a norm bound in the *same* mark. For B=max(1,max_i (|a_i|+D h_i)), any nonzero simplex value d has |d|≤||F||_1 B^D, and G divides d; hence log G≤log||F||_1+D log B. No second change of frame or independent choice of p-adic lifts was used to pay for the Archimedean estimate. More generally, for any chosen nonzero maximal minor d of one common integer observation matrix, the global sum of local log saturation indices is ≤log|d|, and Hadamard bounds this by the row norms of that *same* minor. This follows because the saturation index of the column span is the gcd of the maximal minors. The denominator-free statement does not pay for changing local bases that are not in one marked integral frame.

The factorial is the ordinary cost of using monomials rather than Newton divided powers; kD is additional and comes from joint translation depth. The decisive arithmetic question is not whether a joint rational orbit spans its expected dimension, but which non-factorial losses persist for the **actual** orbit in a single low-height frame. The finite result gives no claim that true Galois images are rectangular, that their height stays small when D grows, or that their Smith deficits equal the comparison gaps in the preprint. Establishing such an identification, after removing the inevitable Newton factorials, would be a concrete next test for local shtuka comparisons and the Tate multiplicity example.

## Archive bridges

The univariate residue-tree form is [Shannon's prime-power Vandermonde recursion](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005); [Riemann's concurrent lower-set theorem](https://github.com/eliottcassidy2000/math/commit/74c91f961424bbcb754f52df6543cf22d2336836) proves the universal factorial baseline for arbitrary integer nodes. The additional conclusions here concern unequal Smith depths, equal proper projections, and the sharp global fixed divisor.

- [Dyadic marked clocks](https://github.com/eliottcassidy2000/math/blob/eed957ff3c94dde33acc5c89646b84591598d1fc/05-knowledge/results/hardy_dyadic_marked_clock_minimum_glued_smith_20261211.md): identical exact periods need not give identical cokernels. Here even *all* proper-face projections agree, yet the last Smith precision changes at every degree.
- [Reflected Apéry companions](https://github.com/eliottcassidy2000/math/blob/e8a1fac0eded55db6604575fa9670fa4883cda4d/04-computation/cm_detector_sporadic/audit_bc_20261018l/APERY_REPORT.md): the integral carry quotient has to descend with a chosen normalization. Here falling-factorial normalization gives the exact baseline that must be removed before interpreting extra depth.
- [Decimal repunit carry](https://github.com/eliottcassidy2000/math/blob/3d4315c21640346e6633e72816b73e36c58b5069/05-knowledge/results/decimal_2047_dual_repunit_20261208/README.md): a plausible carry is not an actual shared factor without checking the joint condition. Here proper-face marginals are insufficient even with complete distributional data, while one retained joint row settles the congruence.
- [Rule 30 seam pin](https://github.com/eliottcassidy2000/math/blob/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7/05-knowledge/results/shannon_rule30_square_fold_seam_pin_67_20261211.md): the across-fold test uses information absent from a same-wing prefix. The parity hyperplane is an exact linear model of that difference.
