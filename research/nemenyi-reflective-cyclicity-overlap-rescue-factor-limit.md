# Exact limiting overlap of cyclic adjacency and shadow, and the rescue-factor law

Standalone pure mathematics pass 000088 (manifest unconditional key agreement, source methods excluded). Continues the exact Euler cancellation of two different cyclicity events in the even fixed-converse tournament family.

For a uniform labeled fixed-R tournament on 2k vertices, let A be its adjacency and K its half-size symmetric shadow. Both cyclicity probabilities tend to c∞=∏_{j≥1}(1−4^−j)=0.688537537… as previously proved. They are nevertheless asymptotically different on a positive fraction:
 Pr(A and K both cyclic)→c∞E,    Pr(exactly one cyclic)→2c∞(1−E),
where
 E=(7/8)∏_{P irreducible, P≠z, trace(P)=0}(1−2/2^(3deg P))
  =0.870960975… .
Numerically the overlap tends to 0.599689325, mismatch to 0.177696425.

More strongly, conditional on A being cyclic, the number of primary irreducibles P where K is noncyclic (a rescued two-block primary factor) converges to a sum of independent Bernoulli variables indexed by nonzero irreducibles P≠z, with exact probabilities
  π_P=1/(2^(3deg P)−χ(P)), χ(P)=(-1)^trace(P).
This sum has finite mean approximately 0.131362700 and a positive probability E of zero. More detailed joint rescue indicators for any fixed finite family have this independent limiting law. The same limits hold in uniform unlabelled self-converse sampling by asymptotic rigidity.

## Marked generating-function proof
In the complete cyclic adjacency primary census, a safe one-block primary contributes 1 at e=0,1 and w_P at e≥2 to local mass T/G. The only additional safe two-block choice is (e−1,1) at P≠z, e≥2, of mass 1/q, q=2^d. Mark that extra choice with weight y_P. Therefore the local sum is the previous safe local sum multiplied by
 1+(y_P−1)u^(2d)/[q(1−χ(P)u^(2d)/q)].
This also holds for the trace-signed generating function since χ(P)^(2)=1 and the same denominator cancellation occurs. Let
 H(u;y)=∏_{P≠z} [1+(y_P−1)u^(2d)/(q−χ(P)u^(2d))].
For bounded y_P the product converges normally on compact subsets |u|<1: the number of degree d irreducibles is ≤2^d, and each deviation is O(|u|^(2d)/2^d). The unweighted full Euler product from the preceding theorem is (1−2u)^−1; the trace-signed one is1. With markers they become H(u;y)/(1−2u) and H(u;y), respectively. The global alternating-form subtraction occurs only when NO rescue factor exists, and its weighted size is 1 at the compatible square trace stratum, as previously proved; thus it is unchanged by marking.

For the prescribed trace τ=binom(k,2) mod2, extract one half of the unweighted coefficient plus (-1)^τ times the signed coefficient. Since H is analytic in |u|<1, expansion around its pole at u=1/2 gives the asymptotic total safe mass 2^(k−1) H(1/2;y)+O(r^−k), any fixed 1/2<r<1 and uniformly for bounded marker values. The alternating subtraction of at most one is negligible. Normalize by the value at all markers1. At u=1/2 the factor is 1+(y_P−1)/(q³−χ(P)), proving the independent Bernoulli limit. Taking all y_P equal gives convergence of the entire probability generating function of rescue count on compact y regions, not just finite-dimensional convergence, and all its fixed moments. Its mean is finite because Σ_P q^−3 converges.

The zero-rescue limit is ∏_{P≠z}(1−1/(q³−χ(P))). Since ∏_P(1−χ(P)/q³)=1 by the signed all-monic Euler series, this becomes exactly the E displayed above (the missing P=z contributes 1−1/8). The joint overlap and mismatch probabilities now follow from equality of the two marginal cyclicity probabilities and the conditional no-rescue probability.

Numerical evaluation independently enumerated irreducibles through degree15 and used the crude tail bound Σ_{d>15}2^d/2^(3d)=Σ_{d>15}4^-d, giving error below 10^-8 for the displayed truncated mean and product. The proof uses the convergent product, not the decimal approximations.

Three archive roots: diagonal-versus-cross-prime fault ownership, Poisson rare-component carousel token law (now an infinite Bernoulli rescue register, not exactly Poisson), and the 3→5 marked defect repair from the finite affine frames. This quantitatively explains how the spectral shadow and the actual tournament can disagree even when their overall cyclic counts agree. It remains a finite-matrix structural result and does not solve a global arithmetic conjecture.

Previous cancellation https://github.com/eliottcassidy2000/math/commit/1c8ec9769d1fec0a89a91c45f05fb8e2ea4188e1 .
