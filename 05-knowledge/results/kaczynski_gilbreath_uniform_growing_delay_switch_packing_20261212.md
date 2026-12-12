# A quantitative growing-delay packing for invisible Gilbreath switches

2026-12-12. Makes the depth constants explicit in the upper construction of [Hadamard's dyadic-latency theorem](https://github.com/eliottcassidy2000/math/commit/b17b71b82642d40b6dfa744a87b8f371525c4bec) and [Shannon's signed integration](https://github.com/eliottcassidy2000/math/commit/74410268bac9bb6ba4f27b7fb234eb68bd5fda7a). The lower benchmark is Ω(k log k) for admissible tuples. The estimate is not a prime occurrence statement.

There is an absolute C such that k disjoint independent one-point switches with jointly admissible union fit in span

    k log k · exp[C (log log k)^(2/3)(log log log k)^(1/3)].

All first erase at the same Mersenne depth d=2^m−1, which can be chosen comparable to (log log k/log log log k)^(1/3). This gives an explicit vanishing loss in the exponent, not just a diagonal choice using unknown constants for each fixed d.

## Uniform count of legal motifs in one box

For the cited family write b=2d+4 for the number of sites, r=2d+2 for the linear rank including translation, and λ=b/r. Its every marked subset of size s has rank at least s/λ. The two extreme constraints have coefficient ±1 on their own outermost raw gap (after using the midpoint of the alternatives); hence one can use the other gaps, the half-displacement and translation as integer free coordinates. Coefficients for recovering the two constrained gaps are bounded by exp(O(d)), by the binomial stencils. The other signed row inequalities have coefficient norms at most exp(O(d)) in these free coordinates, since there are only d adjacent-difference steps.

A positive integer witness of size exp(O(d log(d+2))) follows directly from the signed construction: start the penultimate row with O(d) entries of size O(d), with its two end pairs equal and its internal adjacent comparisons strict; integrate the fixed sign rows downwards, adding a constant above the negative minimum plus a fixed safety margin. Each step grows the bound by at most O(d), and the signed impulse at any level is bounded by 2^d. If a safety margin of that size is used throughout, all comparisons needed in both branches are strictly valid (only the prescribed final midpoint equalities are exempt). Thus the whole witness can be scaled so that the shape lies in the first half of a box of width L, and still has a free-coordinate box of sidelength at least L exp(−C d log(d+2)) around it inside the legal cone. Integer coefficient inequalities and the nonzero integral margins justify this radius.

Take the lattice step equal to the primorial through 4b for all free coordinates, including translation. This costs exp(O(d)) in sidelength and makes every site zero modulo each small prime; choose nonzero missing classes there. On any physical box of length L, independently translate the shape using its available lattice x values. Provided L≥exp(C d log(d+2)), this yields at least

    L^r exp(−C d² log(d+2))

distinct legal candidates per box. Site forms of rank r guarantee no double-counting of parameter vectors. The scaled box leaves enough interior margin for disjoint packing.

## Uniform second moment

Independently choose a missing residue for each prime 4b<p<=bk, and declare a candidate successful if all its b sites avoid those residues. Each candidate succeeds with probability at least exp(−Cb)(log k)^(−b) by Mertens' reciprocal-prime estimate and the bound for the quadratic remainder in log(1−b/p). We are in b=O(polylog k), so using log(bk) in place of log k only changes the exp(O(b)) factor.

For two candidates with exactly s common sites, the overlap matching imposes rank at least s/λ, by projecting the equations to the first candidate's assigned site forms. For any fixed such matching, there are O((L+1)^(2r−rank)) pairs: fix the free nonpivot coordinates and solve uniquely for the pivot coordinates. There are exp(O(b log(b+2))) matchings in total. For a particular pair with 2b−s distinct integer positions, collisions modulo primes can only come from divisors of the nonzero product Δ of their pair differences. Since these positions are in one box, log |Δ|=O(b² log L). Starting the sieve above 4b, comparison with the collision-free product gives

    Pr(both) <= (log k)^(−2b+s)
               · exp[O(b log log(4b) + b log log(log(3|Δ|)+3))].

Indeed the correction is at most exp(O(b sum_(p|Δ) 1/p)); split this reciprocal sum at log(3|Δ|), use Mertens below it and the bound on the number of larger prime factors above it. Thus no uniform divisor-moment estimate on high-dimensional matching subspaces is needed for this growing-depth bound.

Choose L=ceil((log k)^λ) times an absolute fixed factor. For the depths used below, the displayed correction is exp(O(d² log(d+2))), and L≥exp(C d log(d+2)) for every fixed C once k is large enough. If Z is the count of successful candidates in a box, combining the preceding estimates gives

    E Z² / (E Z)² <= exp(C d² log(d+2))
                     · sum_(0<=s<=b) L^(−s/λ) (log k)^s
                   <= exp(C' d² log(d+2)).

The second-moment bound is uniform over the translations of the physical box. Consequently among O(k exp(C' d² log(d+2))) disjoint boxes, the expected number of boxes with a success is at least k, and one missing-residue assignment attains at least that many. Pick one candidate per successful box. Every prime <=bk has its prescribed missing residue, and every prime >bk automatically misses there since the whole union has at most bk sites. Guard equality makes every switch independent of sites in other boxes.

The resulting span is

    k log k · exp[ O((log log k)/(d+1) + d² log(d+2)) ].

Balancing the two terms gives the asserted depth and loss; rounding d+1 to a dyadic power changes constants only. The obstruction to a clean O(k log k) in this proof is now explicit: quantitative legal-cone and matching losses must be controlled more economically, not merely the limiting rank-density exponent.
