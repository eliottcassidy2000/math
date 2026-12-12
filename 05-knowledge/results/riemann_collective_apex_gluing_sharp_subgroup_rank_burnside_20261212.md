# Every proper subgroup can agree while the collective apex gluing fails

This extends the [two-direction 81-vertex example](./riemann_apex_orbit_cospectral_nonisomorphic_81_metagraph_fibers_20261212.md). Let G=F_p^r, r≥2, for an odd prime p. Ask for two nonisomorphic G-sets whose restrictions to **every proper subgroup** are isomorphic. In particular every marked family using fewer than r independent group elements can have exactly the same action after a suitable relabeling; there need not be one relabeling for all r.

**The sharp minimum of sites per side, for G-sets, is p·∏_(i=1)^(r−1)(1+p^i). The minimizing pair is unique up to exchange.** For p=3,r=3 this is 120, and it can be made into a pair of actual uncolored 461-vertex tournaments with the same apex counts and all proper-subgroup restrictions, but different attachment graphs and different simultaneous integral norm quotients. Minimal size is not asserted for the tournament realization.

## 1. Exact proper-subgroup shadow

Because G is abelian, each transitive orbit is uniquely of the form G/K. A test subgroup H fixes every point of that orbit if H≤K and none otherwise. Consequently the fixed point values at all subgroups invert by the triangular subgroup lattice. This is the fixed-point mark of a [Burnside ring](https://www.lamfa.u-picardie.fr/bouc/burnamscorr.pdf).

Let c_K be the signed difference in orbit counts for the two actions. If all proper-subgroup fixed counts agree but the actions differ, the top fixed count difference C is nonzero. Inverting the upper-triangular marks gives

    [G:K] c_K = C μ(K,G),

where for d=codim K the subspace-lattice Möbius number is μ(K,G)=(−1)^d p^(d(d−1)/2). For example this formula follows from the finite Gaussian binomial identity: summing μ(K,G) over the superspaces of H expands ∏_(i=0)^(codim H−1)(1−p^i), zero exactly for proper H. Conversely, zero difference in all proper marks suffices for equal restrictions: on any proper subgroup, all its own subgroup marks agree and their triangular inversion agrees.

At every hyperplane, c_K=−C/p must be an integer, so |C|≥p. Taking C=p produces integral coefficients in every codimension. The multiplicity in codimension d is then (−1)^d p^((d−1)(d−2)/2). Take the positive and negative sides with no common orbits. Their site numbers agree by the mark at the trivial subgroup. The sum of the absolute site contributions is p times Σ_d [r choose d]_p p^(d(d−1)/2)=p·∏_(i=0)^(r−1)(1+p^i). Dividing by two gives the claimed size. Any larger C scales the orbit difference, while adding common orbits increases size, proving sharpness and uniqueness.

## 2. The rank-three ternary instance

On F₃³ the positive 120-site action has 3 fixed sites plus one 9-site orbit for each of the 13 lines (3+13·9). The negative action has one 3-site orbit for each of the 13 planes and three 27-site regular orbits (13·3+3·27). A proper test subgroup sees the following identical numbers of fixed sites in the two actions:

| subgroup dimension | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| positive | 120 | 12 | 3 | 3 |
| negative | 120 | 12 | 3 | 0 |

Thus all two-direction charts agree as permutation actions after relabeling. Yet the invariant sublattice modulo the joint norm has groups

    positive: (Z/27)^3 ⊕ (Z/3)^13,
    negative: (Z/9)^13.

A transitive orbit with stabilizer order s contributes one Z/s: its orbit sum is the invariant generator, and the norm of a point is s times that sum. More generally at any rank r the smallest shadow pair differs by p generators of order p^r in this group, since exactly the fixed sites contribute factors of that order.

## 3. Rigidification as actual tournaments

Use the same tag method as in the 81-site construction, now with four 27-site frame blocks F₀,F₁,F₂,F₃. F₀-to-F_i uses the identity matching (an arc in that direction exactly at equal addresses). On the three ordered pairs among F₁,F₂,F₃, use a single shifted matching x→x+e_j for j=1,2,3 respectively. Preservation of the frame colors first forces a common label map on the four frames and then forces that map to commute with the three coordinate translations. F₀ contacts every extra orbit by the quotient projection, and F₁ beats every extra site. Take any translation-invariant orientations within the odd orbit blocks and uniform orientations for the remaining unspecified cross comparisons. The colored core has exactly the desired diagonal G action.

There are 228 core vertices and 20 colored blocks on each side. A transitive chain of five bit tags followed by 228 universal-to-core tags makes all colors intrinsic. Tag outdegrees are at least 228, while every core vertex has core indegree at least 13 and can gain at most five wins from the tags. Thus the chain is recognized by degree and fixed pointwise. This yields uncolored tournaments of size 461 with full automorphism group G. All 233 tags and the four common frames are added identically on either side, so the proper-restriction tests still agree.

Every nonzero group element has 245 fixed points and 72 3-cycles on each finished board. Hence the entire apex orbit polynomial, and the spectrum of the weighted contact-flip quotient, coincide. Nevertheless both rooted quotient graphs have 253 level-one vertices and the minimum upward degree there is 252, attained 236 times versus 233. The proof is the same fixed-coordinate test as at 81. The joint norm now distinguishes (Z/27)^236 ⊕ (Z/3)^13 from (Z/27)^233 ⊕ (Z/9)^13.

## What transfers

This is a sharp, all-rank statement for shadows of finite group actions and a finite torn-gluing example for the metagraph. The marks show exactly why increasing the precision of any proper-subgroup test cannot replace a missing independent generator. It does not realize descent across distinct primes or construct an absolute shtuka.

Archive routes: the three-cusp/overlap certificate (collective rank, not the number of samples); the ternary 27→81 contact tower (fixed sites change the top norm factor); and Smith-clock prime blindness (a family of projections can agree exactly without a common identification).
