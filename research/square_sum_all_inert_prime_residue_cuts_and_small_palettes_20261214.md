# Physical residue cuts beyond half at every inert center prime

Fix an odd center C and an odd prime p|C with (2/p)=−1. Color roots by their square type mod p. There are h=(p+1)/2 types including zero. Between two roots of the same nonzero type, the would-be witness has square congruent to 2 times that nonzero square, impossible. The only within-type edges therefore lie in the zero type. If p²∤C there are none. Otherwise that entire internal edge set is exactly the physical edge set at C/p² and cutoff floor(M/p), by scaling all three coordinates.

On the distinct types, a uniformly random balanced binary cut crosses each pair with probability β_h=2 floor(h²/4)/(h(h−1)). Thus when v_p(C)=1 some fixed residue cut crosses at least β_h of the edges at each cutoff (and a fixed cut attains at least that fraction along a subsequence). When p²|C the radial count gives an internal fraction at most 1/p, as follows. In the mean root constant κ_C of 2u²≡C mod k, the p-free part is unchanged by replacing C by C/p². The Euler factor S_C(p)=∑_{j≥0}ρ_C(p^j)/p^j obeys
```
S_C(p)=1+1/p+S_(C/p²)(p)/p
```
because ρ_C(p)=1 and ρ_C(p^j)=pρ_(C/p²)(p^(j−2)) for j≥2. At the bottom of the p² chain the factors are 1, (p+1)/(p−1), or 1+1/p, according as the unit is nonsplit, unit split, or valuation one. These formulas or absolute convolution at the fixed prime give S_C(p)≤(p+1)/(p−1). The ratio S_(C/p²)(p)/(pS_C(p)) is then at most 1/p, by the recursion. This is the [ternary cut law](https://github.com/eliottcassidy2000/math/blob/29b367d793ff8b9d6d9a7396b7f5a99e0bb55964/research/square_sum_physical_ternary_cuts_beyond_radial_half_20261214.md) at a general coefficient prime.

Consequently through every large cutoff there is a residue cut crossing at least β_h(1−1/p)−o(1) of the physical edges. This lower bound is strictly above one-half: for p≡3 mod4 it equals (p+1)/(2p), and for p≡1 mod4 it equals (p+3)(p−1)/(2p(p+1)). It is a finite optimization over residue labels; without equidistribution of the full marked tuple no single maximizer at all cutoffs is assumed.

## Sharper small-prime palettes

When p=5 the three square types are {0,1,4}; the distinct-type graph is a triangle (the 1–4 comparison has square zero). Thus the graph is actually three-colorable at valuation one and the cut guarantee is 2/3. When p=11 the nonzero types form a pentagon
```
1—4—5—9—3—1;
```
the zero type is joined to all of them. This gives four colors, hence the same 2/3 guarantee by random two-versus-two regrouping. When p=13 the two triples {1,3,9} and {4,10,12} are triangles, joined only by the three edges pairing each type with its negative. This is the triangular prism, again three-colorable before adjoining zero. The 2/3 bound therefore holds at valuation one at p=5,11,13, and 2(p−1)/(3p)−o(1) at higher valuation. The quotient includes square-zero edges; ignoring them would turn the prism into two disjoint triangles and erase exactly its matching seam.

These are lower guarantees for actual-cut fractions, not exact MaxCut values. They exhibit arithmetic cuts beating the [Gram half-edge ceiling](https://github.com/eliottcassidy2000/math/blob/26c8a58332548925dd42096f05be2dc28f451cd9/research/square_sum_radial_binary_cuts_sharp_root_exponential_scale_20261214.md) for fixed macroscopic size cuts.
