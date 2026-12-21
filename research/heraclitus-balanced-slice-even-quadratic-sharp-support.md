# Sharp support of every complement-even quadratic on a balanced slice

[Hadamard's random-matching argument](https://github.com/eliottcassidy2000/math/blob/5c5b9a37d5ac6b8a97d13c0d4b29a20ef01c49a0/research/hadamard-halfweight-fifteen-cubic-gauge-random-matching-proof.md) gives 2/9 at the 14-of-28 slice. In fact, for every N=2m≥6, a nonzero real complement-even function of slice degree at most two is supported on at least
```
(N−4)/(4(N−1)).
```
Equality holds precisely for nonzero scalar multiples of the indicator that three specified coordinates are all equal. This is a statement about the quadratic derivative observer, not the existence of cubic Boolean gauges in the remaining even half-weights.

## Replace the cut census by its smallest equivalence class

Write Z for the event that the cube of transversals of a uniformly random perfect matching is identically zero. A nonzero quadratic occupies at least one quarter of a Boolean cube, by iterating a nonzero degree-lowering coordinate difference. Choosing a uniform transversal after choosing the matching is uniform on the slice. It is therefore enough to show Pr(Z)≤3/(N−1).

If g is nonconstant, let U be a smallest equivalence class for its irrelevant swaps, meaning transpositions preserving g. Such classes are well defined because two overlapping irrelevant swaps generate the third. Write u=|U|≤N/2, and let K count matched edges crossing the cut of U. Every cross-cut transposition is relevant. Conditional on a specific cross edge ij being matched, the difference between the two choices i and j is a nonzero affine linear function on the remaining balanced slice. It is complement-odd because g is even. The linear coefficients cannot all agree: that would make the function constant on that slice, and oddness would force zero. For Z, every remaining matched edge must pair equal linear coefficients. Indeed on the transversal cube the coefficient on each independently variable remaining pair is the difference of its two coefficients.

If a smallest coefficient class has size s, it has to pair internally; odd s makes this impossible. For even s, the conditional probability of pairing it internally in the remaining N−2 names is
```
(s−1)!!(N−s−3)!!/(N−3)!!.
```
As s increases by two up to (N−2)/2, the ratio is (s+1)/(N−s−3)≤1 for steps lying in the range. Thus a uniform conditional bound is 1/(N−3), and if the smallest coefficient class has size ≥4 it improves to 3/[(N−3)(N−5)]. Multiplying by EK=u(N−u)/(N−1) bounds E[K·1_Z].

- **u=1:** K=1, so Pr(Z)≤1/(N−3)<3/(N−1).
- **u=2:** Pr(K=0)=1/(N−1), and otherwise K=2. Adding the two contributions gives at most [1+(N−2)/(N−3)]/(N−1)<3/(N−1).
- **u=3:** K=1 or 3, hence the first conditional bound gives Pr(Z)≤EK/(N−3)=3/(N−1).
- **u≥4:** Every old equivalence class has size ≥4. The affine derivative across ij is invariant under all swaps within any old class with i,j removed (these swaps commute with ij). Therefore coefficients agree within each such reduced class, each of size ≥3. If a pairing of equal coefficients is possible, every resulting coefficient class has even size, so the smallest has size ≥4. Use the improved conditional bound. If u is odd, K≥1 and N≥10, giving
  Pr(Z)≤[3/(N−1)]·N²/[4(N−3)(N−5)]<3/(N−1).
  If u is even, K≥2 when positive, and Pr(K=0)≤3/[(N−1)(N−3)], by the same double-factorial monotonicity on the original matching. Now N≥8 and
  Pr(Z)≤[3/(N−1)]·[1/(N−3)+N²/(8(N−3)(N−5))]<3/(N−1).
The two final inequalities follow by multiplication of their positive denominators, or by monotonicity from N=10 and N=8 respectively. This proves the support bound without finite tables.

## Equality: a single monochromatic triple

The indicator that three named signs are all equal is the complement-even quadratic (1+s₁s₂+s₁s₃+s₂s₃)/4 in ±1 coordinates. Its support fraction is 2·binom(N−3,m−3)/binom(N,m)=(N−4)/(4(N−1)), giving equality.

Conversely equality requires u=3. Equality in Pr(Z)≤E[K·1_Z]≤3/(N−1) forces every zero cube to have K=1. But K=1 itself has probability 3/(N−1), since it means that just one of the three pairs within U is matched. Thus all such cubes vanish. Every balanced point with U mixed is a transversal of one of them: match one selected name in U to an unselected name in U and complete the matching across the point and its complement. Hence g vanishes off the two monochromatic slices.

Take any transposition outside U. The corresponding difference, conditioned on its two names being split, is affine linear on the remaining slice and vanishes on all mixed U patterns. The coefficients on remaining outside bits are equal: with one fixed singleton pattern of U one can vary a nontrivial balanced choice of the other outside bits for m≥4; for m=3 just one outside bit remains. Substitute their prescribed sum. The affine function of the three U bits now vanishes on all three singleton and all three doubleton patterns, forcing it identically zero. This makes g invariant under every outside permutation, so it is constant on each monochromatic slice, with the same constant on the two by complement-evenness. This proves the equality classification.

The sharp example explains both the factor one-quarter on surviving matching cubes and the lost probability 3/(N−1): the three names must all be chosen on the same side, which is impossible as soon as a pair inside their triple is matched.


## Spectral addendum: the same equality classification without complement-evenness

[Euclid's exact matching spectrum](https://github.com/eliottcassidy2000/math/blob/338300f4235c805617df5ee52de8cde8bb67ca1e/research/euclid-balanced-slab-matching-exact-spectrum.md) gives the same lower bound for arbitrary real quadratics, even without an assumed symmetry. Its equality mechanism reduces to the classification above. Write h=1_(g≠0) and ρ=E h. The cube estimate gives <h,Wh>≥ρ/4, and the spectrum gives <h,Wh>≤ρ²+ρ(1−ρ)/N. These meet when ρ=(N−4)/(4(N−1)). Equality in the upper bound forces h into the constant and second Johnson layers: eigenvalue 1/N occurs only at layer two, odd layers have eigenvalue zero, and from layer two the nonconstant even eigenvalues strictly decrease. This last assertion includes the small m=3 slice, where there is no higher even layer. Hence h is a complement-even quadratic, and the preceding equality theorem identifies its support as the two monochromatic slices of a triple.

The original g is then invariant under all outside transpositions by the same affine-derivative argument (that argument uses only the vanishing on mixed triple patterns, not the complement parity of g). Average its representing polynomial over the outside permutations. Each outside single variable averages to (m−k)/(N−3), and each product of distinct outside variables to (m−k)(m−k−1)/[(N−3)(N−4)], with k the triple weight. Therefore g is represented by a degree-at-most-two polynomial of the three triple bits alone. Every triple pattern is feasible for m≥3. If its two nonzero values are a at 000 and b at 111, the unique multilinear polynomial is a∏(1−xᵢ)+b∏xᵢ; its cubic coefficient b−a must vanish. Thus a=b, so every extremizing real quadratic is automatically complement-even. In particular a nonzero pure second-layer test (mean zero) never attains the bound.
