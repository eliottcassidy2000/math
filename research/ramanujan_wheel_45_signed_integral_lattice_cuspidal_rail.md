# The two 45s agree over Q after orienting switches, but not over Z

Use the [width-45 wheel flattening](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) in order 3,5,13,17,7,11. At its maximal seam the suffix lattice is L=A₇⊗A₁₁, where A_p consists of integer functions of sum zero on the units modulo p. The flattening is injective after tensoring with Q; the integral comparison below is about this **natural input lattice**, not the Smith form of a matrix obtained by multiplying the marked rational tensor by denominators.

## The common sign costs exactly fifteen rational directions

Local negation R_p splits A_p over Q into dimensions (p−3)/2 even and (p−1)/2 odd. On the suffix the four local-sign dimensions (++,+−,−+,−−) are (8,10,12,15). The dimension fixed by simultaneous negation is 23=8+15. Averaging over **independent** signs instead keeps just 8, losing all 15 odd–odd directions. Since the flattening is injective on the full suffix, these dimensions are exact restricted ranks for the **same** marked tensor. This is a literal instance of the common-sign distinction. It is not an equivariant identification with the Petersen edges or Ogg list.

There is also an exact integral obstruction. For p=2m+1 choose paired unit symbols ±a_i and take the zero-sum basis
```
 u_i=e_(a_i)−e_(a_m),   v_i=e_(−a_i)−e_(−a_m)   (i<m),
 w=e_(a_m)−e_(−a_m).
```
Negation swaps u_i,v_i and negates w. Thus A_p is m−1 regular two-dimensional C₂ blocks and one sign line. The integral even-plus-odd sublattice has one elementary divisor 2 per regular block and 1 on the sign line. Tensoring the two local Smith forms gives the defect for splitting the wheel lattice into **four independent local-sign eigenspaces**:
```
  L / Σ_(ε,δ) L^(ε,δ)  ≅  (Z/2)^22 ⊕ (Z/4)^8 .
```
Indeed the two local diagonal lists are (1³,2²) and (1⁵,2⁴); tensoring gives (1¹⁵,2²²,4⁸). Each eigenspace intersection with L is the corresponding tensor of the primitive local eigenlattices, since a primitive sublattice is a direct summand as an abelian group. For simultaneous negation only, the diagonal action on regular⊗regular splits into two regular blocks, regular⊗sign remains regular, and sign⊗sign is trivial. The wheel lattice is then 22 regular blocks and one trivial line; its two-sign splitting defect is (Z/2)^22.

## The Petersen match and its integral failure

The [six-Petersen nine-clock](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) has 45 unoriented switches, the edges of KG(6,2). Fix any basis orientations on those edges and let involutions of the six symbols act on the **oriented** edge lattice, counting reversal of a basis edge as minus. The three nontrivial involution types (one, two, or three transpositions) have these fixed-preserving, fixed-reversing, and exchanged-edge-pair counts:
```
  one:       9,0,18
  two:       3,2,20
  three:     3,6,18 .
```
For a fixed edge its union of four symbols is invariant, and the edge is one of the three pairings of that union. For one transposition the invariant four-sets are the four fixed symbols or the moved pair with two fixed symbols. For two transpositions they are both moved pairs or one moved pair with the two fixed symbols. For three transpositions one chooses two moved pairs. A double transposition on a four-set fixes all three pairing edges, reverses two and preserves one; a single swap preserves just one. The table follows. Nonfixed edge pairs give regular blocks by rescaling one basis orientation if needed.

For the natural double transposition, the signed switch lattice has 23 even and 22 odd rational directions, matching the wheel's diagonal involution exactly over Q. If switch orientation is forgotten, no involution type has those two dimensions. With orientation kept, the integral switch module is 20 regular blocks, three trivial lines and two sign lines. Its splitting defect is (Z/2)^20, not the wheel's (Z/2)^22: there is **no integral reflection-equivariant isomorphism** of these two specified carriers. This supplies a sharper test than the shared 45. The older [Petersen fifteen-card construction](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md) is a different, actual equivariant bridge via involutions of PSL₂(F₅); it did not label those cards by the fifteen Ogg primes.

## An actual 45-torsion carrier for the 3/4 rail

For a genuine unrelated arithmetic carrier, use the rational cusp difference on J₀(p). [Mazur's Eisenstein ideal paper](https://www.numdam.org/item/PMIHES_1977__47__33_0/) gives its order as the reduced numerator of (p−1)/12. In particular at the Ogg prime 31 it has order 5, and at the CM discriminant prime 163 it has order 27. Pull the 5-primary cusp at 31 and the order-9 subgroup of the cusp at 163 to J₀(31·163). The degrees of the forgetful degeneracy maps are respectively 164 and 32 (count subgroups of the other prime order on an elliptic curve in characteristic zero). Pushforward after pullback multiplies by the degree, so each restriction injects; their coprime orders then give a rational C₅×C₉≅C₄₅. This is Jacobian torsion, not rational torsion of one elliptic curve.

On this subgroup multiplication by 3/4 makes sense since 4 is invertible. Mod 9 it is multiplication by 3, with image sizes 9,3,1 over successive steps; mod 5 it is multiplication by 2, with period four on every nonzero element. The mixed sign (+1 mod 9,−1 mod 5) is multiplication by 19, neither global sign. Reversing the choice gives 26=−19 mod 45. This gives an actual finite carrier showing why a compatible CRT multiplier is weaker than a common sign. The [archived signed two-halving rail and square sieve](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/research/fermat-marked-multi-step-rail-square-sieve.md) impose real divisibility and square conditions on h; this torsion model only sees the 3-primary lifting and prime-to-3 permutation, and cannot impose the integer 4^j cost. The [9/4 trace and rank archive](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/quarter_traces_94_tiling_edge_seams_20261209.md) concerns a different dilation and rank bound. None of these comparisons is a prime-count estimate for the Gilbreath slab.
