# Mixed Collatz rails and the first two tournament-gluing levels

## The signed rail: at most one switch, and only at entry

Keep distinct the multiplication-table modulus 8h+s and the entry n=6h+s, s=±1. Permit the destination sign t to select the signed exact two-halving map n'=(3n+t)/4; with n'=6h'+t this is
`4h' = 3h + (s−t)/2`.
For s=t it is the familiar fixed-mark rail of slope 3/4. For s≠t the centered carry is ±1. In homogenized h coordinates the map is [[3,(s−t)/2],[0,4]]/4, so two forward steps have slope 9/16 and two backward steps have slope 16/9. The slope 9/4 instead comes from two **one-halving odd** maps, as in the [quarter-trace matrix note](../05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md); it is not the square of this same marked rail and gives no complexity-exponent claim.

For fixed central sign and a specified tape with j forward and k backward moves, the allowable central integers h form one exact class modulo B=4^j3^k. In the forward direction, multiply the recurrence by successive powers of 4; 3 is a unit mod 4^j, so integrality at the last step fixes one residue, whose lower 4-adic digits guarantee every earlier step. The reverse direction works with 4 invertible mod 3^k. CRT combines the two tests. Distinct tapes from the same central sign give distinct classes: at the first forward choice, stay and flip require h≡0 and h≡s mod 4, respectively. Backwards they require h≡0 and h≡−s mod 3. After the first differing choice at either end the classes cannot meet. With no conic test this is 2^(j+k) disjoint classes.

Now require **every offset in the tape** to satisfy even just the square congruence for f(h)=2Mh−h²+1 modulo 5. For M²+1=2^(2^r)+1 and r≥3, M≡1 mod 5. The complete table gives h∈{0,2} mod 5. Its transfer is:

| sign transition | possible h→h' mod 5 |
|---|---|
| stay | 0→0 |
| + to − | none |
| − to + | 2→0 |

Indeed 3/4≡2 mod 5, so the three maps are 2h, 2h−1 and 2h+1 respectively. Thus any nonempty legal path is constant-sign, or starts with a single − to + switch. Every target after the first edge is 0 mod 5. For r=2, M≡−1 mod 5 and reflection (h,s)↦(−h,−s) gives the reversed switch direction. Neither assertion means an integer point follows one of these tapes; the transfer is an obstruction from the local table.

Consequently with the central sign fixed, a nonempty j,k window whose **every** point is a square offset has at most two sign tapes, and each gives one residue class modulo 5B. The modulus-5 mark can be pulled from the entry to the central offset since the affine map has unit slope mod 5. Apply the [full conic larger-sieve bound](fermat-offset-conic-square-root-sieve-and-bott-rows.md) in each progression to the reparametrized central variable: aside from the fixed primes 2,3,5, the affine change of coordinates is bijective mod every good prime. The excluded fixed odd primes cost only a constant in the larger-sieve denominator. The resulting bound is O(1+√(H/(5B))), even allowing the surviving switch. This rules out the exponential penalty from treating the signs as unrelated local choices, but is still only an upper bound. Constant-sign centered integral rails pass the exact same 4^j3^k divisibility test as before.

The [2,4,6,8 twin-sandwich tetrahedron](../05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) keeps v₂-depth and ternary support separate: 2,4,8 lie on a dyadic face, while 6 is the live ternary vertex. This rail uses the same separation of 4-adic depth and 3-adic support, but the new one-way switch comes from a different observer, the full mod-5 conic. At 21 the two local walls still do not glue with a single sign: −2 is square mod 3 and +2 mod 7, but neither global ±2 is square mod 21. Keeping the sign as a CRT unit repairs only the *mixed* wall: the unit 8 has signs (−,+), and 2·8=16=4² mod 21.

## Node tilings: the rank jump from four to five

For odd labels a_i take the finite quadratic form q(x)=Σ a_i x_i²/8 mod 1 on (Z/4)^m. Its bilinear form is b(x,y)=Σ a_i x_i y_i/4 mod 1. An isotropic subgroup of order 2^m is a Lagrangian. Label choices are the archived **unrooted tiling counts**, not Hamiltonian path multiplicities; [the two censuses are side-by-side](../05-knowledge/results/forbidden_tiling_counts.out).

At size four a=(1,1,1,5). The sum 8 makes the normalized Gauss phase 1. Reduction of any isotropic vector mod 2 has weight 0 mod 4 (all labels are 1 mod 4), so its shadow is zero or all ones. The zero-shadow subgroup is uniquely the order-16 group 2A, and it is **not isotropic**: q(2e_i)=1/2. For the repetition shadow, an isotropic order-16 lift must have even part 2C^⊥, where C is the repetition line and C^⊥ consists of the even-weight four-bit strings. This follows from orthogonality and equality of orders. Conversely both lifts
`L_ε = ⟨(1,1,1,1)+2y, 2C^⊥⟩,   wt(y)≡ε mod 2`
are isotropic: every all-odd vector has q=8/8=0, and even-weight binary vectors give isotropic doubles. They are distinct and exhaust the Lagrangians. Both are Z/4 × (Z/2)². Flipping the sign of one diagonal coordinate is an isometry of the marked quadratic form and swaps the two lifts. So the counts determine the number and type of optimal lifts, but **do not intrinsically choose one**. Pure coordinate permutations preserve the lift parity. Replacing the tiling counts by the size-four Hamiltonian path values (1,3,3,5) instead gives normalized Gauss phase −1 and no Lagrangian.

At size five the census is (1,1,1,1,3,5,5,5,9,9,11,13). There is an explicit **free rank-six** Lagrangian, not just a phase prediction:

1. Pair the two labels 3 and 11 separately with two copies of 5. Each pair has sum 0 mod 8, giving an isotropic order-four generator (1,1). These disjoint pairs contribute two independent free generators.
2. The remaining eight labels consist of six 1's and two 5's mod 8. On the two 5 coordinates use columns (1,2) and (2,−1). The change of basis has odd determinant, both new norms are 25≡1 mod 8, and the cross product is zero. Thus all eight remaining labels become 1.
3. Let Q be the integer matrix of left multiplication by quaternion 2+i+j+k on the basis (1,i,j,k). Its rows have total square norm 7 and Q Q^T=7I. The four rows of [I₄ | Q] generate a free subgroup over Z/4. Each row has total square norm 8 and distinct rows are orthogonal, so the subgroup is isotropic. Together with step 1 it has order 4^6=2^12, exactly the Lagrangian order.

At size four the optimal shadow rank is therefore one out of two; at size five a full shadow of rank six exists. This is a concrete change of gluing type, not an identification of the labels with a chosen quadratic form attached functorially to every tournament. In particular the four-node form's coordinate-sign involution and the CRT change of sign are related as *different choices of orientation not seen by a coarse phase*, not as the same action.
