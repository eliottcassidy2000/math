# An effective 3–4–5 rotation bank for positive Pollock pairs

The [Berggren leg-swap and Gram-circle archive](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) locates the right-triangle rotations. The [rhombic-dodecahedral and truncated-octahedral parity dictionary](./cauchy-parity-solids-tournament-cube-petersen-routing.md) locates the lattices: FCC means even sum of the integral coordinates, and doubled BCC means all their parities agree. These are the center lattices of the Voronoi tilings, not claimed symmetries of the individual bounded solids. Here the 3–4–5 chart genuinely improves the positivity box in a selected Pollock family, without using an ineffective direction threshold. It is not an unrestricted five- or seven-term proof.

## A finite isometric lift into the box

Put S=5^6=15625. For every nonzero integer triple v there is an integer triple w such that

    |w|² = S²|v|²,       max |w_i| ≤ S|v|/sqrt(2).

Moreover the coordinate parities are the same as those of v, up to a permutation (which can be undone by a final permutation of w). This preserves the FCC and BCC conditions, including the all-odd BCC sheet. Only two planar rotations are used; each is a signed quarter-turn times at most three powers of the rational rotation with cosine 3/5 and sine 4/5.

Proof. Let theta have cosine 3/5 and sine 4/5, and e=theta−pi/4, so tan(e)=1/7. Modulo pi/2 the seven angles k theta for −3≤k≤3, sorted, are

    0, 2e, pi/4−3e, pi/4−e, pi/4+e, pi/4+3e, pi/2−2e.

Their largest circular gap is 2e, using 5e<pi/4<7e (for example by x−x³/3 < arctan(x)<x at x=1/7 and elementary bounds for pi). The quarter-turns therefore extend them to a net of angular error at most e around the full circle.

Work first on a unit vector. Permute it so the xy-projection has norm at least sqrt(2/3). An ideal rotation of that projection sets x=3/5. Replacing its angle by a bank angle changes it by at most e, so the resulting first coordinate x' satisfies

    cos(theta+e) ≤ x' ≤ cos(theta−e)=1/sqrt(2).

Indeed x'=(3/5)cos(error) ± sqrt(xy_radius²−9/25)sin(error), with the square root ≤4/5. Now rotate the yz-projection towards equal positive coordinates. The available angle gives error at most e, so each of the final yz coordinates has absolute value at most

    sqrt(1−(x')²) cos(pi/4−e)
      ≤ sin(theta+e) sin(theta) = 124/(125 sqrt(2)).

The first coordinate stays fixed. Each planar rotation has denominator dividing 5³. Applying their composition to S v gives an integer vector, since the product denominator divides 5^6. Modulo 2 the basic rotation matrix is the identity with its odd denominator inverted, so only named permutations can have changed the parity vector. Signs and the final permutation do not change the box test. This proves the lift. For comparison, the [archived three-square direction theorem](./pollock-moore-two-three-direction-square-box-height-law.md) reaches a box factor approaching 3 for sufficiently large dyadic cores. The present factor 2 has an explicit finite bank and works even from a core of norm 1.

## What this buys for positive octahedral summands

Write O(j)=(2j³+j)/3. In the [common-center octahedral chart](./pollock-octahedral-solid-parity-exact-paired-shells.md), fix positive integers a,t. If

    N = 6O(a) + O(t) + 4aQ,
    5^12 | Q,   Q/5^12 is a sum of three squares,   Q ≤ 2(a−1)²,

then N is a sum of seven positive octahedral numbers of indices (t, a±w_1, a±w_2, a±w_3). The three-square input can be chosen in whichever valid parity sheet is required: even Q is automatically FCC; Q≡3 mod 8 automatically uses the all-odd BCC sheet. The lift preserves membership. The box now allows twice the elementary safe Euclidean norm budget (a−1)². For example, the effective bank sends the axis seed (1,0,0) after scaling to (9375,−7500,10000), retaining Q=244140625 and substantially reducing the greatest offset.

There is also an odd half-center form. If A≥3 is odd and Q≡3 mod 8, use pairs of indices (A±w_i)/2, which are integral exactly on the all-odd BCC sheet. Expansion gives

    N = O(t) + A(A²+2+Q)/2.

The same rotation bank supplies positive indices when 5^12 | Q and Q ≤ 2(A−2)². Since Q/5^12≡3 mod 8, the three-square theorem supplies the input without any further prime-sum hypothesis. This is an effective positive shell certificate in the truncated-octahedron lattice rather than just an equality of real norms.

The arithmetic limitation is now explicit: in the integer-center chart this effective bank asks for the residual N−6O(a)−O(t) to be divisible by 4a·5^12, with the required size. It does **not** pick a,t for arbitrary N. In particular the fixed odd square factor cannot be assumed, and balancing the radii is not the whole Pollock problem. Nor does this six-pair-leg construction reduce to five tetrahedral summands; see the [six-point odd-cancellation bound and surviving tetrahedral cubic term](./cauchy-pollock-solid-parity-six-point-barrier.md). The general eventual seven-octahedra theorem remains [Brady's result](https://arxiv.org/abs/1509.04316), which uses different center arithmetic.

Exact sanity check: exhaust all 7 signed powers and 4 quarter-turns for each of the two planes, minimizing the largest coordinate, for the 286 ordered seeds 0≤z≤y≤x≤10. Every selected integer triple had the exact norm and met 2 max(w_i²)≤S²|v|². The proof applies to every seed.
