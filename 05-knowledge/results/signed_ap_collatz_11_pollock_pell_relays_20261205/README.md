# The 1–25–49 shell: synchronized 5/7 rails, the 11-adic lift, and bounded Pollock edits

This follows the [pinned magic-square seam](../magic_square_odd_ranks_and_pinned_29_seam_20261205/README.md), [earlier 7x+1 residue collector](../prime_power_bias_collatz_collector_20261014.md), [level-11 cycle distinction](../level11_palomar_fibonacci_surgery_20261201/README.md), and [equal-row simultaneous Pollock edits](../pollock_ferrers_local_moves_20261203/DIAGONAL.md). The base shell is 1,25,49, of square step 24, obtained from the (3,4,5) triangle with area 6. The signed progression (-7,-1,5) is unique up to scale for the reordered-square AP property. The three modular reductions and the two positive cubic budgets are different readings of the same small data.

## The two Collatz shortcuts agree on a chosen clock

Define U_a to be the three-step return on the odd/even/even word for the shortcut with even x/2 and odd (a x+8−a)/2. Taking a=5,7 gives the variants 5x+3 and 7x+1 on the odd step before halving. Both have the exact shortcut cycle 1→4→2→1. The word is selected precisely when x≡1 mod 8, and its map is
    U_a(x)=1+(a/8)(x−1).
It sends that rail to 1 mod a. For any prescribed choices a_1,…,a_k in {5,7}, the k consecutive copies of the word are valid precisely on x≡1 mod 8^k. Then the displacement is multiplied by ∏a_i/8^k; the compressed returns commute on their common domain. The proof is just divisibility, since the multiplier's numerator is odd. One choice of each gives 35/64. This does not govern branches outside the rail.

## The same primes act differently on the actual quadratic cycle

In signed numerator coordinates use F(u)=(u²−29)/4 on −7→5→−1→−7. Near a cycle point a,
    F(a+z)−F(a)=(a/2)z+z²/4.
Thus the tangent slopes are −7/2,5/2,−1/2 and the three-step derivative is λ=35/8. This is not the same return as the 35/64 affine composition. At 5 and 7 the three centers are distinct; the critical phase, respectively 5 and −7, gives a strict gain in valuation once per loop. On each of these three p-adic discs the full return therefore contracts and the finite reductions ultimately enter the original cycle. The same primes see 1,25,49 as (1,0,−1) mod 5 and (1,4,0) mod 7: a different order of surviving entries with one zero.

For the older {2,3,11} bracket set the exact clock roles are as follows. Two supplies the parity register and denominators. At 3 the three signed centers are equal mod 3 and form a 3-cycle mod 9; in their common disc F is an isometry since (u+v)/4 is a unit for any two points in it. The three-step tangent multiplier satisfies λ−1=27/8. At 11 the three centers are distinct and λ≡3 has order 5. The square levels reduce to (1,3,5)=(3⁰,3¹,3³) in that very order-five unit group. This is a compatible choice of labels, not a claim that F multiplies the square levels by 3.

For every k≥2, the union of the three cycle tubes mod 11^k consists of the original 3-cycle and **exactly two cycles of each length 15·11^j, 0≤j≤k−2**. In particular 33 residues mod 121 split as 3+15+15. The largest cycles are genuine finite-ring cycles, not new rational cycles.

Proof: at a center a let G=F³ and H=G⁵. Write G(a+z)=a+λz+c z²+O(z³) over the 11-adic integers. The quadratic term in H is cλ⁴ Σ_(i=0)^4 λ^i, divisible by 11. Also 35⁵−8⁵=52489107 has valuation one at 11. Thus for t=v_11(z)≥1, v_11(H(a+z)−a−z)=t+1. Since H'≡1 mod 11 in the disc, if a displacement has valuation e≥2, eleven iterations increase it to e+1: Taylor iteration gives that displacement times Σ_(i=0)^10 H'(x)^i modulo 11^(2e), and this sum is 11 mod 121. Repeat inductively. At the first nonzero displacement digit, G has order five by its multiplier. Hence on the layer v_11(z)=t<k the order under G is 5·11^(k−t−1), and under F it is three times that. Count 3·10·11^(k−t−1) total residues in the layer to get two cycles. Direct enumeration confirms k=1,…,5. Background: [Fan–Liao on p-adic cycle lifting](https://www.sciencedirect.com/science/article/pii/S0001870811002234).

## Move both Pollock totals by one with bounded index edits

For centered tetrahedra Θ(u)=(u³−u)/6 and octahedra Ω(u)=4Θ(u)+u, a pair at center m with offset x contributes 2Θ(m)+m x², or 2Ω(m)+4m x². The two offset configurations (1,7) and (5,5) have squared norm 50. Interchanging them at equal centers is invisible. At unequal centers m,n, using (5,5)→(1,7) adds 24(n−m) in the tetrahedral budget and 96(n−m) in the octahedral one. This is exactly the common difference of the shell, not an arbitrary constant.

There is a simultaneous unit edit by moving the centers as well:
    before (m−5, m+5, n−5, n+5, s)
    after  (m−3, m−1, n−6, n+8, s−1).
The pair centers change by −2 and +1. The five marked index changes are (+2,−6,−1,+3,−1), always bounded by 6 and summing to −3. Expanding gives
    ΔΘ=−2m²−20m+n²+25n+45−s(s−1)/2.
The condition ΔΘ=1 is
    (2n+25)²−2(2m+10)²=2s(s−1)+249.
With s=5 the right side is 17². Take U_j+V_j√2=17(3+2√2)^j, j≥1, and set n=(U_j−25)/2, m=(V_j−10)/2. Parity makes indices integral, positivity is immediate for j≥1, and the five summands are distinct on both sides (check j=1, and from j=2 n−m≥35 and increasing). The identity ΔΩ=4ΔΘ−3 gives +1 as well. Thus comparable growing centers have simultaneous unit edits with fixed five index changes. The first example is
    (7,17,8,18,5) -> (9,11,7,21,4),
    tetrahedral 1945 -> 1946; octahedral 7835 -> 7836.
The next has centers (97,132), tetrahedral 1076549→1076550 and octahedral 4306659→4306660. This differs from the earlier equal-row construction, where an index change of order √m was necessary. Here the diagrams are unequal, and no conjectural target coverage is asserted. Any simultaneous +1 chain consumes three units of index sum per step; the ability to make infinitely many isolated moves does not provide a chain at every height.
