# A square-knot RH bit, with the 64-phase wedge and its last nonlinear bit

December 9, 2026. Continues the [missing overlap bit and prime-knot trace](missing_bit_prime_knot_mixed_trace_20261209.md), the [one-sided prime-area theorem](rh_one_sided_prime_area_mobius_quartic_20261208.md), [64/20/10 marked aliquot clocks](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), [paired tilings and eighth wedge](paired_tilings_multiplication_wedge_20261209/README.md), and [39 flag](fifteen_flag_39_and_joint_marks_20261204/README.md).

## 1. State the bit as an exact integer object

Let A(x)=Σ_(p≤x)(x−p)log p and D(x)=A(2x)−4A(x). For an exact integer version use the rational log approximants ℓ_p of the [earlier discrete baseline](missing_bit_prime_knot_mixed_trace_20261209.md): split p=2^e z with z∈[1,2), and in each of log 2 and log z retain the first p terms of the rational artanh series with argument (w−1)/(w+1). The errors are summable, since that argument is ≤1/3. Define a(n)=floor(Σ_(p≤n)(n−p)ℓ_p) and d(n)=a(2n)−4a(n). Then d(n)=D(n)+O(n) unconditionally. More precise rational approximation would be harmless, but is not needed.

Let Q(n)=4^k be the first power of four above 2^20 n^(3/2). This uses only integer comparisons: Q(n)^2>2^40 n³. Write the residue d(n) mod Q(n) in [0,Q(n)). Its highest binary bit is zero iff the residue is <Q(n)/2. This includes the zero residue.

An exact consequence is:

    RH iff this bit is eventually zero at all positive integers n.
    RH iff this bit is eventually zero at just the perfect squares n.

The constant 2^20 is safe, not optimal or essential. In fact any fixed C>2.20 in place of 2^20 is sufficient by the same proof and bounds below.

## 2. The real issue is avoiding silent wraparound

Under RH the [integrated explicit formula](https://dlmf.nist.gov/25.16), the prime-square correction and the absolute zero budget give
D(x)=(2/3)(4−2^(3/2))x^(3/2) plus oscillations bounded in absolute value by (4+2^(3/2))(2+γ−log(4π))x^(3/2)+o(x^(3/2)). Thus eventually 0.46 x^(3/2)<D(x)<1.10 x^(3/2). The exact integerization error O(n) is negligible. This proves forward for the stated 2^20.

For the converse, write n_j for the samples, either all integers or consecutive squares. The prime number theorem gives D'(x)=2θ(2x)−4θ(x)=o(x) off the knots; D is continuous and locally piecewise linear. With gap n_(j+1)−n_j=O(sqrt(n_j)), it gives

    d(n_(j+1))−d(n_j) = o(n_j^(3/2)).

The integerization error is O(n_j) and does not change this. At sufficiently large samples Q either stays the same or quadruples, since n_(j+1)/n_j→1, and the absolute drift is <Q/2 with Q the previous modulus. Supposing all observed bits are zero, let b_j be the quotient band floor(d(n_j)/Q(n_j)), which may initially be negative and large in magnitude.

* On a fixed-Q plateau, consecutive allowed bands [bQ,bQ+Q/2) are separated by a forbidden half-band. Drift <Q/2 forces b_j not to change.
* At a jump Q→4Q, the new band k is [4kQ,(4k+2)Q). Given the drift bound, the old band index has to be 4k, 4k+1, or 4k+2. Thus k=floor(b/4), and residue 3 of the old band is impossible.

The infinite jumps now force b=0 eventually: repeated floor division by four sends a nonnegative integer to zero and a negative one to −1, which has residue 3 and cannot make the next jump. This is the extra argument needed for a modular sign test. In particular one cannot assume unconditionally that the discrepancy already lies inside a centered residue window.

We get d(n_j)≥0 eventually, hence D(n_j)≥−O(n_j). Between samples the same PNT drift yields D(x)≥−O(x^(3/2)). The [buffered Landau converse](rh_one_sided_prime_area_mobius_quartic_20261208.md) now gives RH. Briefly, the Mellin transform of D against x^(−s−2) is the prime log Dirichlet series multiplied by (2^(s+1)−4)/(s(s+1)), up to an entire term from the bounded starting range. The multiplier cancels the pole at 1 but cannot cancel any zeta zero with real part strictly between 1/2 and 1; prime powers are analytic in that open right half-plane. Adding K x^(3/2) gives a nonnegative tail and introduces only a real pole at 1/2. Landau's positivity argument precludes nonreal poles to the right of 1/2 in the absence of a real pole there. This proves the reverse implication on the square grid without testing the gaps.

At any fixed n the two doubled readings 2a(2n) and 2a(n) modulo Q determine d modulo Q/2. They leave exactly the highest bit undetermined on the full algebraic space of readings: adding Q/2 to a(2n) changes that bit and neither doubled reading. If r=a(2n) mod (Q/2) and s=4a(n) mod (Q/2), the high bit of d is the XOR of the high bits of a(2n), of 4a(n), and the borrow [r<s]. The borrow and the latter high bit are already public; one further bit is genuinely needed. Minimality concerns these observations, not an assertion that arbitrary pairs of residues are attained by actual primes.

## 3. The 8-by-8 address grid and its three different quotients

Take the six free reverse-chord flags of an order-five tiling, in the archive order 13,14,15,24,25,35, as b_0,...,b_5. Read the three two-bit digits b_(2i)+2 b_(2i+1) (i=0,1,2). Interleave them as an address (u,v) on an 8×8 grid: the even-index flags are u's three bits and the odd-index flags are v's. This is a bijection of *64 sites* with 64 marked tilings, not a bijection of the 2^64 possible boards with tilings. Independently each 8×8 data board has four 4×4 quadrants. One such quadrant stores two triangular order-five word witnesses and four seam bits; it does not, by restriction, determine the other 48 cells. The eight addresses along an axis can be labeled by the eight three-bit order-four tilings, after making a basis choice.

The exact eighth wedge of this discrete square is obtained by reflection u↦7−u, v↦7−v, and interchange of axes. First restrict to a 4×4 quadrant, then take one triangular half including the diagonal. There are ten wedge sites: four diagonal orbits of size four and six off-diagonal orbits of size eight, totaling 64 grid sites. **This is not the ten-node tournament metagraph.** The metagraph is on tournaments of order five up to isomorphism and converse, with a different fiber histogram. Nor are either of these the twenty reports gotten by sorting the three two-bit digits. Those twenty recover the aliquot/base-nine observer in the existing marked schedule. The order-20 multiplicative clock at 41 has an antipodal order-10 quotient, but its equality of count cannot make the wedge and metagraph quotient maps coincide.

There is a new finite discriminator. The pair of observations (wedge position, twenty-report label) has 52 distinct signatures. Including the actual merged tournament node gives 59 signatures on the 64 addresses: 54 singletons and five double fibers:

    (7,52), (11,56), (13,49), (35,44), (54,57).

The exact replay canonically enumerates all vertex relabelings and converse for the node label. The five pair XORs take the three values 51,60,15. Their XOR is zero, so no single affine parity of the six bits can separate every pair: such a parity would have to equal 1 on each of these three differences. Two linear bits (b_0,b_2) suffice. But **one quadratic bit suffices**, for example b_4 XOR (b_1 AND b_5). It separates all five pairs; degree two is minimal among single Boolean-polynomial observers. Thus after these three specified quotient readings the primitive unseen information is one *nonlinear* bit, not an arbitrary missing chord. This is a finite analogue of recovering a mixed carry, not an argument for cancellation among primes.

## 4. The 39 flag and the square-root-of-two half-step

The 39 flag retains prefix incidence on the eight three-bit words: leaves carry weight 1, their parents 3, grandparents 5, and the root 9. The subtotal is 8+12+10+9=39, or 15 prefix nodes plus 24 proper ancestor-of-leaf incidences. That accounts for why one must not confuse 8 leaf words, 16 cells in one quadrant, 39 marked weighted values, or 64 pair addresses. It gives a direct bookkeeping tree for the eight row labels above; the nonlinear distinguishing bit comes from the actual overlapping quotients, not from assigning the 39 weights to primes.

The geometric half-step is literal multiplication by 1+i on Z[i]: it scales lengths by sqrt(2), has index two, and its image consists of lattice pairs with equal parity. Two steps give (1+i)^2=2i, hence an index-four map equivalent to side-doubling with a rotation. Modulo this second power there are four cosets, the same four row/column blocks after a choice of origin. Four half-steps give −4, which is the base-four spacing on length coordinates. This keeps the successive binary branch and the eventual four-way split compatible. It does not make sqrt(2) an integer endomorphism on each coordinate separately, or make the octant quotient commute with all products.

The reusable overlap principle from the arithmetic and finite sides is the same: specify the actual quotient maps, compute the residual ambiguity, then keep the minimum extra data that survives the *next* operation. Here the two doubled prime readings miss a high digit, the 64-site finite system has an explicit mixed bit, and the missing analytic task is proving the bit vanishes eventually, not encoding it.
