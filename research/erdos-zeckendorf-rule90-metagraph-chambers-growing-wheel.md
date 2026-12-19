# Golden carry chambers in Rule 90, marked tournament deletions, and growing wheels

**Proved:** exact number of chamber walls, a two-chamber law at depth 4^k−1, an exact marked tournament realization with a three-vertex unmarked obstruction, and uniform recurrence inside growing two-width congruence sieves. The phase input is the golden rotation, not a model assumed for actual consecutive prime gaps.

This joins the [Zeckendorf–Ferrers carry and two-width archive](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), the [diagonal stripe atlas](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md), the [prior finite-ring tournament winding law](https://github.com/eliottcassidy2000/math/blob/main/research/four-vertex-tournament-rule90-strip-winding.md), and the [Gilbreath half-residue carry](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-rule90-half-residue-gate-carry.md). The archive's [finite fourth-power fold decoder](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-unlabelled-fold-reflection-moment-decoder.md) uses a different fourth-power mechanism; the one here is exactly a dyadic time statement.

## The new wall rule

Let α=(√5−1)/2, B(n)=floor(α(n+1)), and g(x)=[{x}≥1−α]. At x={α(n+1)}, g records B(n+1)−B(n). Let S shift a phase function by α and set h_r=(1+S)^r g with addition over F₂. This is the skewed one-dimensional form of Rule 90, in which one new entry is the XOR of neighboring old entries.

A jump of g occurs at x=0 and x=−α mod 1. For any binary polynomial P, the jumps of P(S)g are therefore exactly the phases x=−jα whose indices occur in (1+z)P(z). Distinct indices never coincide; jumps at the same index cancel in pairs. Thus h_r has exactly 2^popcount(r+1) walls and the same number of open chambers. The walls belong to indices 0,…,r+1, so any interval between successive walls has length at least 1/(3(r+1)). Indeed for nearest integer p to hα, the nonzero integer p²+ph−h² has magnitude at least one. Since |p/h+1+α|<3, this gives ||hα||≥1/(3h).

At r+1=4^k there are just two walls, at 0 and −4^kα, and both values occupy a chamber; the shorter chamber has length at least 4^(−k)/3. In fact **exactly** powers of two give two walls: odd binary exponents work too. Another proof of the two-wall case is to XOR all the successive carries over a block of length 2^m; as integers they telescope to floor(x+2^m α)−floor(x), then reduce mod 2. No assertion of a 2-adic equidistribution of those wall locations is needed.

## An exact finite tournament dictionary, and where it loses the bit

For a board at phase x and depth r, give each ordered edge i<j the edit bit h_r(x+floor((i+j)/2)α). Bit zero keeps the increasing orientation and bit one reverses it. This is a Ferrers diagonal-label rule with the doubled address i+j; under simultaneous index shift i↦i+1, j↦j+1 each address grows by exactly one.

Delete the first or the last vertex, order-relabel each child, and XOR their edge edit masks. The resulting smaller board has phase x and depth r+1 by the shift rule. Thus on labeled boards the pair of deletion maps realizes each automaton step exactly. On the marked triangle 0,1,2 the edit mask is (h_r(x),h_r(x+α),h_r(x+α)); its three-edge parity reads h_r(x) exactly and is invariant under vertex switching of the mask. Yet both possible values always yield a **transitive** three-vertex tournament, since vertex 2 is a source or a sink. Unrooted tournament type has already forgotten the bit. The dictionary works with named edits and ordered deletion, not with an unmarked isomorphism-class quotient.

## Both values survive in a growing two-width sieve

For any positive integer W, prescribe both n mod W=a and B(n) mod W=b. Write n=a+Wj and θ={αj+α(a+1)/W}. Then B(n) mod W=floor(Wθ) and {α(n+1)}={Wθ}. Each open phase chamber J therefore pulls back to an interval (b+J)/W of length |J|/W. Each residue pair has both automaton values in every interval of at most 20 W²(r+1) consecutive natural-number addresses (a loose uniform constant suffices).

Here is an elementary quantitative proof. Dirichlet approximation gives a coprime rotation approximant p/q with 1≤q≤N and |qα−p|≤1/(N+1), by reducing if necessary. The golden lower bound above gives q≥(N+1)/3 (the same bound for non-nearest p is automatic). The first q samples of any translated α-orbit come within 1/(N+1) of a translated uniform q-grid, so every gap is at most 1/q+2/(N+1)≤5/(N+1). Take N=18W(r+1), so an interval of length 1/(3W(r+1)) contains a sample among any N consecutive j. Any block of 20W²(r+1) consecutive n contains enough j in the required progression. This applies to every nonempty survivor set defined by any sieve on the two residues, even when W grows. In particular, at r=4^k−1 no such congruence sieve can force either phase bit throughout that finite window.

## Scope for Gilbreath

In the even tail of the prime-gap triangle, divide by two before reducing modulo two. Absolute differences then obey this same adjacent XOR rule. The theorem supplies a golden tape on which named reads are exact and a whole growing congruence sieve still cannot force the bit. It does not transfer the golden carry tape or its phase recurrence to actual primes. The sign and magnitude data that distinguish the first unsafe cell are still needed, as in the archived half-residue carry calculation.

Integer replay used floor(αn)=floor((floor(√(5n²))−n)/2). It found both bits in all 13,440 checked (r,W,a,b) choices (0≤r≤95, 1≤W≤7), checked the jump-set identity at those 96 depths, and checked the marked-triangle/deletion rule at 1,000 depth/address pairs.
