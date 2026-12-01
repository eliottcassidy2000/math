# The −7, 5, −1 cycle, the discriminant 33, and two Collatz words

**2026-12-01.** Follows the [33 cyclotomic atlas](../thirty_three_cyclotomic_archive_20261201/README.md), the [old numerator-cycle and metagraph comparison](../quadratic_2916_odd_pair_triangles_n4_20261102.md), and the [repo's one-out-edge systems](../collatz_one_out_edge_systems_20260930.md). The new connections are exact coordinate changes and binary itinerary correspondences, not a claim about new integer Collatz cycles.

## 1. The old cycle already contains the quintic period's field

Under \(u=4x\), the map \(x\mapsto x^2-29/16\) becomes \(u\mapsto(u^2-29)/4\). Its specified numerator cycle is
\[
 -7\longmapsto5\longmapsto-1\longmapsto-7.
\]
The cubic with those three roots is \(U^3+3U^2-33U-35\); in particular **33 is minus its pairwise-product sum**, independently of the field calculation. Among odd integer numerators the bounded set is exactly \(\{\pm1,\pm3,\pm5,\pm7\}\). Those eight points give the inherited \(8\to4\to3\) diagram, and \((u^2-29)/4>|u|\) for \(|u|\ge9\) gives escape outside it. This is a real bounded-orbit statement for integer numerators; it does not exhaust the 2-adic points.

Now change coordinates to \(y=(u-1)/2=2x-\tfrac12\). The map is
\[
 L_4(y)=\frac{y(y+1)}2-4.
\]
The cycle is \((-4,2,-1)\), so this is a literal **triangular-number recurrence with a constant subtraction**, not just a comparison with polygonal numbers. The fixed-point equation is \(y^2-y-8=0\), with solutions \((1\pm\sqrt{33})/2\). These are **the Gaussian periods \(\eta\) and \(1-\eta\)** from the previous cyclotomic calculation: the same two numbers that occur in the coefficients of the quintic with roots the primitive 33rd-root inverse traces. The old quadratic map's three-cycle is rational, but its *fixed points* generate the field of the old [quadratic six-cycle](https://arxiv.org/abs/0803.2836) for the different parameter \(-71/48\).

The earlier dyadic square-sum family extends this observation. For \(j\ge2\), set \(b=2^{2j-4}\) in \(L_b(y)=y(y+1)/2-b\). Its fixed-point discriminant \(1+8b=2^{2j-1}+1\) is exactly the first order at which square root \(2^j\) appears in the square-sum graph, and the order of the norm-one torus over \(\mathbb F_{2^{2j-1}}\). Thus the shared sequence \(9,33,129,\ldots\) is now also a sequence of **fixed-point discriminants**. The two-quintic phenomenon in the \(33\) case used the extra fact that doubling has index two in the unit group; a shared discriminant does not give that splitting automatically for every \(j\).

## 2. The triangular maps and divided Collatz read the same binary clock

For any \(b\in\mathbb Z_2\) the two inverse branches of \(L_b\), with specified input parity, exist on all \(\mathbb Z_2\). Solving \(L_b(y)=v\) gives discriminant \(1+8(v+b)\), a square in \(\mathbb Z_2\), and roots \((-1\pm\sqrt{1+8(v+b)})/2\) of opposite parity. On one parity class,
\[
 L_b(y)-L_b(z)=(y-z)(y+z+1)/2,
\]
which decreases the valuation by exactly one. Hence each inverse branch is a contraction by a factor two, and the nested inverse maps assign a unique starting point to every infinite parity word. The forward map shifts that word. Divided Collatz \(T(x)=x/2\) on evens and \((3x+1)/2\) on odds has the analogous inverse branches \(2v,(2v-1)/3\). The shared coding gives a conjugacy on \(\mathbb Z_2\), in the sense of the [Bernstein–Lagarias parity map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf); it does not say the conjugacy preserves ordinary integers or signs. This is the same type of information retained by the repo's [fixed-board tournament parity selector](../prime_quotient_reciprocity_squares_20261201/README.md).

There is an exact perturbation law for the two triangular parameters. If \(b\ne b'\) and \(y,y'\) read the same infinite word in the two maps, then
\[
 v_2(y-y')=1+v_2(b-b').
\]
For one backward step with matching parity, the numerator identity reads
\[
 (y-y')(y+y'+1)/2=(b-b')+(v-v').
\]
Start two finite backward iterations with the same terminal value. If the right-hand tail difference has valuation at least \(1+v_2(b-b')\), the valuation of the sum is exactly \(v_2(b-b')\); the odd factor on the left gives the assertion at the next backward step. It persists in the limit. In the same coordinate \(y=2x-\tfrac12\), the old \(-71/48\) map has \(b'=10/3\). The difference \(4-10/3=2/3\) therefore has \(v_2=1\), so **every matched starting point differs by 4 modulo 8**. In terms of \(u=4x\), the shift is 8 modulo 16. This does not turn a three-cycle into a six-cycle: by construction the word's minimal period is preserved.

## 3. Period three and period six are separated by exact denominator cancellation

The numerator orbit \((-7,5,-1)\) has triangular coordinates \((-4,2,-1)\) with parity word \(\overline{001}\). Its divided-Collatz counterpart, using parity of the numerator for odd denominators, is
\[
 4/5\longmapsto2/5\longmapsto1/5\longmapsto4/5 .
\]
For the \(-71/48\) six-cycle, choose the 2-adic embedding with \(\sqrt{33}\equiv1\bmod4\). The [six explicit points](../thirty_three_cyclotomic_archive_20261201/README.md) have \(y=2x-\tfrac12\) itinerary \(100001\), a rotation of \(\overline{110000}\). The other quadratic embedding shifts by three, rather than changing the necklace. Its divided-Collatz counterpart in the \(110000\) phase is
\[
 1/11\longmapsto7/11\longmapsto16/11\longmapsto8/11
 \longmapsto4/11\longmapsto2/11\longmapsto1/11.
\]

The common mechanism is more precise than sharing a short cycle. For a binary word of length \(m\) with ones at positions \(0,a\) and zeros elsewhere, the Collatz composition is
\[
 T_{\rm word}(z)=\frac{9z+3+2^a}{2^m}.
\]
The fixed starting value is \((3+2^a)/(2^m-9)\). It is a legal parity point by the inverse-branch construction (or by direct substitution for these examples). At length six there are three necklaces, corresponding to cyclic distances \(1,2,3\) between the ones. All have the same multiplier \(9/64\) and denominator before reduction \(55=5\cdot11\), but the numerator tells them apart:

| Placement | Word in an odd-start phase | Fixed value | Minimal period |
|---|---|---|---:|
| Adjacent | \(110000\) | \(5/55=1/11\) | 6 |
| Separated by one zero | \(101000\) | \(7/55\) | 6 |
| Opposite | \(100100\) | \(11/55=1/5\) | 3 |

Thus **the old six-cycle singles out the factor 11; the old \(-7,5,-1\) three-cycle singles out the other factor 5**. Placing the ones in between cancels neither. This is the same kind of distinction the repo's [Farey/Collatz residue repairs](../farey_collatz_residue_repairs_20261201/README.md) emphasize: the slope alone does not determine the exact return. More generally opposite ones at \(a=m/2\) for even \(m\) cancel the factor \(2^{m/2}+3\), and a pair of adjacent ones cancels 5 exactly when \(m\equiv2\bmod4\). The 11 in the six-step return is a factor in 33, but the wheel formula and the cyclotomic fixed-field argument are different proofs and no numeric orbit map between them is claimed.

Run `node replay.js` for the two cycles, finite itinerary bijections through depth 11, the mod-8 perturbation, and all three six-step placements. These are rational/2-adic comparisons and do not resolve Collatz, the classification of quadratic rational cycles, or an absolute Chan–Pak target.
