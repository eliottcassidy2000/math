# Three to five on a plane; twenty-seven on two record ledgers

This builds on [the fold ledger](three_to_five_universal_fold_ledger_20261208.md), [the exact restricted planar (5,3) work](planar_jc48_sep08_five_three.md), [the mod-19 unit-distance model](hadwiger_nelson_mod19_tournament_20261208.md), [Berggren and the three-step Collatz cylinder](rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), and [the Ramanujan record](ramanujan_omission_pisano_19_20261204/README.md).

## 1. Planar Jacobian: three directions can lie; five form a certificate

Over R or C take a binary quartic H and F(x,y)=(x+H_y,y−H_x). Then div(H_y,−H_x)=0 identically and det DF=1+det Hess H, a binary quartic defect. Any five distinct projective directions where the map has Jacobian 1 along the ray force the entire homogeneous defect to vanish. This is simply the degree bound for a nonzero binary quartic. One can choose three old directions 0,1,∞ and the extra reciprocal pair r,1/r; under inversion this is precisely the fixed-one/two-pair Platonic register. This does not apply as stated to an unbounded-degree mixed polynomial map.

Sharpness even in this Hamiltonian family: take H=x^4+4x³y+6x²y²−4xy³+y^4. Direct Hessian gives

    det DF−1=−576 xy(x²+xy−y²).

It vanishes on four distinct real directions, including the two golden slopes. Thus even four successful but specially chosen readings can be false. For the exact three standard anchors, H=9x^4−12x³y+6x²y²−12xy³+9y^4 gives −6912 xy(x−y)². In each example the determinant is not everywhere constant, so these are false directional positives, not Keller counterexamples.

Vanishing in the actual homogeneous sector forces a shear. Write H=y^d h(x/y) with d=4. The Hessian identity reduces to d h h''−(d−1)(h')²=0. A finite root of multiplicity r in h forces r=d by comparing lowest coefficients; if there are no roots h is constant. Hence H is a scalar times a d-th power of a linear form, allowing the root at infinity in the constant case. The resulting vector field is along a fixed line and the linear form is unaltered by it, so negating the nonlinear part gives the inverse. The same proof works for any homogeneous Hamiltonian potential in characteristic zero with a suitable number of directions. The archived (5,3) boundary work addressed orders at infinity on a specified surface, a different meaning of (5,3). Neither result supplies control of mixed degree boundary branches required for the general planar Jacobian conjecture.

## 2. Hadwiger–Nelson: a phase can force a sixth color in the finite model

Keep the triangular-lattice quotient G19 on F19, adjacency by U=<8>={1,8,7,18,11,12}. The unmarked graph has chromatic number five (old independence count). Ask for a coloring equivariant for rotation by 8, allowing *any* induced permutation of the palette. The exact new minimum is six, rather than the previous seven obtained if the palette is required to contain a **free six-cycle**.

The nonzero sites are 1U,2U,4U. A site in 2U is adjacent to its 8²-rotate, so its color orbit must have period 3 or 6. A site in 4U is adjacent to its 8³-rotate, so its color orbit must have period 2 or 6. The zero color must be fixed. If one of the moving orbits uses period 6, this already needs seven colors; otherwise the required 3 and 2 cycles are disjoint and need six in total. Equality is explicit. On U assign j mod 3 to 8^j; on 2U assign j+1 mod 3 to 2·8^j, using the SAME three colors. On 4U use a separate j mod 2 pair. Color zero separately. Internal contact shifts for the three source rails are ±1,±2,3 respectively, and between U and 2U the only contact shift is 0, which the offset rules out. Other cross-rail colors can't coincide. Thus the sixth slot is caused by simultaneously preserving a binary and a ternary rotation, not by an arbitrary refinement of a palette.

The Platonic duality palette can encode the two exchanged pairs under an involution, but cannot carry this full C6 return with only five colors. This is a finite quotient statement. G19 includes wraparound contacts not simultaneously realizable at unit distance in the plane; see the [old quotient obstruction](hadwiger_nelson_mod19_tournament_20261208.md). It supplies no lower bound on the plane by itself. The separate [five-color exclusion for the plane](https://github.com/openai/math/blob/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026/build/sections/introduction.tex) uses physical unit-distance constraints.

## 3. Twenty-seven: three choices composing on two coordinates, or three digits erased

Berggren acts by 2×2 unimodular operations on Euclid's two-parameter primitive seed (m,n)=(2,1):

    A:(m,n)→(2m−n,m), B:(m,n)→(2m+n,m), C:(m,n)→(m+2n,n).

There are 27 distinct depth-three descendants over the integers. Their reduction to the projective parameter line mod 27 has **21** occupied slopes, not 27. The six doubletons are AAA/CCC, ABB/BBC, AAC/CCA, ABC/BBB, BCA/CBB, BCB/CBA; the other fifteen slopes are singles. The full projective line has 36 slopes (27 in one chart with n a unit; 9 in the reciprocal chart with n a multiple of 3 and m a unit). Thus 27 words is a literal ternary-tree count in two coordinates, but not an identification with all 27 residues of Collatz. To replay, use m/n mod 27 when n is a unit, otherwise n/m in the reciprocal chart, keeping the chart as a mark.

The actual 27 Collatz orbit starts with odd-to-odd exponents (1,2,1):

    27→41→31→47,
    27+32k → 47+54k   (three odd steps).

The single binary legality class follows by enforcing exact divisions by 2,4,2. Its first 27 starts run through every residue mod 27 and all finish at 20 mod 27. Mod 81 there are three outcomes, separated by 27, so one more ternary digit resolves a genuine remaining phase. This is the sharp contrast: each Berggren generator is invertible on the two-coordinate clock, while a legal three-odd-word Collatz chart has slope 27/16 and wipes out three ternary digits. The two Collatz counters in the real size ledger are odd steps and halvings, not two spatial dimensions of an integer. For standard uncombined Collatz at 27 the full counters are 41 and 70, with total 111 and peak 9232. Count and arrangement remain separate; the exponent budget alone does not determine that peak or prove descent.

## 4. Records: deterministic padding can win one ledger, not the other

Let s(n) be total steps to 1 when known, and M(n) the maximum before then. At 27, both the raw length and excursion height set records; it also sets records for s(n)/log2(n) and M(n)/n among n≥2 at that point. The normalized comparisons can be checked by exact integer power comparisons rather than rounded logarithms. The length record before it was (25,23) and the height record before it was (15,160). The next length record, 54, is just one initial halving followed by the 27 trail: s(54)=112, M(54)=9232. In general doubling preserves the odd-step count, and

    s(2n)/log2(2n) = (s(n)+1)/(log2(n)+1).

If the original ratio exceeds 1, padding with halving moves the density strictly down toward 1 while making raw length longer. This is a formal record fork. The subsequent 73 yields raw length 115, peak 9232 and 42 odd steps but does not actually hit 27. So raw ties in excursion also do not imply the same marked orbit. Direct replay for this section is simply iterate x↦3x+1 for odd x and x↦x/2 for even x to the first 1 for each n≤73.

Compare divisor count and abundancy. For multiplying by a prime already present to exponent a, the raw divisor multiplier is (a+2)/(a+1), while the abundancy increment on that prime's local factor is p^(−a−1). They favor different allocations. The first 19 shared records reach 5040; the next strict divisor record is 7560 while the next superabundant one is 10080. Specifically abundancies of 5040 and 7560 are 403/105 and 80/21 despite divisor counts 60 and 64. The other 19 marker, 293318625600, is not the 19th shared entry: it is the separate old omitted divisor record, with 5040 divisors and a least-address move that drops 23. Like 54, it shows why tracking just one score can mislead; unlike 54, its exact omission mechanism was a missing prime-support move, not deterministic padding. The old finite model does not assert Ramanujan's historical motive.

The test across the four examples: add the missing marked reading rather than just another scalar. It is an extra projective direction in the Jacobian, a permutation of the color labels in the quotient, a ternary digit after a Collatz word, and a second objective for candidate records.
