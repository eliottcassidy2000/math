# Monogenicity in degrees 3, 4, and 5: where the resolvent transfer breaks

2026-11-28. A common question in all three degrees is whether one integral element separates the embeddings with **unit index**. Cubics read this directly as a binary cubic equation. Quartics compress it to a cubic resolvent **without losing a discriminant factor**, but an additional quadratic lift remains. The quintic's natural six-sheet resolvent changes the number of colliding sheets. In fact the globally monogenic quintic \(x^5-x-5\) has a sextic resolvent field that is **not even locally monogenic at 5**. This is a concrete barrier to transplanting the quartic proof, not a density theorem for quintics.

## 1. One invariant and three different lifting problems

For an integral basis of an order \(A\), the determinant of the columns \(1,\alpha,\ldots,\alpha^{n-1}\) is its signed index form \(I_A(\alpha)\). Translation by an integer has no effect. Its degree is \(\binom n2\) in \(n-1\) coordinates. Over the splitting field it is a Vandermonde in the conjugates of \(\alpha\), divided by the orientation of the integral basis. Absolute value 1 is a power basis. Thus in degrees 3, 4, and 5 the basic equations are degree \(3,6,10\) respectively. This is generation as a **ring**, not the primitive element theorem over \(\mathbb Q\), nor generation of an ideal as a module.

- **Cubic:** the Delone–Faddeev binary cubic form is the index form up to choice of sign. Every cubic ring is binary, but to move its projective presentation into one affine coordinate, the binary form must represent 1 up to sign. The [Alpöge–Bhargava–Shnidman cubic theorem](https://arxiv.org/abs/2011.01186) gives a positive proportion of failures even with fixed-sign local solvability.
- **Quartic:** [Wood's correspondence](https://arxiv.org/abs/1007.5501) identifies binary quartic presentations with quartic rings equipped with a monogenized cubic resolvent. In the quartic parametrization by ternary quadrics \(Q_1,Q_2\), the index form, up to signs/orientation conventions, is \(I_3(Q_1,Q_2)\) for the cubic resolvent index form \(I_3\); see §3 of the [attached ABS quartic paper](https://arxiv.org/abs/2107.05514). To obtain a quartic power basis, one needs a cubic unit point **and its lift through the two quadrics**. Failure at the resolvent can already exclude a binary presentation in the cases used in the paper; success there is not a quartic power basis. The attachment proves positive-proportion global failures at both the monogenic and the binary levels, despite the corresponding oriented local solvability, in every quartic signature.
- **Quintic:** the integral parametrization in [Bhargava's Higher Composition Laws IV](https://annals.math.princeton.edu/2008/167-1/p02) uses four alternating \(5\times5\) matrices and a sextic resolvent. It does not give a cubic-type unit equation on a smaller affine space. In Bhargava's normalization the sextic resolvent lattice has discriminant \((16\operatorname{Disc}(A))^3\); the ring of integers of the sextic *field* need not be that lattice. The computations below concern the maximal orders of the quintic and sextic fields, not an identification of these two integral lattices.

The determinant condition \(I_A(\alpha)\in\mathbb Z_p^\times\) means *locally generated as a ring*. The stronger ABS condition requires the **same** sign of \(1\) to be represented in every \(\mathbb Z_p\). The latter implies the former; the unramified calculation below concerns the former.

## 2. The geometric reason quartic and quintic transfer differ

For four conjugates \(\alpha_i\), take the three pairing values \(\alpha_1\alpha_2+\alpha_3\alpha_4\), \(\alpha_1\alpha_3+\alpha_2\alpha_4\), and \(\alpha_1\alpha_4+\alpha_2\alpha_3\). Every difference factors into two root differences, for example \((\alpha_1-\alpha_4)(\alpha_2-\alpha_3)\). Multiplying the three differences uses each pair once. Thus the cubic polynomial of the pairing values has **the original polynomial discriminant**. Equivalently a transposition leaves one pairing fixed and exchanges just two.

For five conjugates, the six sheets are the six partitions of the ten undirected edges of \(K_5\) into two complementary pentagons. The stabilizer of one partition in \(S_5\) is \(\operatorname{AGL}_1(\mathbb F_5)\): label vertices by \(\mathbb F_5\) and use step classes \(\{\pm1\}\) and \(\{\pm2\}\). The affine maps preserve or exchange the cycles, and their order 20 is exactly \(120/6\). A transposition is in no such stabilizer. It exchanges **three** pairs of sheets.

Here is a direct invariant consequence. For any six polynomial readings \(\theta_i\) of the five roots, with integer coefficients and equivariant in those six sheets, the polynomial discriminant of their sextic satisfies
\[
\operatorname{Disc}\!\left(\prod_{i=1}^6(t-\theta_i)\right)
=\operatorname{Disc}\!\left(\prod_{j=1}^5(t-\alpha_j)\right)^3\,Q^2
\]
for a symmetric integral polynomial \(Q\) in the five roots. Indeed on \(\alpha_j=\alpha_k\), the corresponding transposition forces its three swapped pairs of readings to agree. The unsquared Vandermonde of the readings is divisible by \((\alpha_j-\alpha_k)^3\) for every pair; these linear factors are relatively prime as irreducibles. The sign of the six-sheet permutation equals the original sign, since a transposition acts by three swaps. Dividing by the original Vandermonde cubed therefore gives an integral symmetric polynomial, then square. This proves a barrier to an equal-discriminant polynomial resolvent independently of the choice of polynomial reading.

The same incidence is visible in the earlier [24 regular five-vertex tournaments](../chanpak_decimal_centered_cube_20261128): orient either way on each of the two pentagons to make a regular tournament. The four orientations form one orbit of the stabilizer modulo translations (multiply by 2 mod 5 to cycle them). Their 24 ordered orientation choices map bijectively to the 24 regular labeled tournaments: they form a single \(S_5\)-orbit, and the image already has size 24 by the carousel stabilizer. Forgetting the orientations gives precisely the six resolvent sheets. This counts sheets; it makes no claim about Hamiltonian paths representing index forms.

## 3. A complete unramified affine comparison

At an unramified prime write the reduction algebra as \(\prod_f\mathbb F_{p^f}^{m_f}\), with a factor for each residue-degree cycle. A single generator exists iff, for each \(f\), \(m_f\) does not exceed the number \(N_f(p)\) of monic irreducible polynomials of degree \(f\) over \(\mathbb F_p\): each component must have a primitive generator and their minimal polynomials must be distinct for CRT to separate the components. Conversely choose the distinct polynomials and such roots. Any lift of the resulting generator to the unramified order has an invertible power-basis determinant by reduction modulo \(p\). For the **unoriented projective** embedding the same capacity test has \(p+1\) rather than \(p\) in degree 1, because of the point at infinity. For sufficiency lift the same distinct finite polynomials on the affine chart and, if needed, the extra degree-one factor at infinity. The closed images are disjoint over \(\mathbb Z_p\) since their reductions are disjoint. This extra slot is geometric; it does not guarantee a chosen orientation.

Compute the six-sheet action on all seven types:

| Quintic type | Sextic type | Tame discriminant exponents (5,6), if this type generates inertia |
|---|---|---|
| \(1^5\) | \(1^6\) | (0,0) |
| \(2\,1^3\) | \(2^3\) | (1,3) |
| \(2^2\,1\) | \(2^2\,1^2\) | (2,2) |
| \(3\,1^2\) | \(3^2\) | (2,4) |
| \(3\,2\) | \(6\) | (3,5) |
| \(4\,1\) | \(4\,1^2\) | (3,3) |
| \(5\) | \(5\,1\) | (4,4) |

One can read the fixed-point column from the number of elements of each type in the order-20 stabilizer, and distinguish lengths by taking powers. The tame field discriminant exponent is the number of sheets minus the number of inertia cycles. For unramified Frobenius, instead apply the capacity test to the same cycle types. At \(p=2\) both fields fail on exactly \(1^5,2\,1^3,2^2\,1\) in the quintic column (\(N_2(2)=1,N_3(2)=2\)). At \(3\) both fail only on \(1^5\); in particular the three quadratic sextic factors at a transposition fit exactly since \(N_2(3)=3\). At \(5\) all quintic types fit, but the sextic fails at \(1^6\). At \(p\ge7\) all types fit on both sides. Therefore the **only unramified disagreement** in local affine generation is the completely split prime 5. Its sextic reduction admits the projective presentation but not the affine one, since \(\mathbb P^1(\mathbb F_5)\) supplies precisely six points.

For comparison, a degree-three étale reduction has an affine failure only at a completely split prime 2; a degree-four one can additionally fail for \(2^2\) at 2 and \(1^4\) at 3. Those are finite-field packing barriers, not the global obstructions in the ABS papers.

## 4. An explicit quintic whose obstruction appears only after taking the resolvent at 5

Let \(f(x)=x^5-x-5\). It is irreducible mod 3 (no linear or irreducible quadratic factor). Mod 2 it has distinct irreducible factors \(x^2+x+1\) and \(x^3+x^2+1\). Its Galois group is transitive of prime degree, hence primitive; the mod-2 permutation has type \((2)(3)\), whose cube is a transposition. A primitive group with a transposition is \(S_5\): the graph of conjugates of that transposition has components forming blocks, so is connected, and its edge transpositions generate \(S_5\).

Its polynomial discriminant \(5^9-4^4=239\cdot8171\) is squarefree, so the root gives a global power basis. Mod 5 we have \(x^5-x\), hence the quintic splits completely and is unramified. The sextic field defined by the complementary-pentagon stabilizer also splits completely there, with reduction \(\mathbb F_5^6\), so its maximal order is not locally monogenic at 5. This rules out a direct quintic counterpart of the quartic implication “monogenic input forces monogenic resolvent.” It does not rule out a different marked resolvent construction or prove any quintic density result.

Run python3 replay.py for the seven cycle transfers, the affine and projective capacity comparisons, the tournament orbit, and exact checks of the quintic example (SymPy is used for its polynomial arithmetic).
