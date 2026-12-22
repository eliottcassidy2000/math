# A near-isometry of finite box-cover problems into primitive unit CRT packets

Cauchy's [bounded-breadth one-tower packet theorem](https://github.com/eliottcassidy2000/math/blob/b20b5d4d9c440b91520ecf8c15b9a755ff0deec7/research/cauchy-erdos25-bounded-breadth-dual-cover-one-prime-tower.md) leaves simultaneous unbounded towers. The archive already contains a [Carleson-to-2,3 whole-row separation](https://github.com/eliottcassidy2000/math/blob/eb580a826388e344efef26d4290c6515b78fb368/research/erdos25-carleson-transfer-unbounded-guard-ratio-fixed-two-primes.md). Here we upgrade that route to a two-sided, arbitrarily accurate transfer of **every finite fractional cover problem**, show exact preservation of the optimal fractional price under distinct-prime padding, and transfer it to primitive UNIT rows (relevant to Weil's prime-sampled setting). In particular there is no universal effective-cover bound for breadth three with two unbounded towers, even for rows with unit residues and pairwise nondividing moduli.

## 1. Any finite dyadic box problem

In a finite family of dyadic rectangles R in [0,1)^2, let beta_D be their union area, and lambda_D the minimum fractional whole-row cover price by containing dyadic rectangles, priced by area. The finite dual assigns x_R>=0 with sum_(R⊆B) x_R<=|B| for every box B. Its maximum total charge equals lambda_D. All relevant ancestor boxes are finite.

Use the first coordinate's binary digits as the 2-adic prefix. Let D bound the source vertical depth. Choose block length M, Q=3^M, h=(Q−1)/2, theta=2h/Q. Partition the ternary block alphabet into two classes of h words each, and one UNUSED word. For a vertical binary word of length k, retain all h^k concatenations of the assigned block words. The lifted rectangle is the disjoint union of h^k actual 2^a 3^(kM) residue cylinders. This differs from the previous biased two-class transfer: the reserved symbol permits exact fair labels whenever a block is retained.

There are two-sided bounds
    theta^D beta_D <= beta_CRT <= beta_D,
    theta^D lambda_D <= lambda_CRT <= lambda_D.

Union proof: couple every macro-block to an independent fair bit, using its deterministic binary label when retained, and a fresh fair coin on the unused word. Any lifted event implies the source event, so beta_CRT<=beta_D. On the event that the first D blocks are all retained (probability theta^D), the decoded bits are exactly fair, independent of the first coordinate. Hence beta_CRT>=theta^D beta_D.

Primal cover upper bound: lift every source guard B into its component CRT cylinders and assign each the same fractional guard coefficient. Every lifted row piece that was contained in the source guard lies inside exactly one appropriate guard piece. Total cost of the guard pieces is theta^(vertical depth of B)|B|<=|B|. Thus lambda_CRT<=lambda_D.

Dual lower bound: take optimum x_R. Assign theta^D x_R/h^k to each of the h^k pieces from a source R of vertical depth k. For a target CRT guard at a macro-depth e in its ternary coordinate, either its block prefix is unused (no charged descendants), or it decodes to a binary prefix of length e. The fraction of the pieces from any compatible source descendant R that lie in this specific ternary prefix is h^(-e). Thus for the named dyadic ancestor B with matching first-coordinate prefix, its descendant charge is at most
    theta^D h^(-e) sum_(R⊆B) x_R
      <= theta^D h^(-e) |I| 2^(-e)
      = theta^(D-e) |I| Q^(-e) <= mu(guard).
If e>D the charge is zero. For every intermediate ternary digit guard, partition it into descendants at the next macro-boundary. All charged row cylinders have depth a multiple of M, so any charged row inside the partial guard lies in exactly one such descendant. Sum the inequalities for the descendant guards, whose total measure is the original guard's measure. This checks all guard exponents, not just macro-depths. The total dual charge is theta^D lambda_D.

By choosing M large, theta^D approaches one. The two-dimensional fractional cover problem is therefore representable on FIXED distinct prime coordinates 2 and 3 with arbitrarily small relative distortion, in both union mass and optimal price. This does not yet assert distinct moduli; different rectangular positions at the same exponent pair can have equal modulus.

## 2. Private-prime padding preserves the exact fractional optimum

Let a finite packet of core cylinders C_i have union beta and optimal fractional cost lambda. Choose mutually distinct fresh primes, not dividing any core modulus. For each i give C_i a disjoint finite group of fresh primes r and make leaf rows F_(i,r)=C_i intersect {y_r=1 mod r}. Choose enough primes in each group that total outside reciprocal load is at least max(1,log(1/eta)), where 0<eta<1. This uses the divergent prime reciprocal sum and excludes only finitely many primes at each finite stage.

The moduli of all leaf rows are distinct and primitive: each contains one unique private prime absent from every other modulus. The exact properties are
    (1-eta) beta <= beta_leaf <= beta,
    lambda_leaf=lambda.
The measure bounds follow by conditioning on core coordinates: for x in any core choose one containing core by a deterministic priority rule, whose independent private group hits with probability at least 1-eta. The upper bound is inclusion. Every core fractional cover covers the corresponding physical leaves at the same price, so lambda_leaf<=lambda.

For the reverse take optimal core dual charges y_i. The self guard gives y_i<=mu(C_i). Split y_i among its leaves so each charge <=mu(C_i)/r, possible by the group reciprocal load >=1. A divisor guard not involving a private prime contains all or none of each core's leaf group, according to whether it contains the core; its constraint is exactly the core dual constraint. A divisor guard involving any private prime can contain at most its unique owner leaf, so it too obeys its constraint, since a contained leaf has measure <=guard measure. This proves dual feasibility and total charge lambda, hence exact equality.

Thus every finite dyadic LP can be converted to a primitive distinct-modulus CRT packet of breadth at most THREE with near-preserved union and cost. Private padding does not merely maintain a crude lower bound: it preserves the complete optimum value exactly at this stage.

## 3. Unit-Haar version

Use the Haar measure on the product of p-adic unit groups, charging a unit divisor cylinder a mod d by 1/phi(d). First restrict to x=1 mod 6, a unit chart of mass 1/2, and encode the first coordinate with the digits of (x−1)/2 in Z_2 and the second with the digits of (x−1)/3 in Z_3. Conditional on this chart these coordinates are independent Haar digits. An arithmetic guard inside the chart is a product-prefix condition; a guard coarser than the chart can be intersected with it without increasing its cost or losing any row it covers. The previous transfer therefore works with all weights and union mass scaled by the chart mass. All core residues are units.

In the private padding use unit residue 1 and row price mu(C_i)/(r−1). The independent conditional hit probability is now 1/(r−1), whose reciprocal-prime-factor sum still diverges, so the same proof gives lambda_leaf=lambda and (1-eta) beta<=beta_leaf<=beta. This constructs primitive, pairwise distinct, unit-residue moduli 2^a 3^b r with unbounded fractional cover/Haar distortion even on the reduced-residue measure relevant to prime sampling. No prime density counterexample is claimed.

## 4. Consequence: the multi-tower gap is real

Carleson's finite dyadic rectangle families have bounded cost per containing box when their own areas are used as dual charges, but their total area divided by union area is arbitrarily large after normalization. See the explicit family described in the opening of [Blasco–Pott, Carleson's counterexample and a scale of Lorentz–BMO spaces on the bitorus](https://www.uv.es/oblasco/Investigacion/CHA/SandraMRL.pdf), and the box-versus-union formulation in [Mozolyako–Psaromiligkos–Volberg, section 2](https://arxiv.org/pdf/1906.11145#page=2). Scaling those charges by the box bound gives lambda_D/beta_D arbitrarily large. By sections 1–3, so does lambda_leaf/beta_leaf for primitive distinct-modulus packets with only two potentially repeated-prime coordinates and one squarefree private factor.

This explicitly distinguishes Cauchy's one-tower positive theorem from the two-tower obstruction. The prior archive's whole-row guard separation predicted this barrier; the new result gives exact LP preservation at the distinct-modulus step, arbitrary small transfer loss for the underlying finite problems, and the unit-Haar version. Whole-row fractional price cannot prove the unrestricted packet comparison; Littlewood/Shannon's direct harmonic method is a promising alternative under actual common-shift geometry. None of these finite packet obstructions is a failure of integer #25 or of uniform prime sampling itself.

## Three historical mechanisms

- [Reflected Farey binary/ternary prefix code](https://github.com/eliottcassidy2000/math/commit/893e418291c7d165b4e278922cb541ceb4e6d47e) distinguishes a coded branch from a genuine ternary group action; the unused ternary block is needed here to preserve fair binary labels on the retained region.
- [Fixed-order ternary address selection after arbitrary prefix](https://github.com/eliottcassidy2000/math/commit/fdad2b6688e29c185f974c231b5d5541ddd8de83) enforces prefix legality at a controlled scale. The present proof is exact even for guards at intermediate ternary digits, rather than simply at completed blocks.
- [Fermat Rule90 ternary digit rank and binary weight](https://github.com/eliottcassidy2000/math/commit/cb1c69e87fcc82d3ce1bce211996598bf607fcd9) keeps the two coordinate/time registers separate. Here core coordinates are independent while the private prime serves only to make the physical row distinct; the optimum is invariant under that named padding operation.

Status: exact finite obstruction to universal two-tower fractional-cover distortion, not a counterexample to Erdős #25.
