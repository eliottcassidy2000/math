# What the marked Paley–Golay pair retains: Moore, Apéry, and the K3 handoff

## 1. An exact reconstruction theorem, and an exact symmetry lost

Let A be the binary adjacency matrix of the Paley tournament on F_23, with i→j iff j−i is a nonzero square. Over the integers AAᵀ=AᵀA=6I+5J. Over F₂, A+Aᵀ=I+J, AJ=JA=J, and A²=A (multiply the first relation by A and use AAᵀ=J). The even subspace U=1^⊥ in length 23 is 22-dimensional and symplectic for the ordinary dot product. A and Aᵀ are complementary adjoint projectors on U, each with image an 11-dimensional totally isotropic subspace. The two images are transverse.

Extend each column of A (respectively Aᵀ) by a 1 at ∞ and span. The two length-24 codes C+, C− are the two extended quadratic-residue Golay codes. Direct enumeration in the replay gives dimension 12 on each side, weights (0,8,12,16,24) with counts (1,759,2576,759,1), and their intersection is just the span of the all-one word. The ∞=0 slices puncture to the two transverse images in U. Conversely those two slices determine A uniquely: project onto the first along the second, and set A1=1. Consequently **an ordered pair of Golay codes and one named point recover the Paley orientation**. Forgetting the order recovers the tournament only up to reversal. For a small control the same construction at seven gives the two [8,4,4] extended Hamming codes (14 weight-four words each).

This gives the group precisely. The extended QR codes are invariant under [PSL₂(23)](https://digitalcommons.mtu.edu/math-fp/71/), giving 6,072 common permutations acting transitively on the coordinates. A permutation fixing ∞ and both ordered codes preserves the Paley tournament. Its group is the 23:11 affine square group: it is transitive of prime degree, cannot be doubly transitive, hence is affine by [Burnside's theorem in Müller's form](https://arxiv.org/abs/math/0310200), and only square multipliers preserve arrows. Therefore the common group is exactly PSL₂(23), by the upper bound 24·253. A nonsquare multiplier exchanges C+ and C−, so their unordered stabilizer is PGL₂(23), of order 12,144. Keeping just one code gives [M24](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M24G1-p24B0). These are three different observables, not three names for the same symmetry.

Projective translations by a square or nonsquare register different order-23 orientations, but both have cycle shape 1·23 and the same eta-product η(τ)η(23τ). Their lost sign is read by the original arc 0→a. The scalar product has the separate exact congruence Δ(τ)≡η(τ)η(23τ) mod 23, immediately from (1−q^m)^23≡1−q^(23m). For 15A/B, the ATLAS cycle shape is literally **1 | 3+5+15**. Neither 15 nor 5 occurs in PGL₂(23): semisimple orders divide 22 or 24; unipotent nonidentity order is 23. Thus that old triple only appears after dropping the second code.

There is also a precise sequel to the earlier Ramanujan note. PGL₂(23) on 24 points has 276 split involutions, one for each unordered pair of fixed points. It has 2,024 24-cycles: 253 nonsplit tori (one for each conjugate pair of nonrational projective points over F_(23²)) and φ(24)=8 generators per torus. Therefore the magnitudes 24, 276, 2,024 in the first odd Weber factor (1−q)^24 also count points, split involutions, and full cycles in this specific group. At the next odd factor another 24 contributes to the Weber coefficient −2,048. This is not an equivariant identification of 24-cycles with triples: the former have four conjugacy classes of size 506 and the latter a single orbit by sharp 3-transitivity.

## 2. The Moore version is symplectic in the opposite way

A rooted diameter-two Moore graph of degree d has root, d branches, and d−1 descendants per branch. Root plus first layer are the d+1 slots of a d-simplex. Naming each branch's descendants by the other branch names gives d(d−1)=2·binom(d,2) slots, two staircase presentations on d+1 tournament vertices, one for each triangle of the off-diagonal board. This is an exact dimension and coordinate count, not a canonical assignment of descendant names; the matching constraints between branches are extra.

Let B be its adjacency matrix, n=d²+1, and take odd d. Over F₂ the Moore relation is B²+B=J and B1=1. On U=1^⊥, B is idempotent; on W=U/〈1〉 it is a self-adjoint projector. Unlike the Paley projectors, its two images on W are **orthogonal nondegenerate symplectic summands**, not isotropic sheets. From the mod-two reduction of the integral characteristic polynomial the splits are

| d | n | odd-eigenvalue summand on W | even-eigenvalue summand on W |
|---:|---:|---:|---:|
| 3 | 10 | 4 | 4 |
| 7 | 50 | 20 | 28 |
| 57 (conditional) | 3250 | 1728 | 1520 |

For 57, the rational eigenvalues (57,7,−8) have multiplicities (1,1729,1520). The odd block loses two dimensions (even-weight restriction then quotient), while the even block loses none. The appearance of 1728=12³, the square-lattice j-value, is an exact count coincidence, not a constructed elliptic curve.

There is an actual quadratic comparison with Kervaire theory. The raw even-word refinement q(x)=wt(x)/2 mod 2 does not descend through 1: wt(1)/2=n/2 is odd. A root r repairs it, giving q_r([x])=wt(x)/2+x_r. Its polar form is the dot product and its total Arf invariant is zero: use the representative x_r=0 and the signed binomial sum Re(1+i)^(d²)=+2^((d²−1)/2), since d²≡1 mod 8. For both spectral summands the Arf invariant is **independent of the chosen root**, even without transitivity. Indeed for any even vertex set x let e(x) be its number of induced edges modulo two. Counting row overlaps mod 4 gives

    wt(Bx)/2 = e(x) mod 2,
    q_r(B[x]) = e(x)+(Bx)_r.

For the first equality, wt(Bx)≡d·wt(x)−2Σ_(i<j)(B²)_ij x_i x_j mod4; use (B²)_ij=1−B_ij and binom(wt(x),2)≡wt(x)/2. Switching from r to s adds the dot product with e_r+e_s. On the B-image its representing vector is the B-projection of [e_r+e_s], which has q_r= B_rs+B_rs=0. The complementary projection also has q_r=0 by orthogonality and q_r(e_r+e_s)=0. Hence neither Arf invariant changes. The Petersen and Hoffman–Singleton examples have split Arf (0,0), directly replayed.

For the hypothetical graph, the signed excess of odd induced vertex sets with an even number of edges is exactly

    Σ_(|S| odd) (−1)^e(S) = ± 2^2385.

To see this, translating even sets by e_r identifies the sum with Σ_(x even)(−1)^q_r(B[x]). The map U→im(B|W) has 1728-dimensional image and fibers of size 2^(3249−1728); the symplectic Gauss sum contributes ±2^864. Thus the sign is a precise root-independent test to add to branch charts. It is not currently an exclusion of degree 57. The quadratic/Arf language is genuinely the same kind of invariant used in the framed Kervaire problem; no manifold is produced by these matrices.

## 3. Apéry and CHL: two exact eta handoffs at different levels

The [ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M24G1-p24B0) identifies 4A's shape as 2⁴4⁴. Its product f₈=η(2τ)^4η(4τ)^4 is exactly the form in [Ahlgren–Ono's Apéry supercongruence](https://doi.org/10.1515/crll.2000.004): if A_n=Σ_k binom(n,k)^2 binom(n+k,k)^2 then A_((p−1)/2)≡[q^p]f₈ mod p² at odd primes. At the **Paley prime 23** the index is 11 and the trace is exactly **−56**; A_11≡473≡−56 mod529. This puts 23,11,56 in one actual formula, not just in three counts. At prime 7 that coefficient is 24. The script verifies coefficients and congruences through 79.

A second, independent bridge uses class 6A of shape 1²2²3²6². In [Beukers' level-six Apéry parametrization](https://www.math.ru.nl/~zudilin/zw/Beukers-Asterisque1987.pdf), set

    t = (η(τ)η(6τ)/(η(2τ)η(3τ)))^12
    F = η(2τ)^7 η(3τ)^7 /(η(τ)^5 η(6τ)^5) = Σ A_n t^n.

Then tF²=η(τ)^2η(2τ)^2η(3τ)^2η(6τ)^2 by adding four exponents. This is the 6A product in the [Mathieu/CHL modular-form dictionary](https://arxiv.org/abs/1804.06677), not the weight-four level-eight form of the supercongruence. Eta-products and their reciprocals enter half-BPS generating functions for the appropriate CHL models; full twisted dyon counting involves additional Siegel/charge data. Equality of one-variable products alone does not produce a spectrum or a physical model.

**Why the Paley pair cannot see either class:** the only order-4 and order-6 shapes in PGL₂(23) are 4⁶ and 6⁴ (nonsplit projective tori; split order divides 22). Neither 4A nor 6A preserves both Paley codes, even without ordering them. This gives a concrete fault line in the proposed chain: one must forget the opposite code before these two readings can occur.

## 4. The golden sector, the K3 model, and the limits of moonshine

The ordinary Fermat quintic in P⁴ is a Calabi–Yau threefold, not a K3. But W=x⁵+y⁵+z²+w¹⁰ has weighted degree 10 in weights (2,2,5,1) summing to 10. It is quasismooth (the partial derivatives vanish jointly only at the origin of the affine cone) and yields a K3 after the standard resolution of the quotient singularities. Its diagonal LG charge sum gives ĉ=Σ(1−2q_i)=2, as required for K3, and retains two quintic minimal-model sectors. The x⁵ sector has SU(2) level 3 underneath; the label-2 fusion has 2×2=0+2, the golden dimension d=sin(3π/5)/sin(π/5)=φ and conjugate −1/φ. This imports the earlier signed golden trace without mistaking the entire Fermat quintic for K3. It does not identify this marked model with all of M24. See [LG orbifolds and K3 twining](https://arxiv.org/abs/1512.04942) and [K3 Apéry periods via LG models and higher cycles](https://arxiv.org/abs/2009.14762).

[Mathieu moonshine](https://arxiv.org/abs/1211.5531) fits a graded module to the elliptic genus. An honest symmetry of a fixed K3 sigma model preserving the supersymmetry and spectral-flow data must [fix a positive four-plane](https://arxiv.org/abs/1106.4315). An order-23 symmetry cannot do that: its nontrivial rational cyclotomic component already occupies 22 of the 24 charge coordinates. The 23-twining can be algebraically meaningful without being an internal symmetry of one K3 model. On a separate arrow, [Beem et al.](https://arxiv.org/abs/1312.5344) get a VOA from the Schur cohomology of a 4d N=2 SCFT, with c_2d=−12c_4d. That is a protected-sector construction, not an equivalence to the usual 4d N=4 CHL count and not a detector of a smooth exotic four-sphere.

## 5. Dimensional arithmetic with a real obstruction

The list of established smooth-uniqueness dimensions through 139, excluding the unresolved dimension four, is {1,2,3,5,6,12,56,61}; see [even dimensions](https://arxiv.org/abs/1708.06854) and [odd dimensions](https://annals.math.princeton.edu/2017/186-2/p03). This is not the list of [framed Kervaire-invariant-one dimensions](https://arxiv.org/abs/2412.10879). Our mixed-simplex ranks {2,3,6,18,36} retain exactly 2,3,6 from the first list. They have a role independent of topology: for one summand from each rank d, the count through X is O(X^(Σ1/d)). The unique increasing triple of ranks ≥2 with critical exponent one is (2,3,6). The two extra ranks refine another exact piece of the ledger, 1/18+1/36=1/12. Thus adding both gives the same counting exponent as adding a single rank-12 slot. This is a density budget, not a coverage theorem and not a classification of spheres. Likewise 56 slots at a Moore branch and smooth uniqueness at 56 label different operations; the marked Arf form above supplies a meaningful way to compare, without conflating, their invariants.

Run the attached replay for the Golay weight tables, full PGL₂(23) cycle census, modular coefficient checks, and the two known Moore Arf controls.
