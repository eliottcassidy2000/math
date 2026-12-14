# The first dyadic carry picks out the triangle mode, and the Chan–Pak mark restores it

2026-12-14. A joint test for Gilbreath, Chan–Pak and the absolute-shtuka search. The exact unweighted Rule 90 lift has a ternary cancellation at its first dyadic carry, and in that sector the cancellation is exact at every later dyadic power. The integer multiplicity on one marked directed triangle reintroduces a defect that scalar counting misses. A toric ring with all commuting Frobenius lifts carries the same comparison as an exact cocycle. That ring is a toy chart, not a shtuka over Spec Z.

## 1. Integral Rule 90 above the parity projection

For odd primes p_i, the half-gap parity is b_(i+1)+b_i over F2 with b_i=(p_i−1)/2 mod 2. On this staggered strip the update is P=1+S, where S advances position (the usual two-neighbor Rule 90 after a change of coordinates). A linear integral lift is obtained from the signed difference D=1−S by conjugating with J(u)_i=(−1)^i u_i. For the **absolute** dynamics, write

    u_(t+1) = D u_t + 2 e_t,   e_t(i)=(u_t(i+1)−u_t(i))_+.

Thus after N updates the exact expression is D^N u_0 + 2 sum_(j=0)^(N−1) D^(N−1−j)e_j. The parity projection loses these named orientation terms; below we analyze the linear dyadic comparison, not the full integer triangle after dropping those terms.

Work over R=Z[Z] or its 2-adic completion. Put x=1+Z and phi_2(Z)=Z² with integer coefficients fixed. For k≥2 define E_k=x^(2^k)−phi_2(x)^(2^(k−1)). Then

    E_k is divisible by 2^k,
    E_k/2^k = Z(1+Z+Z²)(1+Z)^(2^k−4) mod 2.

In particular the first correction is supported exactly at positive positions 1,2,3 mod 4 below 2^k. A proof keeping the integral mark is short: set U=phi_2(x) and e=(x²−U)/2. In (U+2e)^(2^(k−1)) only the terms of degrees 1 and 2 in e contribute to E_k/2^k mod 2. Indeed the valuation of the j-th binomial factor times 2^j is k−1+j−v_2(j), which equals k only at j=1,2. So the general leading expression is

    e U^(2^(k−1)−1) + e² U^(2^(k−1)−2) mod 2.

Here e=Z and U≡(1+Z)². At an odd prime p the same expansion with x^p=U+p e has only the linear term at this order: j−v_p(j)=1 only at j=1. The extra square at 2, rather than a bare coincidence of sizes, is the source of the ternary factor. Modulo a fixed precision 2^s one can also iterate the first congruence and reduce to a coarser dyadic stencil. The displayed leading correction specifies which missing cells have to be restored at the first lost bit.

Even keeping the branch directions does not let the bare parity and even-column tape recover this carry. On a finite cone of width 2^k+1, take a large positive multiple of (2^(2^k−i)) as a starting word; change only the gap in position 1 by +2. Choose the multiplier >2^(2^k+1) so that all signed differences stay positive in both cones before the apex. The two actual absolute-difference cones have identical parity tapes, identical even-position seeds, and identical signs at every comparison, yet their apices differ by −2 binom(2^k,1)=−2^(k+1). Thus a further input mark is needed at modulus 2^(k+2), even in a common legal orientation frame. These particular height words are not claimed to be consecutive prime gaps.

## 2. Exact odd-cycle trichotomy

In the finite cyclic shift module Z_2[Z]/(Z^m−1) for odd m, split over the coprime factors modulo two. The constant sector Z=1, the primitive-three sector Phi_3=1+Z+Z² if 3 divides m, and the remaining sector are integrally distinguished by the Chinese remainder theorem (the odd cycle polynomial is squarefree modulo 2).

- On the constant sector, E_k has valuation exactly 2^(k−1).
- On the primitive-three sector, E_k is identically zero for k≥2, not merely divisible by another power of two. Indeed 1+Z=−Z², 1+Z²=−Z and Z³=1, so the two powers coincide.
- On the remaining sector, E_k/2^k is a unit modulo two: Z, 1+Z and 1+Z+Z² are all units there. Its valuation is exactly k.

The three-cycle is therefore the unique nonconstant odd cyclic mode erased at the first defect of this particular untwisted lift. This does not assert an arithmetic occurrence or cancellation of the e_t on a prime cone.

## 3. A marked Chan–Pak building block detects the hidden layer

In a directed triangle mark one specified arc. The Hamiltonian-path enumerator, giving one Z to a path that uses it, is f(Z)=1+2Z: exactly two of the three paths use the marked arc. Under an ordinal sum of tournaments, the corresponding path enumerators multiply, because no path can return to an earlier component. So f^(2^k) is realized by an explicit family of tournaments. This uses a path mark, not an assertion about all integer Hamilton counts.

Compare f^(2^k) with phi_2(f)^(2^(k−1)), where phi_2(f)=1+2Z²; the Frobenius move squares the phase, **not the integer multiplicity 2**. In the general expansion above, U=1+2Z² and e=2Z+Z². Thus

    [f^(2^k)−phi_2(f)^(2^(k−1))]/2^k ≡ Z²+Z⁴ mod 2.

It is a unit on the primitive-three sector (there it equals one modulo two). The unweighted linear triangle mode in section 2 was exactly neutral, but the marked path multiplicity gives the **sharp** depth k on the same rank-two chart. Evaluating at Z=1 instead gives 3^(2^k)−3^(2^(k−1)), of 2-adic valuation k+1 for k≥2: factor out the odd 3^(2^(k−1)), start with 3²−1=8, and double the exponent successively. Thus the unmarked count misses the first carry on the three-phase evaluation, even though both marked polynomials look constant modulo two.

## 4. A small gluing object for the absolute-shtuka direction

On Z[[Z]] use the commuting ring endomorphisms phi_p: Z↦Z^p, fixing coefficients. They lift Frobenius mod p (see the [delta-ring convention in Bhatt–Scholze](https://www.math.uni-bonn.de/people/scholze/prisms.pdf#page=2)). For any unit f with constant term 1, keep the unit comparison C_p(f)=f^p/phi_p(f) in the same marked ring. At distinct primes p,q the two paths agree **before** taking traces, determinants, or reductions:

    C_p(f)^q phi_p(C_q(f)) = C_q(f)^p phi_q(C_p(f))
                         = f^(pq)/phi_(pq)(f).

At repeated p, C_p(f)^(p^(k−1)) is exactly the integral comparison whose first nontrivial layer we calculated. No choices of a scalar eigenline or extra residue phase are made on the overlaps. This is a finite test of the requirement “keep a common marked integral lift”: for the marked line, use the Frobenius-stable localization Z[Z,(1+2Z^r)^(−1): r≥1]. Its 2-adic completion specializes both at Z=1 and at the marked three-cycle, and specialization at Z=1 intertwines the Frobenius lifts with the identity on Z_2. It retains the gluing identity but is not faithful on the repeated-prime comparison layer. We are not evaluating arbitrary formal power series at a unit. The noncommutation here is between *forgetting the phase and detecting the first nonzero layer*, not a failure of the commuting Frobenius maps themselves.

This provides one concrete model of the distinct-prime compatibility and repeated-prime carry without a global positivity theorem, height bound, archimedean norm or absolute shtuka. Its integer characteristic-zero sector is exactly where the continuous axis and the discrete reduction stop being interchangeable.

Archive draws: [repdigit rotation](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/procgen_repunit_20260924_digits_rotation_repunits.md) suggested separating fixed and primitive rotation sectors; [marked Penrose dissection](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/session71_dissection_norm_alignment_20261026/session71-penrose/REPORT.md) keeps side marks even when the product agrees; the [edge-rooted Moore grid](https://github.com/eliottcassidy2000/math/blob/532ef5bceb0b695b5394d2bacbfc657f02255b18/05-knowledge/results/moore57_gewirtz_exact_cover_20261124/moore-paired-branches.md) distinguishes the marginal and mixed summands before testing a purported equivalence. None supplies a prime-side height bound.


## The continuous 2-adic coordinate of this discrete carry

For a unit x in a 2-adically complete torsion-free chart with U=phi_2(x), put E=(x²−U)/(2U), so C_2(x)=1+2E. Then C_2(x)^2=1+4(E+E²). The continuous 2-adic interpolation of its repetitions is exp(t log(C_2(x)^2)) for t in Z_2. The normalized tangent is

    log(C_2(x)^2)/4 ≡ E+E² mod 2.

Only the linear term of log(1+4a)/4 survives modulo 2. Thus the extra square at 2 is the additive map E↦E²+E in the normalized tangent, with kernel F_2 on each characteristic-two residue field. It is invisible in the scalar residue field F_2 but can survive immediately in the rank-two field F_4. In the three-cycle sector, x=1+Z has C_2(x)=−1 and its interpolated tangent is zero exactly; x=1+2Z instead has normalized tangent one modulo two. For the scalar specialization x=3, the comparison square is 9 and its normalized tangent vanishes modulo two. This is a common continuous/discrete gluing test for the actual marked unit, not a definition of global shtukas.


## Mixed cyclic lengths: loss on the thickened triangle is exactly one layer

This combines the odd-sector calculation with [Euler's integral even-cycle test](https://github.com/eliottcassidy2000/abstract-structures/blob/6712b4eb54139480f40b30b51b924781803fee64/cards/marked-ray-escape/rule90-cyclic-integral-lifetime-and-cut-alias.md) and [Gauss's mixed carry ledger](https://github.com/eliottcassidy2000/math/blob/58d6a1ee600cd90e9018bc476ca4233005cc146b/research/rule90_carry_ledgers_tournament_digits_and_integral_frobenius_20261214.md). Let the period be 2^r d with d odd. In characteristic two the cyclic polynomial is (Z^d−1)^(2^r), so an irreducible factor f of Z^d−1 has thickness N=2^r. Multiplication by the unmarked normalized first defect has kernel dimension, over the base field F_2,

    min(2^k−4,N)                on f=Z−1;
    2                           on f=1+Z+Z² if 3 divides d;
    0                           on all other factors.

This follows by writing the multiplier as a unit times f^e on the f-primary piece; multiplication by f^e has kernel dimension deg(f) min(e,N). On the triangle sector the multiplier has precisely one f-factor. Thus the reduced triangle mode cancels, but at any nontrivial dyadic thickness the defect recovers N−1 of its N layers, even before adding a mark. On the same thick chart the marked-triangle multiplier is Z²(1+Z²)=Z²(1+Z)²: it has zero kernel on the entire triangle section, and loses only min(2,N) layers on the constant section. This is a rank statement about the normalized comparison, not a claim of six-functor gluing or actual-prime periodicity.


## Which carries can expire under a cyclic boundary replacement?

[Euler's sharp carry lifetime](https://github.com/eliottcassidy2000/abstract-structures/blob/96595cbaac583138215a239bc7c1a0af3bb1f904/cards/marked-ray-escape/rule90-lift-sharp-carry-precision.md) extends by splitting a period B=2^r d with d odd. On the cyclic module, the odd shift S^(2^r) has order d. The integral projector d^(−1)sum_(j=0)^(d−1) S^(2^r j) splits off its invariants: on that summand S^(2^r)=1, and the power-of-two lifetime applies unchanged. On the complement S−1 is invertible modulo every 2^a, since its factor Z−1 is relatively prime mod 2 to every nonconstant odd-mode factor, including their dyadic thickenings. A nonzero carry on this complement never expires under linear propagation unless canceled by another carry. In particular the triangle sector is neutral for the *one comparison* above but is not a memory-zero sector for the signed update.

This makes two boundary cautions exact. On a finite **zero-boundary** strip the shift S is nilpotent, so S−1 is a unit (a finite geometric series in S gives its inverse): no analogous carry expiration is available merely from having finitely many cells. And at precision 2^a with a≥2, a universal power-of-two cyclic forgetting age aB/2 is at least B. A wrap-free verification of the full one-sided causal cone of that age already requires more than B sites. Therefore that sharp cyclic cutoff cannot by itself discard actual prime carries inside a wrap-free window. An arithmetic cancellation or a genuinely admissible boundary comparison is still needed.