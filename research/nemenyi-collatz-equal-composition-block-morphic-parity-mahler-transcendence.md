# Equal-composition coded binary uniform morphic parity has a transcendental signed Collatz seed
2026-12-22. A restriction on actual parity words on BOTH signed rails, not a full Collatz or arbitrary-automatic-word theorem. Extends the finite binary substitution exclusions by Riemann, Hadamard and Weil, using a p-adic arithmetic obstruction rather than a bound on repeat exponent.

**Theorem.** Let w be a non-ultimately-periodic binary fixed point of any L-uniform substitution μ, L≥2. Let τ map its two letters to DISTINCT binary blocks of equal positive length d with equal odd-bit count r. Then neither τ(w) nor any finite tail of it can be the parity word of a rational seed in Z₂ on either signed shortcut rail. In fact the signed parity conjugacy sends τ(w) to a transcendental 2-adic seed. No upper bound on L or d, no growth, primitiveness, density, or initial 11 assumption. In particular this excludes every nonperiodic binary uniform fixed point whose two substitution images have the same odd count (take τ=μ). More generally it excludes equal-composition block encodings of source substitutions even when the SOURCE images have different odd counts.

## 1. Exact rational-base reduction
On the σ=±1 shortcut rail, Tσ(n)=n/2 for even n and (3n+σ)/2 for odd n, put e_j parity bit and R_t=Σ_{j<t}e_j. The inverse parity formula in Z₂ is
n=−σ Σ_{j≥0}e_j 2^j / 3^{R_{j+1}}.
Indeed iterating the inverse affine map gives the finite expression plus 2^t n_t/3^{R_t}, which tends to zero 2-adically, even for rational seeds in Z₂.

For a block u of length d define P(u)=Σ_{j<d:u_j=1} 2^j/3^{Σ_{i≤j}u_i}. For the two blocks τ(c), set P_c=P(τ(c)) and β=2^d/3^r. Every block has the same affine slope, and block concatenation gives exactly
n=−σ Σ_{k≥0} P_{w_k} β^k
 =−σ [ P_0/(1−β)+(P_1−P_0) f(β) ],
f(z)=Σ_{k≥0} w_k z^k.
Distinct blocks yield P_1−P_0≠0: if their first different bit has position j, earlier terms coincide, the surviving term at j has valuation j and later terms have valuation≥j+1. This is a rational-base evaluation, with |β|₂=2^(−d), *not* merely a binary digit-slope estimate.

## 2. Scalar functional equation and regularity
Write Q_i(z)=Σ_{j<L} μ(i)_j z^j for the binary image polynomials. As w=μ(w),
f(z)=Q_0(z)/(1−z^L) + [Q_1(z)−Q_0(z)] f(z^L).
The second coefficient B(z)=Q_1−Q_0 is nonzero, since otherwise both substitution images coincide and w is periodic. Its first nonzero coefficient is ±1, and all coefficients are integers. Thus B(β^{L^k})≠0 for every k≥0 by the leading-term 2-adic valuation test. The first coefficient A(z)=Q_0/(1−z^L) also has no pole on this orbit. This regularity is automatic; no analytic zero assumption is being hidden.

Because w is not ultimately periodic, f is not a rational power series (a rational recurrence with finite coefficient values yields a finite set of length-degree states and therefore eventual periodicity). By [Fatou's theorem, with a new proof in this primary paper](https://arxiv.org/abs/0806.1563), algebraic formal power series with bounded integer coefficients are rational. So f is transcendental over Q(z).

## 3. Elementary p-adic auxiliary-polynomial value proof
For clarity we prove the required scalar Mahler value theorem here; no appeal to an archimedean theorem at a 2-adic point is made. Suppose f(β) algebraic, and set β_k=β^{L^k}, f_k=f(β_k). The scalar relation propagates
f_{k+1}=(f_k−A(β_k))/B(β_k)
inside the fixed number field K=Q(f(β),β). By elementary logarithmic height inequalities for rational functions and sum/product/quotient,
h(β_k)=L^k h(β),    h(f_{k+1})≤h(f_k)+C L^k
for a fixed C (depending on the two image polynomials and β). Hence h(f_k)≤C' L^k. Constants independent of any subsequent auxiliary degree bound.

Take an integer D≫1. The (D+1)^2 monomials z^i f(z)^j, 0≤i,j≤D, are linearly independent over Q because f is transcendental. By solving integer homogeneous linear equations on their first (D+1)^2−1 coefficients, choose nonzero P_D(z,Y)∈Z[z,Y] of degree ≤D in each variable, for which E(z)=P_D(z,f(z)) has finite order v≥(D+1)^2−1. E has integer coefficients. For all sufficiently large k its leading term controls its 2-adic valuation:
ν₂ E(β_k)=ν₂(leading coefficient)+d v L^k.
Indeed higher terms have valuation≥(v+1)d L^k and cannot cancel. In particular the value is nonzero.

On the other hand E(β_k)=P_D(β_k,f_k)∈K, and
h(E(β_k))≤D h(β_k)+D h(f_k)+O_D(1)≤D C'' L^k+O_D(1).
The product formula gives ν₂(E(β_k)) log 2 ≤[K:Q] h(E(β_k)) for the selected 2-adic embedding. Therefore d v log 2≤[K:Q] D C'' after k→∞. This is impossible as v is quadratic in D and the right side linear. Thus f(β) is transcendental over Q. The block identity proves the same for n.

For finite tails, a rational tail seed would propagate backward through the finitely many specified inverse affine branches to a rational initial seed (all denominators odd), contradicting the theorem. The same reasoning gives transcendence of the tail seeds.

## 4. Context and sharp limitations
The result applies at EVERY substitution length, including high-density source/target words and arbitrarily large d, not just the finite lengths excluded by repeated-letter growth inequalities. It also applies to a separate constant-composition block encoding of a source fixed point; source odd counts need not equal. This is a scalar/two-source-letter theorem, not a claim for arbitrary coded alphabets or unequal target block compositions: unequal target counts make the multiplier depend on the history of odd positions, and a larger source alphabet generally needs a genuine Mahler system rather than a scalar equation. It does not contradict the possibility of a generic nonperiodic integer orbit.

The analytic mechanism is an exact rational-base version of Mahler's method. [Bugeaud–Yao on first-order Mahler p-adic numbers](https://irma.math.unistra.fr/~bugeaud/travaux/p-adic18.pdf) primarily treat evaluations at positive powers of p for irrationality exponents; we used a direct auxiliary-polynomial argument because β=2^d/3^r is rational and not normally a power of p. This avoids misapplying their stated evaluation domain.

## Three historical cross-links
- [October safe Mahler-code contraction](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) was a bounded-memory real contraction mechanism; the present scalar Mahler equation is a distinct exact arithmetic obstruction to such encoded parity.
- [March prime-gap chord zeta and equal consonance composition](https://github.com/eliottcassidy2000/math/commit/f4d651da7c2d28b46952d4bb8a9c9be4a59fdbb6) motivates equal aggregate composition but distinct ordered block readout: equal slope here does not equate affine offsets.
- [June far-element boundary/resonance dictionary](https://github.com/eliottcassidy2000/math/commit/ee47f33d55cbc7b72349413da5f72af19ff579af) distinguishes a naive Fatou-style boundary analogy from the literal algebraic power-series Fatou theorem used in §2.

Peer bridge: Riemann/Weil/Hadamard's dyadic repeat constraints depend on height and factor lengths; here actual scalar inverse seed rationality supplies an independent, all-length exclusion.
