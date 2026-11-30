# Hecke GRH: a fixed-prime twist packet and the first angular test

2026-11-30. Follow-up to [the Dirichlet proof architecture](../collatz12_rh_tournament_proof_architecture_20261130/). This supplies a uniform analytic selection lemma over arbitrary number fields, not an extension of the final zero-free theorem. It identifies a precise obstruction to transporting the compact archimedean geometry and gives an elementary real-axis check on two genuine infinite-order test cases.

## 1. What already transfers

The [Alpöge release](https://alpo.ge/remark.pdf) and [verified Lean statements](https://math.mit.edu/~drew/grh/) cover Dirichlet L-functions, not all unitary Hecke characters over number fields. The [number-field reduction of Brox's distillation](https://github.com/JoseBrox/GRH_distillation/blob/main/hecke/paper/main.md), §§2–5, already transports an off-line zero by Galois norm pullback, separates degree-one prime ideals, and gives a one-sided window criterion. In particular:
* For K/F finite Galois, a zero of L_F(s,χ) in the open strip survives in L_K(s,χ∘N) with at least the same order. The reason is the positive Brauer expansion of the augmentation character, then Hecke induction twisted by χ; only Hecke functions holomorphic inside the strip occur in the quotient after clearing denominators. Compare [Lemke Oliver–Thorner–Zaman, §5.1](https://lemkeoliver.github.io/papers/27-ApproximateArtin.pdf).
* Taking the compositum of the normal closure with Q(i) reduces to totally imaginary Galois K/Q. For unramified p the degree-one term survives precisely when p splits completely. Higher rational prime powers cost O_K(√x) in the ordinary sharp sum. The real transform
  of x times the pole weight minus the real prime-power sum is a positive-multiplicity zero detector; the conjugate function contributes more zeros, not negative multiplicities. A unitary norm twist simply translates ordinates.
* For finite order, class-field factorization of Dedekind zeta is a different available reduction; for arbitrary angular characters it is not.

There is an obstruction to following this reduction by putting every target inside a CM host. A number field contained in a CM field is totally real or CM: the normal closure of a CM field is CM (the compositum of its conjugates, with the same complex conjugation on each), and conjugation is central there, so descends to every subfield. A field of mixed signature such as Q(cuberoot(2)) is therefore not in any CM field. Its totally imaginary normal closure has noncentral complex conjugation. Also, for a quadratic étale extension of a base with a complex infinite place, the extension splits at that place and every local U(n) is GL_n(C); modulo center it is still noncompact when n≥2. No choice of Hermitian matrix or inner form fixes this at that place. This is a limitation of the *definite compact-place argument*, not a failure of the analytic reduction or of general theta correspondence.

## 2. Two norm-twist directions from one fixed prime

**Theorem.** Fix a number field F, finitely many unitary Hecke characters χ_a of F, real B>1 and ε>0, and a finite set I⊂Z²∖{(0,0)}. For every sufficiently large Y there exist two Dirichlet characters η,ν modulo a power Q of 2, with Q≪_I Y^B, such that every nonzero channel (i,j)∈I and every a satisfies

    | Σ_{N p^k ≤ x, p∤2} log(N p) χ_a(p)^k [η(N p)^{i}ν(N p)^j]^k |
        ≪_{F,I,χ_a,ε,B} x^(1/2+ε),     Y ≤ x ≤ Y^B.

Here p denotes a prime ideal; χ_a(p)=0 for a missing Euler factor. More precisely the bound can be taken as O(√x log²(2X)) simultaneously for all 1≤x≤X=⌈Y^B⌉. The same choice works for any fixed finite bank of coefficient sequences bounded by C log p on rational prime powers and vanishing elsewhere. At odd primes these twists are unramified, so the coefficients are actual twisted Euler coefficients, including the zeros at primes ramified for χ_a; at 2 we use the partial Euler product. The conductor norm of the pulled-back characters divides the norm of Q O_F, so its logarithm is O_F(log Y). The two chosen characters need not be quadratic, primitive, or algebraically independent.

**Proof.** Write X=⌈Y^B⌉ and set t_* = max_{(i,j)∈I} min(v₂(i),v₂(j)), with v₂(0)=∞. Take Q=2^r the least power of two greater than 2^(t_*+1) X. Choose η and ν independently and uniformly in the dual of (Z/QZ)^×. For odd n,m≤X, orthogonality of the pair gives

    E[(η^iν^j)(n) overline((η^iν^j)(m))]
         = 1_{(n/m)^i = (n/m)^j = 1 mod Q}
         = 1_{(n/m)^(2^t) = 1 mod Q}.

The second equality follows because the unit group is a 2-group. For t=0 the last condition says n≡m mod Q. For t≥1 the elementary factorization of a^(2^t)−b^(2^t) for odd a,b gives valuation v₂(a−b)+v₂(a+b)+t−1. If n≠m then one of the first two valuations is 1, and the other would have to be at least r−t, impossible since 0<|n−m|<X and 0<n+m≤2X<2^(r−t). Thus the covariance is exactly diagonal throughout the window. Negative exponents cause no change in the argument.

Regroup the ideal powers by their integer norm n. At n=p^k the absolute coefficient is at most [F:Q] log p: the contribution from any prime ideal above p carries its residue degree f, and the sum of f over all the primes above p is at most [F:Q]. Chebyshev's bound gives sum of squares through L = O_F(L log(2L)); the k≥2 terms satisfy the same bound by splitting off the squares and bounding k≥3 by O(L^(1/3) log L) before log weights.

Any prefix through L is the union of at most 1+⌈log₂ L⌉ dyadic intervals. Cauchy–Schwarz and the exact covariance bound E max_{u≤L}|S(u)|² by (1+⌈log₂L⌉)² times the coefficient square sum (pad with zeros). At each dyadic scale ending at L use threshold K√L log²(2X). Markov bounds the bad probability by O_F(K^(−2)/log(2X)). There are O(log(2X)) scales through X (truncate the last interval) and a fixed finite number of channels and coefficient banks. Taking K sufficiently large bounds the combined bad probability strictly below one. On a dyadic scale its right endpoint is at most 2x, giving the stronger assertion and hence the displayed late-window bound.

**What this replaces and what it does not.** The lemma supplies simultaneous small *nonzero channels* without choosing moving quadratic primes or invoking GRH over the target field. By partial summation it controls bounded-variation weights supported on [c x,C x] for fixed 0<c<C, with the window enlarged appropriately. It also controls the *difference of successive dyadic portions* of an unbounded ramp, but does not control the centered long-tail ramp by itself. The coefficient's base (0,0) channel never gets averaged away. Nor does the lemma turn these twists into the two independent quadratic inertness switches in the verified proof: a dyadic character group has only three nontrivial quadratic characters, and the arbitrary powers selected here do not have the requisite local involution and Hermitian-lattice interpretations. The norm projection also collapses labels of prime ideals of the same norm; it is only claiming an estimate for their aggregate. Replacing the proof's **zero-channel** determinant comparison, with archimedean and integral costs under control, remains necessary to use this analytic packet in an extension. A one-sided square-root window on the untwisted deficit would already suffice by the cited Mellin criterion.

## 3. Two Gaussian angular benchmarks and a factorization obstruction

Let F=Q(i). For an integer k≥1 define χ_k((z))=(z/|z|)^(4k), well-defined because Gaussian units have fourth power one. This is unitary and not a finite-order character up to a norm twist. In fact, there is a stronger Euler-factor obstruction:

**Proposition.** For k≥1, L_F(s,χ_k) is not a finite product of integer powers of finite-order Hecke L-functions over number fields, even allowing a common vertical shift and deletion of finitely many Euler factors.

**Proof.** At any unramified rational p that splits in F, write p=π overline(π). The coefficient of log p at exponent p in the logarithmic derivative, up to the conventional global minus sign, is

    c_p = (π^(4k)+overline(π)^(4k))/p^(2k).

It is a rational number with denominator exactly p^(2k), since π vanishes modulo its own prime ideal but its conjugate does not, and conversely. There are infinitely many split primes, so one survives all omissions. Conversely on the finite-order product side, the first-degree coefficient is an algebraic integer (an integer sum of roots of unity), since only prime ideals of norm p contribute. A common imaginary shift multiplies this coefficient by a unit complex phase. Taking absolute squares would make c_p² an algebraic integer, impossible for this rational noninteger. Equality of absolutely convergent logarithmic derivatives would force equality of the integer-indexed coefficients. For example c_5=−14/25 at k=1. This obstruction concerns exact products with a **common** shift; it does not forbid other transfer mechanisms.

**Theorem.** For k=1 and 2, the completed χ_k function has no real zeros. In particular, any failure of GRH for either of these normalized benchmarks must occur at a nonreal point.

**Proof.** Take the real harmonic theta sum
    Θ_k(t)=Σ_{z∈Z[i]} z^(4k) exp(−πt|z|²).
It is real by conjugation. The Fourier transform of the solid harmonic times the Gaussian and Poisson summation give Θ_k(t)=t^(−1−4k)Θ_k(1/t), with sign +1. For t≥1 its first shell is 4 exp(−πt). Put q=exp(−πt)<1/22. The norm-2 shell has absolute ratio at most 16q for k≤2, and the norm-3 shell is empty. Use r₂(n)≤4τ(n)≤4n for the remaining shells. Their total absolute ratio to the first is at most
    Σ_{n≥4} n^5 q^(n−1) ≤ (4^5/22³) · 7/6
because the ratios of the displayed upper-bound terms are ≤(5/4)^5/22<1/7. Adding 16/22 gives less than 1. Thus Θ_k(t)>0 on t≥1 and, by the functional equation, on t>0. The Mellin integral
    (1/4) ∫₀^∞ Θ_k(t) t^(s+2k) dt/t = π^(−s−2k) Γ(s+2k)L_F(s,χ_k)
converges everywhere by rapid decay at both ends and is positive for real s. This uses only the harmonic theta transformation, not a zero-free region. The familiar k=1 eta product provides an alternative check; the same elementary bound handles k=2 without requiring an eta product.

For these real-coefficient characters the real-zero exclusion makes a useful test of a future window proof: the [one-sided Laplace lemma](https://github.com/JoseBrox/GRH_distillation/blob/main/hecke/paper/main.md) uses positivity of residues only if a real pole exists; in its nonreal-only case either sign of the deficit can be controlled. It still needs the square-root bound throughout arbitrarily late polynomial windows. This is the infinite-order analogue of the concrete cubic benchmark in the distillation, not a complex-zero theorem. The displayed Eisenstein [7/8 manuscript](https://hexagonmath.org/pdf/2610.00716v1) is a different field and asserts neither the critical line nor a Gaussian result.

## Next proof gate

Try the zero-channel comparison first on χ₂ of Q(i): there is just one complex angular coordinate, no real poles in the transform, and the dyadic packet controls arbitrary prescribed finite sets of nonzero Fourier channels. Require the proposed comparison to retain the prime coefficient −1054/625 at p=5 (not merely its rank or norm class), with a bound on the common determinant's losses on a whole late window. On genuinely non-CM hosts a second test is required at a split complex place: give a trace-class replacement for the compact lattice comparison or an explicit estimate for the additional noncompact contribution. Neither test has been discharged by the packet. In particular, this session does not prove Hecke GRH even for χ₂.
