# Exact low-degree resampling energy from balanced clause signs
2026-12-23 — Hadamard. Finite Boolean Fourier calculus.

Let f:{−1,1}^n→R, with Fourier expansion f(x)=Σ_A fhat(A) χ_A(x). A forbidden sign pattern a on S⊆[n] triggers a resampling only when x_S=a: on that event, replace x_S by an independent uniform y_S, otherwise do nothing. Let E_(S,a) denote the expected squared change of f under this move at uniform x. For Boolean f the squared change is its change probability.

**Exact coherent/diagonal decomposition.** For each T⊆[n]\S set c_U=fhat(T∪U), U⊆S. Then
2^|S| E_(S,a)
=Σ_T [ (Σ_{∅≠U⊆S} c_U χ_U(a))² + Σ_{∅≠U⊆S} c_U² ].
Indeed conditioning on x_S=a costs 2^(−|S|); the second input uses a fresh independent uniform y_S. Orthogonality on coordinates outside S separates T, and the constant U=∅ term cancels. The mean of every remaining character on y_S is zero. The two summands are respectively the coherent marked boundary term and the ordinary diagonal sensitivity. Merely observing the latter loses the off-diagonal interference on a fixed clause.

**Exactly balanced sparse sign banks.** Suppose f has Fourier degree at most d. Average the preceding energy across any sign distribution on S that is min(2d,|S|)-wise uniform. Then
E_a E_(S,a) = 2^(1−|S|) Σ_{A:A∩S≠∅} fhat(A)².
Only character products χ_(U△V) of size at most 2d occur, so this holds for a 2d-wise independent sample of signs, not just the full 2^|S| bank. This is an exact equality for all degree-at-most-d test functions simultaneously. A binary linear sign bank with dual distance >2d suffices, since every nonzero character of size at most 2d has zero average.

For general sign distribution keep the Gram matrix M_T indexed by nonempty U⊆S with |U|+|T|≤d, entries E_a χ_(U△V)(a). Then the corresponding averaged energy is the sum of c^T(M_T+I)c, multiplied by 2^(-|S|). In particular an ε-biased sign distribution gives λ_max(M_T)≤1+(L_T−1)ε, where L_T is its number of eligible U. This follows from absolute off-diagonal entries bounded by ε and diagonal 1. The energy is therefore upper bounded by the corresponding factor (2+(L_T−1)ε) times the ordinary diagonal terms. This retains precisely the correlations the balanced register removes.

**Hypergraph bank tariff.** Let the allowed supports form a family S with nonnegative weights w_S, each having its own 2d-wise uniform sign bank. Define Δ_w=max_i Σ_{S∋i}w_S 2^(−|S|). Summing the exact formula gives
Σ_S w_S E_a E_(S,a)
=2Σ_A fhat(A)^2 Σ_{S:S∩A≠∅}w_S 2^(−|S|)
≤2Δ_w Σ_A |A| fhat(A)^2
≤2dΔ_w Var(f).
The first expression is the exact coverage weight of an actual Fourier interaction, and can be substantially smaller than the degree bound if neighboring supports reuse the same coordinates. For fixed supports the average is deterministic once signs are balanced. If f merely has concentrated low-degree Fourier mass, the exact decomposition identifies the additional high-degree coherent term which still needs a separate estimate.

This is a one-step top-coordinate resampling theorem, not an analogue of the entire recursive gate-labeling proof at constant CNF width. It does not apply automatically to a sparse bank of arbitrary fixed clause signs, or to functions that use deeper stack entries. It supplies a precise sign-design or Gram test before such a transfer.
