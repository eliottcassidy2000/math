# Keep the integral Smith clock of one marked quotient

**Source-to-source link.** In Project 11 the underlying marked object at the determinant step is the multiplication matrix of the same element g₀ on one weighted quotient. The [reading edition, lines 223–260](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/Elimination/Q/QuotientMonomialBasisAndDeterminantBounds.lean#L223-L260) forms the columns by reduction in the monomial basis and uses the norm identity N(q)N(g₀)=M^rank. [Lines 263–308](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/126eed284ccdbe3e7d7ef0791abbd16f1843a9e2/Edition/P/Elimination/Q/QuotientMonomialBasisAndDeterminantBounds.lean#L263-L308) place every entry of each low-weight output row in one specified ideal, and so put the determinant in a high power of that ideal. These are two different records: selected rows in a common quotient, then a determinant. The [OpenAI simultaneous comparison, Theorem 1.3 and its two-leg example](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L271) gives another use of the same matrix: it reads its entire local Smith spectrum at all scales against one archimedean height. These readings do not identify the two proofs or replace the prime-selection theorem.

## 1. What the named Lean rows already imply before taking the determinant

At a specialization to Z_p where the quotient basis remains a basis and the multiplication matrix A has nonzero determinant, suppose row i lies in p^(b_i)Z_p. For every h≥1, the number of Smith exponents e_j≥h of A is at least the number of b_i≥h.

Indeed the image of A lies in the row-coordinate sublattice L=⊕ p^(b_i)Z_p, giving a quotient map coker(A)→Z_p^r/L. Apply p^(h−1)(−)/p^h(−); this map remains onto, and the dimensions of these layers count the indicated exponents. Thus sorting the b_i gives componentwise lower bounds on the sorted e_i. In particular if s marked rows belong to an ideal specializing into p^b, the sharp two-leg loss bound is
```
Δ_p(A,λ) := log[r / Σ_i p^(−λ e_i)]
       ≥ log[r / (r−s+s p^(−λ b))].
```
Equality is attained by a diagonal matrix with s entries p^b and r−s units. This retains all prefixes of the row ideal filtration, not just the sum of valuations in the determinant. It is a consequence after such a specialization, not an assertion that every choice of prime or evaluation gives the required nonzero determinant.

## 2. A finite clock in the original coefficient field

Let A be any nonsingular r-square matrix over Z_p, and let s_1≤…≤s_r be its p-adic eigenvalue valuations, with multiplicity. Write e_i(k) for its ordered Smith exponents at power k. Then
```
e_i(k)=k s_i + b_i(k),
```
where all b_i(k) are bounded and eventually periodic. For integer A they have a common eventual period over all primes, since outside det(A) their values vanish. The eventual periodicity of Smith forms of integer matrix powers is [Noferini's theorem](https://arxiv.org/abs/2511.22814). Here is a finite-lattice proof for the nonsingular case, which produces a concrete congruence register **without choosing eigenvectors or passing to a splitting field**.

Let d clear all the denominators of the s_i, for example d=lcm(1,…,r) by the Newton polygon of the characteristic polynomial. For a selected j put T=∧^j A, m=dim T, μ=s_1+…+s_j and S=p^(−d μ)T^d. Every eigenvalue of S is integral and at least one is a unit. Let L₀=Z_p^m in the original wedge basis and take
```
L = L₀ + S L₀ + ... + S^(m−1) L₀.
```
Cayley–Hamilton makes L stable under S because the characteristic coefficients of S are integral. Compute c from its displayed generators such that L₀⊂L⊂p^(−c)L₀. For k=a+dn with 0≤a<d, the normalized power is T^a S^n; it has an eigenvalue of valuation aμ, so its minimum entry valuation in L₀ is ≤floor(aμ). Otherwise dividing its matrix by p^(floor(aμ)+1) would make it integral while keeping a nonintegral eigenvalue. Choose h=c+floor((d−1)μ)+1. If two powers of S agree on L/p^hL, their difference, multiplied on the left by the integral T^a, maps L₀ into p^(h−c)L₀, too deep to affect that minimum. Hence the minimum is determined by the finite power sequence on L/p^hL, which is eventually periodic. The finite register has at most p^(hm²) endomorphism states. The minimum entry valuation of T^k is Σ_{i≤j} e_i(k) by the determinantal ideals of Smith form. Subtracting adjacent j gives the claimed slopes and periodic offsets. The construction extends unchanged to a DVR with finite residue field on using its uniformizer and residue size.

## 3. What disappears at a rescaled height, and when it reappears

Fix τ>0, use the scale λ=τ/k for the same A^k, and put D_p(τ)=log[r/Σ_i p^(−τ s_i)]. Use weights w_i proportional to p^(−τ s_i). Taylor expansion of the finite exponential sum gives, uniformly for τ in a compact interval,
```
Δ_p(A^k,τ/k) =
 D_p(τ) + (τ log p)/k · mean_w(b(k))
         − (τ log p)^2/(2 k²) · Var_w(b(k)) + O(k^(−3)).
```
The drift is rational spectral data; the two correction coefficients are eventually periodic integral-lattice data. For an isoclinic matrix (all s_i equal), the first correction vanishes identically, since Σ e_i(k)=k v_p(det A)=k Σ s_i. Its first possible correction is the negative variance. Applying the two-leg adelic height inequality to the same sequence A^k, when A is integral over Z, and taking k→∞ yields
```
Σ_p D_p(τ) ≤ τ log ρ∞(A),
```
where ρ∞ is its archimedean spectral radius, by the matrix norm growth formula. The prime sum is finite. This slope-only bound cannot by itself reconstruct the second-order clock.

**Exact example, one rational mark in two orders.** Keep the mark x in Q[x]/(x²−p²). In the integral order generated by x, multiplication has matrix A=[[0,p²],[1,0]]. In the integral order generated by y=x/p it has matrix B=[[0,p],[p,0]]. The matrices are conjugate over Q and even over Z_ℓ at ℓ≠p, and both have the same determinant and slopes (1,1) at p. Even powers have the same Smith exponents (k,k). At odd powers the first order gives (k−1,k+1), and the second gives (k,k). Consequently the odd-phase loss difference at λ=τ/k is exactly −log cosh(τ log p/k); its leading nonzero term is −(τ log p)²/(2k²). One fixed marked quotient distinguishes the local comparison; the rational spectrum, norm, and first derivative all miss it.

## 4. A check on the actual six-flag source frame

In the [Beal manuscript, six-flag normalization](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L812-L831), the change of row coordinates is M=[[1,ζ],[-1,−ζ²]]. Over the Eisenstein integers its determinant is ρ=ζ−ζ², a uniformizer at the unique prime over 3, and the entry 1 makes the other Smith factor a unit. Thus this named flag change is integral-unimodular away from 3, but at 3 the normalized p-adic Smith valuations are (0,1/2). It reads exactly log[2/(1+3^(−λ/2))] in the distance-one comparison. At infinity M* M has diagonal entries 2 and off-diagonal entries −1, so its singular values are (sqrt(3),1) and its Frobenius norm is 2. This isolates a specific cost of keeping the six flags in a rational frame. It is not the entire local gain of either cover; those gains keep the same marked point and common kernels across frequency slots in [the next section](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L1097-L1173).

Archive threads used as design checks: [Hardy's dyadic comparison clocks](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) keep the cokernel alongside period; [the tournament run observer and compound ghost](https://github.com/eliottcassidy2000/math/blob/a37e12900dcaeba4eac535ebbacece491f8d1c7c/01-canon/theorems/THM-4846-run-observers-of-tournaments-the-nauru-orientation-the-permanental-compound-t5-stars-and-the-ghost-lemma-behind-its-four-spurious-z6-factors.md) motivates measuring a compound rather than just a trace; [the reflected Apéry comparison](https://github.com/eliottcassidy2000/math/blob/e8a1fac0eded55db6604575fa9670fa4883cda4d/04-computation/cm_detector_sporadic/audit_bc_20261018l/APERY_REPORT.md) motivates retaining the integral carry after normalization. The [release Lean scope guide](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md) distinguishes its Beal formalization from the argument in the manuscript. This note does not rerun Lean, derive a new prime selector, or assert an absolute shtuka.
