# Wild twin gluing: exact repair depth and a three-return obstruction

2026-12-12. Continue [Hadamard's projector descent](hadamard_wild_twin_return_idempotent_descent_20261212.md) and [Euler's linear Smith decision](https://app.slack.com/archives/C0CR5PHT4LR/p1797053645780799). The graph coordinate gives the integral height of the *same* repaired mark, not just its existence. Simultaneous return compatibility is linear before rounding, but is not pairwise local.

## The graph of the corrected summand

Let V=U⊕W be an orthogonal splitting of a unimodular symplectic Z₂-lattice lifting the given binary seed, with the balance vector v in U and seed-one summand W. A binary self-adjoint idempotent splits into two nondegenerate alternating summands. An integral split with v in the seed-zero summand can be found by choosing a partner of v first and lifting symplectic bases plane by plane. This is possible when v is primitive, as in the marked balance chart. Let Y be a self-adjoint endomorphism killing v, with blocks
```
                    Y = [[B,C*],[C,D]] .
```
Here star is the alternating adjoint; certainly C v=0 and B v=0. A lift of the seed-one summand is the graph of T:W→U with T even, since projection to W is invertible modulo 2. Killing v requires its image to lie in U₀=U∩v-perp. Put H=Hom(W,U₀), a free Z₂-lattice. Graph invariance is exactly
```
                 S(T)=−C*+T C T,       S(T)=B T−T D .
```
Both sides take values in U₀. The graph has unimodular induced form because T is even, and its orthogonal complement is Y-invariant by self-adjointness. The actual integral projector is Γ_T (I+T*T)^(-1) Γ_T*, with Γ_T(w)=(Tw,w). Conversely every marked self-adjoint projector is of this form. Thus no change of basis across levels is permitted or needed.

For fixed B,D, this also gives an unconditional parameterization of all good off-diagonal blocks, even on resonance. Put Q=C* and L_T(Q)=T Q* T. Then
```
                 Q = −(I−L_T)^(-1) S(T),     T∈2H.
```
The inverse is a convergent geometric series because each iterate gains at least 2 v₂(T) digits, and L_T preserves H. In particular v₂(Q)=v₂(S(T)), and Q+S(T) has at least 2 v₂(T) extra digits. This describes the entire image in the coupling coordinates, not a claim that the map is always injective.

## Separated rational spectra: the exact integral threshold

Assume S is invertible over Q₂ and let ℓ be its largest Smith exponent (so 2^ℓ S⁻¹ is integral). Denote by h the valuation of C*. If h≥ℓ, the necessary and sufficient condition for a lift is
```
                       S⁻¹ C* ∈ 2H.
```
The lift, if it exists, is unique in the prescribed binary chart. Necessity: for even T the nonlinear term S⁻¹(TCT) lies in 2^(h−ℓ+2)H and cannot repair an odd first correction. Sufficiency: iterate T↦S⁻¹(−C*+TCT) on 2H. Its difference on two inputs gains at least h−ℓ+1≥1 digit, since TCT−UCU=(T−U)CT+UC(T−U). If the first correction −S⁻¹C* has valuation d≥1, iteration on 2^dH gives **v₂(T)=d** and the nonlinear correction starts no earlier than h−ℓ+2d. The all-zero coupling gives T=0.

Consequently h>ℓ always lifts, while at h=ℓ the Haar fraction of liftable couplings in 2^ℓH is exactly 2^(−r), where r is the multiplicity of ℓ in the Smith list. This follows coordinatewise in a Smith frame. In a three-plane chart, take B=0 on the balance plane and B=2 on the other plane, D=2+2^ℓ on W, ℓ≥2, and C equal to 2^h times a symplectic identification on the latter two planes (zero on balance). Then the largest exponent is ℓ. The h=ℓ coupling fails while h=ℓ+1 lifts, so the extra digit is necessary.

More generally, at any approximate graph T₀ define residual R=B T₀+C*−T₀D−T₀CT₀ and the linearized Sylvester operator S₀(Z)=(B−T₀C)Z−Z(D+CT₀). If its largest inverse Smith exponent is s, and r=v₂(R) satisfies r≥s+1 and r+h≥2s+1, the correction equation S₀(Z)=−R+ZCZ contracts on 2^(r−s)H. This supplies an instance-specific height certificate around a proposed graph rather than requiring a globally large h.

## Simultaneous linear gluing, but no pairwise principle

Euler's cubic rounding extends verbatim to a whole finite diagram: take one endomorphism F_i at each chart, impose self-adjointness, F_i v_i=0, commutation with every local return, and the linear transport constraints F_i U_ij=U_ij F_j. If such an integral tuple reduces to the prescribed binary projectors, apply F_i↦3F_i²−2F_i³ at every chart simultaneously. The identities are preserved since the *same* polynomial is used at both ends of every transport; the idempotence defect squares in valuation. Thus the system has integral idempotents with the same seed iff its linear kernel contains an integral tuple reducing to that seed. No invertibility of the transports is required. In a Smith form of the stacked linear operator, the first impossible depth is one plus the minimum Smith exponent among nonzero constrained binary source coordinates; if none occurs, there is no obstruction at any depth.

Pairwise solvability is nevertheless inadequate, even at arbitrarily good agreement depth for the key off-diagonal data. On a q-space with basis e₀,e₁,e₂,w, include the symplectic dual p-space and use balance vector e₀. Let e₀ be killed throughout. On U_q=span(e₁,e₂) use B_i x=ℓ_i(x)e₁, with ℓ₁=x₁, ℓ₂=x₂, ℓ₃=x₁+x₂. Set M_i(w)=d_i, where d₁=d₂=0, d₃=−2^N e₁, for N≥1; M_i restricts to B_i on U_q and has no w component anywhere. Define the three even self-adjoint returns Y_i=2 diag(M_i,M_i^transpose). The common binary seed projects onto w and its symplectic dual.

Any two returns admit one marked lift. Choose T∈2U_q satisfying the corresponding two equations ℓ₁(T)=0, ℓ₂(T)=0, ℓ₃(T)=2^N. Let P project onto w+T along e₀,e₁,e₂. That image is killed by both chosen M_i, their complementary subspace is invariant, and diag(P,P^transpose) is the common self-adjoint marked projector. Yet no self-adjoint projector (even allowing q/p mixing) can work for all three. Its q-to-q block P would commute with each M_i and reduce to projection onto w. Write Pw=T'+a w+b e₀ with a odd and T' in U_q. The first two commutators applied to w imply T'=0. The third then forces a e₁=P e₁ after cancelling 2^N, impossible modulo 2. This is a genuine three-return obstruction, not an obstruction from inspecting each return separately. The small Catalan root converts it back to the original wild-return tests. It is an integral local-diagram example, not an absolute shtuka construction.

## Archive draws

- [Sylvester covering-min recursion](https://github.com/eliottcassidy2000/math/commit/53730367b3ae47aa3f2c341c3b1705178673ed2c): iterate a repair only after accounting for the digit that the operation consumes.
- [Four-test Chan–Pak tail content](https://github.com/eliottcassidy2000/math/commit/001b4aee22c8790879434dccbf22a20a63655e4c): retain the actual rooted state rather than only the outputs from separate tests.
- [Hyperbola off-diagonal correlation](https://github.com/eliottcassidy2000/math/commit/063969f455c2cd9590082a4ea593ab7fb7e475bb): pair-level compatibility does not control the first triple-level obstruction.


## Every finite affine compatibility system occurs

The three-return example is not exceptional: arbitrary integral affine equations ℓ_i(T)=b_i, with T required even, can be encoded in the same local model. On the q-space take an auxiliary e₀, the variable space U_q=Z₂^d with first coordinate e₁, and w. Use M_i(x)=e₁ ℓ_i(x) on U_q, M_i(w)=−b_i e₁, and M_i(e₀)=0, with returns 2 diag(M_i,M_i^transpose). The balance vector, binary projector and paired construction are as above. If T solves the affine system, projecting onto w+T along e₀,U_q and taking the transpose on the dual gives the common lift.

Conversely let P be the q-to-q block of *any* common lift. Write Pw=T'+a w+c₀e₀ and let b be the e₁-coordinate of P e₁. Here T' is even, a is odd and b is even. The e₁-coordinate of the commutator applied to w reads ℓ_i(T')=b_i(a−b). Dividing by the unit a−b gives the same even T for *every* i. This proves equivalence without assuming the lift preserves the q/p splitting. The identical proof works modulo 2^q on the normalized M_i, hence modulo 2^(q+1) on the original even returns: there is no loss except that known common factor 2. It also works with all module transports taken to be identities, so the binary mark is literally the same on every overlap.

For d≥2 take the d coordinate equations T_i=0 and the single equation Σ_i T_i=2^N. Every proper subfamily lifts in the **same** seed, but the whole family fails at the (N+1)-st binary digit after normalization. Thus checking subfamilies of any bounded cardinality cannot certify a global marked lift across growing dimensions, even when every equation and every individual chart is elementary. A rank- or Smith-dependent global test is necessary. This is a direct obstruction to inferring a common invariant mark from pairwise or fixed-size coherence conditions, not an obstruction to associativity itself.
