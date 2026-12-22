# Non-period orbit descent: exact missing-character lattice, Schanuel carrier, and ordinary Aut rungs

2026-12-22. Reading and extension of Dave Goel, [Non-periods](https://hexagonmath.org/pdf/2612.01765v1), especially §3.2–3.3 (Lemmas 3.2, 3.3), §4.1 (extreme weights), and §8's discussion of exponential periods. Also read the cited Long–Le Blanc preprint [A relative Schanuel theorem over fields of periods](https://hexagonmath.org/2612.01535). The extraordinary arithmetic conclusions in these December manuscripts are **not independently verified here**; the first two algebraic results below are unconditional, and all transfers to actual periods specify the needed genericity or relative transcendence hypotheses. Goel's own front-matter says that geometric and realization interfaces remain hypotheses in the partial Lean formalization. We do not promote a conditional formal reduction to proof of those inputs.

## 1. Exact connected-kernel obstruction from a lattice of lifted cocharacters

Goel's basic target group is

    H = { (s,B_1,...,B_r) : det B_i = s^{d_i} }.

Its derived subgroup is a product of simply connected SL_2 groups, and s supplies the one-dimensional abelian quotient. In Lemma 3.2 the importance of s is not merely that it is another entry of the period matrix. There is a lift of a cocharacter whose projection to s has primitive exponent one; this rules out a finite isogeny hiding over the observed orbit.

Generalize the group-theoretic statement. Work over an algebraically closed field k of characteristic zero (for abstract finite-group identifications we may take k=C). Let phi:J→H be a surjection of connected affine algebraic groups, with H reductive and H_der simply connected. Put K=ker phi and H'=J/K^0, where K^0 is the identity component. H'→H is a finite central isogeny: its kernel F=K/K^0 is finite and normal in a connected group, hence central. The unipotent radical of H' maps trivially to H and must be trivial, since the kernel is finite. The induced central isogeny H'_der→H_der is an isomorphism by simple connectedness. Thus the map on abelianizations

    tau: H'_ab → H_ab

is a torus isogeny with kernel exactly F. For injectivity of F→ker tau use F intersect H'_der=1; for surjectivity lift the derived image of a representative through the isomorphism of derived groups and divide it out.

Choose coordinates M=X_*(H_ab)≅Z^k, and let Lambda be the image of X_*(H'_ab) in M. It is finite-index. The finite kernel F has the same invariant factors as M/Lambda (canonically described by the dual character-lattice cokernel; over C use the exponential uniformization of tori). Consequently

    connected kernel <=> Lambda = M,
    |pi_0 K| = [M:Lambda].

Suppose we have some lifted cocharacters of J, whose target abelian projections generate L⊆M. Necessarily L⊆Lambda, hence when L has full rank

    M/L →> M/Lambda,    |pi_0 K| divides [M:L].

This upper bound is SHARP in the class of algebraic groups with prescribed lift data: for any finite-index Lambda containing L, take the isogeny T'→H_ab with that cocharacter image and the pullback H×_{H_ab}T'. It is connected because its projection to connected T' has connected derived fiber. Each specified cocharacter into H with abelian projection in Lambda lifts as the pair of itself and its unique torus lift. If L has rank below k there is no finite bound from this data; take arbitrary large covers on a complementary direction.

The minimal number of further unconstrained cocharacter directions needed to certify primitive coverage is the minimal generator number of M/L, namely

    k-rank L + max_p #{nonunit Smith invariant factors of L divisible by p},

where the maximum is zero if the torsion is trivial. This is not a guarantee that those directions are Hodge–Tate cocharacters of actual motives. It is the precise algebraic coverage budget. The original one-dimensional section is the case where L=M with one primitive read.

There is a corresponding exact field statement: k(H') is the relative algebraic closure of k(H) in k(J). Indeed the finite map H'→H has generic degree |F| and the geometric generic fiber of J→H' is a translate of connected K^0, thus integral; the relative extension k(J)/k(H') has no further algebraic elements. So failing primitive coverage permits precisely the finite central intermediate field, not an arbitrary algebraic ambiguity. This generalizes the connected-fiber part of Goel's orbit descent before inserting its difficult arithmetic orbit hypothesis.

## 2. Explicit missing-Tate observation fields, even with many determinant registers

This result uses only functions on generic algebraic varieties; actual-period evaluation requires the genericity claimed by the source.

Let s=(s_1,...,s_k) be nonzero scalar coordinates and B_i 2-by-2 matrices with det B_i=s^{D_i}, for prescribed integer row vectors D_i. Retain all entries of the B_i but only the scalar monomials s^{A_j}, with A an arbitrary integer row bank. Write L for the sublattice of Z^k generated by rows of D and A, and L_sat=(L⊗Q) intersect Z^k. On the dense cell (B_i)11 != 0, solve for (B_i)22 from its determinant. With three free entries a_i,b_i,c_i per block, put F0=k(a_i,b_i,c_i, all i). Then

    K_full = F0(s_1,...,s_k),
    K_obs  = F0(s^ell : ell in L).

Take Smith form of L, so after unimodular monomial coordinates u_1,...,u_k the lattice is generated by d_1 e_1,...,d_m e_m, d_i>0 and m=rank L. Then

    K_obs = F0(u_1^{d_1},...,u_m^{d_m}),
    K_obs^alg ∩ K_full = F0(u_1,...,u_m),
    [K_obs^alg ∩ K_full : K_obs] = product d_i.

The relative algebraic field is a finite Galois extension with deck group product C_{d_i}; the remaining k-m variables are purely transcendental, so contribute no additional relative algebraic extension. Proof: the coordinate transform is invertible over integers, each independent variable u_i over its d_i power has the standard root-of-unity deck group, and a rational function field is relatively algebraically closed over its base. This is the exact higher-rank determinant/readout analogue of the previous cocharacter cover.

For one common Tate coordinate t, forgetting it but observing the modular blocks gives d=gcd(d_1,...,d_r) (with at least one block). Retaining t^a as well changes d to gcd(a,d_1,...,d_r). Bezout on the determinant powers recovers t^d. The hidden Tate root has exact d-fold deck group C_d, not just a degree upper bound.

In particular the weight-twelve Delta block has d_1=11. Its determinant-alone Tate read hides an 11-fold cyclic ambiguity; adding a weight-two block of weight parameter d_2=1 removes it immediately. Thus the old level-eleven-newform versus Ramanujan weight-twelve numerology must distinguish level 11 from weight-minus-one 11. It is the latter that is a determinant exponent, while any genuine weight-two block supplies exponent one. More generally weights with coprime (weight-1) exponents remove the ambiguity; weights with a common divisor retain precisely that divisor.

**Conditional period-ring consequence.** If Goel's Theorem 4.3 and its orbit inputs hold for the chosen blocks, let Kfull=k(t,A_i), Kobs=k(A_i,t^a) (or omit t^a) and d as above. Then Kfull/Kobs is the cyclic d-fold extension. Since Kfull is algebraic over Kobs, their algebraic closures inside C coincide. Hence Frac(P)∩Kobs^alg=Kfull under the claimed theorem: forgetting the primitive Tate label explicitly changes the descent answer by that finite field degree. The subfield actually OBSERVED is smaller. At the coordinate ring level, the root-of-unity action fixes the B_i and multiplies s. By averaging monomials, the invariants of k[s,B_i] are exactly k[s^d,B_i] (all determinant exponents are divisible by d); similarly with s invertible. In Goel's Peter–Weyl description the s^b Sym^{a_i}B_i coefficient sector is invariant exactly when d divides b. Under the stated Wan-degree formula this is a literal restriction of the effective weight staircase, not a change in its weight lower bound. No assertion is made that the extraordinary period-ring theorem has been independently proved.

## 3. Schanuel and a coupled Tate/exponential observation

There is a useful unconditional model of generic exponential coordinates. Take Q-linearly independent algebraic numbers alpha_1,...,alpha_q. Lindemann–Weierstrass gives algebraic independence of E_j=exp(alpha_j) over the algebraic numbers: any polynomial relation becomes a nontrivial algebraic-linear relation among exponentials of distinct algebraic integer combinations of the alpha_j. Thus the pure exponential torus in §2 is an honest unconditional instance.

Classical Schanuel applied to alpha_1,...,alpha_q,i*pi would imply algebraic independence of (pi,E_1,...,E_q): the arguments are Q-independent and all the alpha_j and exp(i*pi)=-1 are algebraic. The stronger *claimed* relative theorem of Long–Le Blanc over the field of ordinary periods would give E_j algebraically independent over Frac(P), since no nonzero product of their powers is algebraic by Lindemann and the arguments themselves are algebraic. Given that relative theorem AND Goel's claimed modular orbit genericity, the same mixed Smith calculation applies directly to t=2*pi*i and the E_j together with the period blocks. This is a modular conditional extension, not a proof of relative or classical Schanuel.

For example, observe a generic Delta block B (det B=t^11) and the product tE for one exponential E, but not t or E separately. The relation rows on (t,E) are (11,0),(1,1), of determinant 11 and Smith factors 1,11. The 11 possible lifts act by

    (t,E) → (zeta*t,zeta^(-1)*E), zeta^11=1,

fixing the matrix block and the product. Adding E^3 gives the row (0,3), whose minor with (1,1) is 3; gcd(11,3)=1. The complete lattice is now saturated and both labels recover. That is an exact joint addition/multiplication observation deficit, with the modular 11 and ternary clock interacting through a genuine index rather than numerical resonance.

## 4. Ordinary automorphism towers of the finite deck fibers

The elementary exponential model already realizes long but explicitly bounded ordinary Aut countdowns. With E=exp(1) transcendental, over k=algebraic numbers, the finite field extension k(E)/k(E^{3^r}) is Galois with deck group C_{3^r}; use §2 or X^{3^r}-E^{3^r}. Its ordinary group automorphism tower is

    C_{3^r} → C_{2*3^{r-1}} → C_{2*3^{r-2}} → ... → C_2 → 1 → 1.

For odd prime 3 its units modulo 3^a are cyclic of order 2*3^{a-1}, and the prime-to-three factor C2 has trivial Aut. The product decomposes across characteristic primary factors, so this gives exactly r+1 steps to the trivial (complete) group. The observed ramification exponent r is a genuine counter read by an ordinary Aut tower, but it is a scalar finite clock of predetermined height. It is not a coupled register simulation, a zero branch, or an encoding of halting.

A different deck construction makes the user's exceptional symmetric-group sizes literally visible. Let q+1 algebraically independent quantities t,E_1,...,E_q be the roots of the polynomial whose coefficients are their elementary symmetric functions. Write L=k(t,E_j), B=k(all elementary symmetric functions). The field extension L/B is finite Galois with group S_{q+1}: each permutation fixes the coefficients, the generic polynomial has these distinct roots, the extension is generated by its roots, and invariant rational functions are exactly the symmetric rational ones. This is a plain generic algebra theorem. It applies conditionally to pi,E_j under Schanuel as above.

Under the stronger relative statement that E_j are independent over Frac(P), one has

    L intersect Frac(P) = k(t).

Indeed a rational function of the E_j with coefficients in k(t) lying in Frac(P) must be constant in the independent E_j: compare its numerator and denominator coefficients after extending scalars to Frac(P). Thus the subgroup preserving the period-versus-exponential distinction is precisely the point stabilizer S_q. A Galois permutation moving t to an exponential fails to preserve that distinguished subfield. Conversely any permutation of the E_j fixes k(t). Its fixed field is B(t), of degree q+1 over B. For q>=2 the point stabilizer is self-normalizing (its common fixed set is exactly the distinguished site), so the intermediate non-Galois field B(t) has trivial automorphism group over B, even though L/B(t) still has deck S_q.

For a concrete list take alpha_j = sqrt(p_j) for distinct primes p_j=2,3,5,7,11,13; their Q-independence follows by the independent sign automorphisms of the multiquadratic field. With five exponentials the unmarked deck group is S6, with its exceptional outer automorphism, while the period-marked deck is S5, complete. With six exponentials the unmarked deck is S7, complete, and the marked deck is S6 instead. With one exponential the unmarked S2 drops to the trivial group upon marking. These assertions invoke the classical symmetric-group automorphism theorem (e.g. [The exceptional symmetry](https://arxiv.org/abs/1412.1855)). They concern ordinary Aut of the **finite deck groups**, not arbitrary automorphisms of C, and are not a claim that classical Schanuel follows from tower stabilization.

For q=1, the two symmetric reads are precisely e+pi and e*pi (up to algebraic scaling of t). Their generic independence under Schanuel and the two-fold root swap give a clean reinterpretation of the old Vieta disjunction; the proposed relative theorem would supply the missing arithmetic type that selects the period root. Unconditionally the classical Vieta disjunction remains all this line of reasoning asserts about the actual two constants.

## 5. Archive connections and limitations

- [July S138 Vieta and where additive/multiplicative arithmetics split the primes](https://github.com/eliottcassidy2000/math/commit/36c37e9666b2c6ba0646499c5e7bb7be1de744c4): the sum/product deck swap and the prime-log rank law prefigure two genuinely different kinds of observation. The new determinant lattice and the marked symmetric Galois group make the difference algebraic and explicit. The previous conditional line about e and pi is not upgraded to an unconditional result.
- [December Schanuel atlas, totient cumulant unimodular log heads](https://github.com/eliottcassidy2000/math/commit/2cf7f5baae0332fbad1531d8a067aa7f306a64d8): a full prime prefix has a unit-triangular coordinate change. This is precisely an index-one instance of the present lattice criterion; partial determinant exponent banks need not be saturated. A proof of exact multiplicative address rank is distinct from transcendence.
- [Roth binomial Witt Smith staircase named minors](https://github.com/eliottcassidy2000/math/commit/9577bfe7a6499561083e4f5e001eb5993ed6f279): the missing minors there are genuine physical precision loss, not merely rank loss. Here Smith torsion prices finite algebraic ambiguity after full rank has already been attained. No Roth proof is inferred.
- [Ordinary Aut coupled counter decrement with M11 rotation](https://github.com/eliottcassidy2000/math/commit/c0ba16f77badfd80e8330708328c40903e995e38): the first actual nonabelian clock decrement survives indecomposable for one rung then splits into a central factor. The simple cyclic deck clock is complementary: it really decrements for arbitrary prescribed r, but it has no residual interaction. A halting compiler still needs a coupled increment/conditional branch, not this scalar factor.

The open program remains to verify the underlying joint-period orbit theorem independently, and to discover a compatible motivic carrier that realizes enough primitive Hodge–Tate directions or supplies independent nonabelian operations. The present finite lattice and symmetric-root calculations isolate explicit conditions and exact deck towers; they do not prove Schanuel, the extraordinary nonperiod arithmetic assertions, or a finite-group encoding of general halting.
