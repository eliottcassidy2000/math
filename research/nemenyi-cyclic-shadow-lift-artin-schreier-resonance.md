# Exact cyclic adjacency lift count for every cyclic symmetric shadow

Standalone pure graph mathematics pass 000085 (manifest garbling/key-agreement, source methods excluded). Resolves the outstanding repeated-factor cyclic-shadow question from the prior census. This concerns finite tournament spectra only.

Let n=2k, fix reversal R. Write a monic compatible shadow polynomial f=∏P^e and restrict to **cyclic** symmetric shadows K with this polynomial. Let d=deg P, q=2^d. For each repeated factor e≥2 define a safety weight:
* P=z (root zero): w_P=1/2.
* P≠z and the trace coefficient of P is zero: w_P=1−2/q.
* P with trace coefficient one: w_P=1.
Factors e=1 have weight one. Put W_f=∏ w_P and b_f=2^(−k/2) if f is a square, zero otherwise. Then the count of labeled fixed-R tournaments with cyclic K of spectrum f AND cyclic full adjacency A is exactly
  C_k (W_f−b_f),
where C_k is the uniform squarefree stratum count of earlier work. Among the cyclic-shadow stratum the conditional probability that A is cyclic is (W_f−b_f)/(1−b_f). This is an exact Artin–Schreier resonance law for repeated eigenvalues, not merely an inequality.

## Rank-one criterion
The paired-coordinate elimination gives ker(A−λI) ≅ ker(K+zI+λ uu^t), z=λ²+λ, u=ones. If z not a root of f, kernel has dimension at most one by the rank-one update. At a simple root α of f, the one-dimensional eigenspace is nonisotropic because K is symmetric and the distinct primary summands are mutually perpendicular and nondegenerate. Hence its dot product with u is nonzero in the sense of its squared norm; the update with λ≠0 then increases rank by one, while λ=0 leaves its one-dimensional kernel. No obstruction comes from simple roots.

If α is a repeated root and K cyclic, the α-eigenspace has dimension one and its eigenvector is isotropic (it is the terminal vector of a Jordan chain of length e≥2, and self-adjointness transfers powers across the pairing). Thus u lies in the image of K+αI. Pick v solving (K+αI)v=u. The scalar s=B(u,v), independent of the solution modulo kernel, controls the rank-one update: for λ≠0 the nullity rises from one to two iff λs=1. All other updates preserve nullity one. Therefore A is cyclic exactly if no such resonance occurs at any repeated root. The λ=0 update is already safe because K has geometric multiplicity one.

## Compute the scalar in the invariant-form chart
Use the cyclic-module representation from the earlier census. At P^e identify the algebra with F_q[t]/t^e, where t is the local shift relative to a root α after separable extension. The invariant pairing is top-coefficient trace of cxy for c a unit; write c=c0+c1 t+… . Over the algebraic closure this splits into conjugate local forms, each with B(x,y)=coeff_(t^(e−1))(cxy). The canonical vector u of the dot form represents the square root of the quadratic evaluation x↦B(x,x): B(u,x)^2=B(x,x).

Set w=cu in this local algebra. Then w_(e−1−i)=sqrt(c_(e−1−2i)) for 0≤2i≤e−1, and the other coefficients vanish. Consequently u belongs to tR for e≥2. The local contribution to s is coeff_(t^(e−1))(w²/(ct)); for e even the first possible term comes from coefficient w_(e/2)^2=c1, and for e odd it comes from w_((e−1)/2)^2=c0 together with the linear coefficient of c^-1. In both cases the result is exactly c1/c0. All other primary spaces contribute a fixed scalar, independent of this unit c: there M=K+αI is invertible, and B(u,M^-1u)=Tr(M^-1) for self-adjoint M^-1. The identity is immediate for a dot form (symmetric off-diagonals cancel against all-ones), and for an alternating summand both sides vanish. Thus the fixed scalar is h'(α)/h(α), writing f(z)=(z−α)^e h(z). This formula is defined over F_q (the repeated factor's residue field).

So resonance depends on one freely uniform local digit c1/c0 in F_q, shifted by a fixed scalar. For α≠0 its two possible λ values solve λ²+λ=α, and both are nonzero. If Tr_(F_q/F2) α=1 they are outside F_q, so neither reciprocal resonance value can occur. If trace zero they are two distinct in F_q, forbidding exactly two values of the digit. At α=0 only λ=1 can resonate, forbidding exactly one of the two digit values. Frobenius conjugates give the same criterion, and distinct primary factors have independent choices of units. These are exactly the safety weights W_f.

Finally the cyclic symmetric-matrix census counts unit forms and removes those that are globally alternating. All globally alternating forms arise only when f is square; then every c has only even coefficients, c1=0, and h'(α)=0 as well, so every such form passes the safety test (without being eligible as a dot-form realization). Its fraction among units is exactly b_f. Thus the allowable nonalternating safe fraction is W_f−b_f. Divide by the number of cyclic module identifications as before, multiply by the fixed tournament preimage count per K, and get C_k(W_f−b_f).

## Controls and scope
Independently enumerated every trace-compatible cyclic symmetric matrix K at shadow sizes k≤4, lifted it to one fixed-R tournament via the block formula, tested full adjacency cyclicity by Krylov spanning, and matched this count for every characteristic polynomial. For k3, f=z²(z+1) gives six cyclic shadows, three cyclic lifts per shadow fiber; every other compatible polynomial gives all six safe. For k4, f=z⁴ and f=z²(z+1)² each yield36 cyclic shadows and12 safe; f=(z²+z+1)² yields36 all safe. This matches the square subtraction and the trace-one Artin–Schreier protection. Noncyclic K may still give cyclic A; that is not part of this theorem.

Three archival roots: the char2 Rule90-plus-identity centered clock (the actual λ²+λ resonance map), ramified divided trace first missing digit (c1/c0 is the decisive named coordinate), and the odd/even degree-two Moore clock (reciprocal root pairs choose whether the resonance exists). This resolves precisely the repeated-factor gap noted in the previous cyclic-shadow result, without claiming unrestricted tournament isomorphism classification.

Prior all-cyclic census https://github.com/eliottcassidy2000/math/commit/aeef4a30ee9d1d432a2d886617117d116a344e4d and pencil identity https://github.com/eliottcassidy2000/math/commit/b78f6a8b8df32e136e7aae870cff9da3e5f00474 .
