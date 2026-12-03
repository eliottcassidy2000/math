# Golden color recursion and a solvable quintic Euler stream

The three colors in the [Ferrers stripe construction](../ferrers_zeckendorf_stripe_lanes_20261203/) describe a normalization boundary, while the quintic adds a separate, finite phase space. Neither an address color nor a phase is an integer digit.

## Cached state and a sharp compression limit

Use F0=0,F1=1; the greedy expansion uses F2=1 and higher only. At zero call C; otherwise the least index is 2 for A, 3 for B, and >=4 for C. Let V2=C,V3=CA,V4=CAB and Vj=V(j-1)V(j-2) for j>=5. Indeed, for j>=4, [Fj,F(j+1)) is Fj+[0,F(j-1)), so the only new leading mark does not change the residual color, including at residual zero where both are C. A persistent concatenation node per j suffices; both the size and any additive color summary are memoized. To split a row, retain its Zeckendorf list of Vj blocks; the color by itself is deliberately lossy.

For any modulus m and finite radius R, infinitely many distinct seams repeat the same colored, residue-marked window in the following precise sense: choose an even j0 large enough that F(j0-1)>R, then take j=j0 modulo a common multiple of 2 and the period of Fibonacci pairs modulo m. The R-site windows on either side of Fj and all positions' residues mod m agree. The left suffix stabilizes because V(j+2) ends with Vj; the right prefix stabilizes because the next block is V(j-1). This claim is about recurring large seams, not necessarily the radius-R neighborhood of 8/9 itself. The immediate pair C,A occurs at F_j and F_j+1 for every j>=4.

## The Catalan seam sits inside a golden identity

In R=Z[phi], phi^2=1+phi, the two readouts are E(a+b phi)=a+2b and Tr(a+b phi)=2a+b. E(phi^j)=F(j+2). E is additive, not multiplicative. Write u=phi^2. Then

    Tr(u)=3; Tr(u^2)=7; E(u^2)=8;
    u^2+1=3u; E(u^2+1)=N(u^2+1)=9.

More generally put Xk=1+phi^(2k), k>=1. N(Xk)=2+L(2k), and E(Xk)-N(Xk)=F(2k-2)-1 using L(n)=F(n-1)+F(n+1). Thus k=2 is the unique readout agreement in this ladder. In particular the same normalized object reads 9 as both size and norm and its predecessor reads 8 as size and 7 as trace. This does not replace Mihailescu's theorem about all consecutive proper powers. Monoidal F1 language handles the formal multiplicative skeleton; to impose phi^2=1+phi or 3^2=2^3+1 one must retain additive relations, for example in a blueprint.

## Two solvable quintics with a common root transport

Let D5(x)=x^5-5x^3+5x. For v^5=u, zeta a primitive fifth root of unity, the five x_j=v zeta^j+v^(-1)zeta^(-j) solve D5(x)=3. Then y_j=x_j^2-2 solve D5(y)=7. Conversely x=3/(y^2-y-1), by substituting x^2=y+2 into D5(x)=3. The polynomials are irreducible by shifting x by 3 and 2 respectively and applying Eisenstein at 5.

Q(zeta) contains Q(sqrt(5)), so E=Q(zeta,v) has degree at most 20; its degree is divisible by 4 and 5, hence 20. Its maps act faithfully on the five roots: a map zeta -> zeta^a sends u to u^epsilon with epsilon=(a/5), and sends v to zeta^b v^epsilon for some b. Thus j -> epsilon(aj+b). Multiplication by epsilon is a bijective reindexing of the four multipliers (a=2 gives 3, order 4). Faithfulness also follows directly because all 20 affine permutations are distinct. In particular E is the common splitting field, with group C5 semidirect C4. It is unramified outside 5 since v is the fifth root of a unit over Q(zeta). The quintic field K=Q(x_0)=Q(y_0) is totally ramified at 5 by the Eisenstein polynomial.

Put the cyclic tournament with arc differences D={1,2} on the five sheets. An affine map moves it to one of four phases aD, which are all distinct; translations preserve each phase. Converse sends aD to -aD, so identifying converses can erase Frobenius information: identity and j -> -j both fix the root marked 0 and preserve the converse class, but have different prime-power traces.

## Euler factor before the integer encoder

For p != 5, transport the five labelled sheets by Frobenius g. In the permutation space delete the invariant constant vector, obtaining the 4-dimensional representation rho. If the permutation cycle lengths are ell, the local polynomial is det(I-z rho(g))=product(1-z^ell)/(1-z). Its logarithmic prime-power coefficient, before multiplying by log p, is #Fix(g^r)-1:

| cycle lengths | trace sequence |
|---|---|
| 1,1,1,1,1 | 4 for all r |
| 5 | 4 if 5 divides r, -1 otherwise |
| 1,2,2 | 4 if 2 divides r, 0 otherwise |
| 1,4 | 4 if 4 divides r, 0 otherwise |

Thus p in {2,3,7} gives type 1,4 (multipliers of order four), 19 gives type 1,2,2, 11 gives type 5, and 211 gives identity; 5 has local polynomial 1 in the quotient zeta_K/zeta. These four streams are pairwise distinct, so any lossless coarse state for all powers needs at least four states. The multiplier phase alone does not distinguish identity from a nontrivial translation. Conversely the entire Frobenius conjugacy class isn't needed for this specific Euler readout.

The representation rho is induced from any nontrivial character chi of C5=Gal(E/Q(zeta)): restricting to that subgroup gives all four nontrivial characters and C4 permutes them transitively. Artin induction and abelian class field theory identify the Euler product with the finite-order Hecke L-function over Q(zeta) attached to chi. This is an arithmetic input stream for the previous tournament GRH coding rather than encoding already-computed complex zeros. The earlier integer-gain reservoir can encode trace+1 in {0,1,5}. Its independent toggles do not give the analytic result. A sufficient new target for this particular Hecke GRH is a bound O_epsilon(X^(1/2+epsilon)) on the signed cumulative sum over p^r<=X of (#Fix(g_p^r)-1) log p. Partial summation would continue the logarithmic derivative into Re(s)>1/2, and the functional equation would then give the other half. Each individual block having eigenvalues of modulus one says nothing by itself about that bound.

### Sources
- [Lorscheid, A blueprinted view on F1-geometry](https://arxiv.org/abs/1301.0083)
- [Mihailescu, Primary cyclotomic units and a proof of Catalan's conjecture](https://doi.org/10.1515/crll.2004.048)
- [Milne, Class Field Theory](https://www.jmilne.org/math/CourseNotes/cft.html)

Run the finite checks with node check.js.
