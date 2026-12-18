# A primitive polynomial remainder reduces the Smith problem to its residue degree

This extends the [affine-remainder calculation for equal-sum triple charts](https://github.com/eliottcassidy2000/math/blob/b6d3b56d7b367663eebfaee5bab6f395ee186612/research/absolute-shtuka-six-mark-equal-sum-hidden-second-coefficient.md). This is local integral interpolation, not a global shtuka construction.

Let R be a complete DVR with uniformizer π and residue field k, and let P,Q be monic polynomials with disjoint sets of roots in an algebraic closure of the fraction field. Write n=deg P, A=R[T]/P and r=Q mod P, the representative of degree <n. Let c be its minimum coefficient valuation, and let d be the degree of the nonzero reduction of r/π^c mod π. Then precisely n−e Smith exponents of multiplication by Q on A equal c, where

    e = deg gcd(P mod π, (r/π^c) mod π) ≤ d.

The other e exponents are c plus the exponents of a multiplication problem of size **d**, not n. In particular all but at most d of the original slots are fully determined by one coefficient valuation. This explains the affine law (d≤1) and the two-dimensional hidden part after a quadratic remainder, even when its degree over the fraction field is larger.

## Proof by restricted Weierstrass division

Put U=r/π^c. Reduction modulo π gives k[T]/(P̅,U̅) as the cokernel of primitive multiplication, so e is exact. In the ring R⟨T⟩ of restricted power series (coefficients tend to zero π-adically), U factors as V·W, where V is a unit and W is a monic polynomial of degree d, by Weierstrass preparation, or by the digit construction below. Evaluation in A is defined since T is integral and A is finite free and complete over R. The morphism sends units to units. Moreover restricted division by each monic polynomial identifies R⟨T⟩/(P,U) with R[T]/(P,W). Thus the primitive cokernel equals the cokernel of multiplication by P mod W on the d-dimensional algebra R[T]/W. Both multiplications have nonzero determinant: the original r is invertible over the fraction field, and the cokernels are finite. A d×d Smith matrix therefore suffices. Add n−d formal unit entries if necessary to make n exponents, then add c to every exponent. The reduction to d is honest even when e<d: the d×d matrix already records the additional unit entries.

For the restricted factorization one may start with W̅ the monic normalization of U̅ and V̅ its scalar leading coefficient. Suppose U≡VW mod π^s with W monic and V mod π a scalar. The digit error E=(U−VW)/π^s mod π is a polynomial over k. Divide E by W̅. Use the quotient as the next digit of V and the remainder divided by V̅ as the next digit of W. Iterating gives convergent V,W, and constant nonzero reduction makes V invertible by a geometric series. Monic restricted division itself follows modulo each π^s by polynomial division: a restricted series becomes a polynomial at each precision, and the unique remainders agree under reduction.

## A finite precision stop rule

If L is the valuation of the original resultant, the sum of the primitive exponents is L−nc. Compute W modulo π^(L−nc+1), perform the d×d multiplication and read it at the same precision. This suffices because every primitive exponent is at most their sum; valuations of the relevant determinantal divisors are determined before that precision. The construction does not need a choice of independent lifts for the individual roots or for different minors.

This is the finite analogue of preserving a named local state only when it affects gluing: the prior [origins of the Smith seam](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) kept the full multiplication matrix, while this compression retains its primitive remainder up to precisely the degree visible modulo the uniformizer. It does not assert that an arbitrary Smith fiber can be achieved by changing marked roots.
