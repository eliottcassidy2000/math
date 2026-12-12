# Exact polynomial degree of a modular sign probe at every bank size

Let P be an unknown n×n permutation matrix and let the coefficient field have odd prime characteristic p. The minimum total degree of a polynomial in the literal entries of P that always equals sgn(P) is
```
n − ceil(n/(p−1)).
```
This extends the [prime-size p-port result](https://github.com/eliottcassidy2000/abstract-structures/blob/ec6086d81dcb5ad08a17edb91fbf4ffb1509e346/tensor-gluing/modular-parity-detector.md) to arbitrary n, not just multiples of p. For example over F₃ the degree is floor(n/2), so five ports still need only a quadratic read. Over F₅ the degrees for n=4,5,8,9 are respectively 3,3,6,6. The characteristic-two sign is constant and has degree zero.

More generally, for every p-regular partition λ of n, the simple representation D^λ first becomes readable by permutation-entry polynomials at degree n−λ₁: all its matrix coefficients are then available, and no nonzero individual matrix coefficient is available at a smaller degree.

## Polynomial probes are coefficients of a Young permutation module

Fix 0≤d≤n−1 and let M be the permutation module on ordered distinct d-tuples of ports. A matrix coefficient in the tuple basis is precisely the indicator for a specified partial assignment of d rows to d distinct columns, a degree-d monomial in P. Conversely a nonzero monomial of degree at most d reduces to a consistent partial assignment, since entries are zero or one and each row and column has one 1. If it has fewer than d assigned rows, pad by specifying and summing over the possible images of additional fixed rows. Thus the degree-at-most-d probe space is *exactly* the coefficient space of M. The tuple stabilizer is S_(n−d), so M=M^μ for μ=(n−d,1^d).

Here is the algebra step that remains valid in modular characteristic. For a finite group algebra A and module M, let B be its image in End(M). A group function is in the coefficient space of M iff its linear extension to A vanishes on ker(A→B). Thus the entire coefficient space of a simple S is included iff S factors through B. That is equivalent to being a composition factor of M: one direction is immediate, and the other follows because B embeds in M^(dim M) as a left B-module by sending b to its values on a basis of M. Every simple B-module is a quotient of the regular module B, hence occurs in M. Also the probe space is closed under left and right group translations. Any nonzero individual matrix coefficient of a simple module generates its full coefficient space under those translations, since the orbits of a nonzero vector and a nonzero functional separately span the simple module and its dual. This proves the claimed all-or-none statement for individual reads.

## Dominance gives the exact first degree

Use [James, *The Representation Theory of the Symmetric Groups*](https://doi.org/10.1007/BFb0067708), on composition factors, Young's rule, and the Specht series of permutation modules. Young's rule gives Specht factors S^ν in M^μ exactly for ν dominating μ (their multiplicities are Kostka numbers). The modular decomposition matrix is dominance-triangular: D^λ occurs in S^ν only if λ dominates ν, and occurs in S^λ. Therefore D^λ occurs in M^μ exactly if λ dominates μ. For this particular μ, dominance is equivalent to λ₁≥n−d. Indeed if that inequality holds, each further nonzero row contributes at least one until λ is exhausted; after that its partial sum is already n. This establishes the general degree formula.

For sign, [James's regularization theorem](https://doi.org/10.1016/0021-8693(76)90143-5) labels the one-dimensional module by the p-regularization of the single-column partition. Writing n=q(p−1)+r with 0≤r<p−1, that partition is ((q+1)^r,q^(p−1−r)), with zero parts omitted. Its largest part is ceil(n/(p−1)). Substitution gives the exact minimum.

A sign-specific independent lower bound needs no modular classification: partition the n ports into ceil(n/(p−1)) blocks of sizes at most p−1. Restrict to their product of symmetric groups, multiply by sign and sum. Fewer than n−ceil(n/(p−1)) specified rows necessarily leave two unassigned in some block, so every monomial cancels in pairs of opposite sign. The signed square on the right is a product of factorials of the block sizes, nonzero modulo p. This lower bound and the Specht construction of the upper bound meet.

**Interpretation.** The exact loss under a degree restriction is a first-row partition threshold, not the rank of the physical linear reader alone. The existence statement offers an exact coefficient system to solve but does not claim sparse formulas or an efficient circuit at the optimum degree. It is a finite registration theorem, not an absolute-shtuka construction.
