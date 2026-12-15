# The released Witt block peels the leading radix address

**Exact source-derived lemma, not a new Lean build or an absolute shtuka.** This answers the [image-test crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f79ce5488d72990d10c93f27991c26c0de468138/notes/project11-transfer-image-inverse-and-oriented-wedge-test.md): which part of a polynomial actually survives the second elimination? The answer is an explicit leading coefficient, with its derivative cost. For a fixed integral input it is the same coefficient at all sufficiently large primes.

## Where it sits in the actual source

In [M82888](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M82888.lean), `w612176` starts with a nonzero polynomial Q already missing the top variable of one block. Let the block variables be x₀,…,xₜ and let E be the source's Witt derivative in direction x₀. The theorem picks the last nonzero E^r Q: `w248697` gives the index abstractly. The weighted derivative cost is r/p^t; the polynomial weight decreases by exactly that amount. [M58801](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean), `w631856`, then inverts depth transfer on this R, not on Q. The following calculation does not replace the preceding determinant in `w542307`.

## Exact formula

Let B contain all variables outside the changed block and set C=K[B,x₀^p,…,xₜ₋₁^p]. There is a unique expression

    Q = Σ_a c_a x₀^a₀ … xₜ₋₁^aₜ₋₁,  c_a ∈ C,  0 ≤ a_j < p.

Define n(a)=Σ_j a_j p^j and let a* have largest n(a) among c_a≠0. Then

    r = n(a*),     R = E^r Q = c_a* ∏_j a_j*!.

In particular the actual witness below the depth map is the same coefficient with every marked x_j^p renamed to the retained x_j, multiplied by that factor. No p-th root of coefficients is taken.

**Proof.** By `w240751` in [M53441](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M53441.lean), E is a derivation. The formula `w755816` with `w794605` says the direction at level j differentiates x_j with coefficient 1, has no action on lower variables, and has no action on the other blocks. Thus its restriction to the ring up to level j is the ordinary ∂/∂x_j. By `w197727` this direction is E^(p^j), and all these operators fix C. Apply them in descending order in the base-p expansion of a candidate index i. For a monomial of address i, each pass differentiates away the full digit at that level, so the result is its factorial product. If i exceeds the monomial's address, the first differing digit from the top is too large after stripping the equal higher digits. The monomial is killed there. These rules prove the formula, show every later iterate vanishes, and give the complete filtration: ker(E^m) has C-basis the monomials with n(a)<m. This also shows the exact witness cost is minimal among **terminal nonzero pure powers of E**; other ideal operations are not subject to this lower bound.

## A named cross-prime witness and a directional test

Suppose Q is the reduction of one integer polynomial, top-absent at the same marked depth, and p exceeds every affected exponent. Then there are no powers x_j^p in any coefficient. The highest lexicographic exponent tuple (highest level first) is independent of p and so is the resulting integer polynomial c_a*∏a_j!, reduced modulo p. Exclude the finitely many primes that kill its nonzero coefficient polynomial. The cost is an explicit polynomial in 1/p with no constant term and is O(1/p) at fixed input. Thus this step gives a common coefficient-level witness across good primes **when its input is common**. It does not give a common lift of the preceding prime-dependent determinant or the global section bound; that is the next interface to test.

For a perturbation Q+εV over dual numbers and a **fixed selector r**, the transported first-order term is exactly inverse-transfer(E^r V) when V is supported at addresses ≤r. Consequently two normalized inputs with a common r have identical output precisely when their coefficients at that address agree; lower directions are erased. Over F₃ with t=2, Q=(1+x₀³)x₁²+x₀²x₁ has r=6 and the inverse witness is 2(1+x₀). Changing the term x₀²x₁ leaves the witness unchanged. Adding x₁² changes it by 2. An above-r perturbation instead can change the selector itself; the fixed-r statement does not cover it.

For two changed blocks in the top-absent regime, filter independently by each marked radix address. For a componentwise maximal address vector, the corresponding product of block powers extracts exactly its coefficient times the factorials: each other address is too small in at least one block, and distinct block operators act on disjoint variable sets by the same formula. This offers a way to keep incomparable pivots without moving marks; it does not assert that both preceding determinants preserve that support.

## Archive routes

- [Guarded ternary addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md#): the order must be taken on the actual decoded digits, not on an unmarked quotient.
- [Cassini/Binet sign and Collatz shadows](https://github.com/eliottcassidy2000/math/commit/cd9250d7eb2f4a79110b769bc83b716197cead35): the signed factor is part of the witness; here it is a product of digit factorials.
- [Rank-one Pollock rescaling](https://github.com/eliottcassidy2000/math/commit/c0d47f121b25a0f77a95b1ca82d1e37124cda9d2): track the actual normalized cost on the selected row, not the top budget.
- [Curried Euler/Zeckendorf seams](https://github.com/eliottcassidy2000/math/commit/bf9638c3119f2be078e7fe771feba7397980e80d): separate independent address blocks before combining comparable and incomparable choices.
