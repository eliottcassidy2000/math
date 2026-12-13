# Odd-rank optimal Frobenius covers: exact zeta factors and quantized seam size

Use the [optimal proper-coset budgets and their equality cases](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b). Let G be elementary abelian of order p^(2s+1), s≥1, and V=G* its F_p-dual. A covering menu consists of proper subspaces W≤V, with one coset action G/W^⊥ for each entry. In an optimal menu, choose a largest W. Count it together with the other big spaces: let there be L+1 spaces of dimension s+1 and S=p^(s+1)−pL spaces of dimension s. When L>0, every overlap lies on a single line ℓ, which belongs to all L+1 big spaces and none of the small spaces. When L=0 there is no overlap, so the formulas with coefficient L do not depend on any choice of ℓ.

## Every optimal cover gives a positive divisor identity

The permutation character of a menu entry W is the sum of the irreducible linear characters in W. Every nonzero direction is covered once except those on ℓ, which are covered L+1 times. Zero is covered S+L+1 times. Hence the exact identity is
```
Σ_W χ_(G/W^⊥) = reg_G + L χ_(G/ℓ^⊥) + S·1.
```
In particular for a Galois extension K/Q with group G, the product of tested field zetas is ζ_K · ζ_(K^(ℓ^⊥))^L · ζ^S. This proves positive Dedekind-factor sufficiency for *every* optimal menu, including overlapping menus, not only the exhibited spread-like construction. RH descends from K to the intermediate factors by Aramata–Brauer, and testing the product detects RH for K.

Subtract the constant S from the prime weight of the menu. This is safe because the residual zeta product is exactly ζ_K · ζ_(K^(ℓ^⊥))^L, with no zeta division left in the residual identity. At split primes the weight is p^(2s+1)+pL, at nonsplit primes with Frobenius in ℓ^⊥ it is pL, and elsewhere it is zero. The principal slope is 1+L. The [positive one-sided prime-knot lemma](dedekind_rh_one_sided_frobenius_coloring_knots.md) now uses density 1/p when L>0, or only the split primes when L=0. The even-rank optimal menus are spreads and have the corresponding split-only residual read after subtracting their trivial multiplicity excess.

## Hyperplane balance forces quantization

For a hyperplane H not containing ℓ, no big space lies in H. Let A(H) be the number of small spaces wholly contained in H. Count vector incidences with H in two ways. From the covering multiplicities the total is p^(2s)+S+L: at nonzero vectors H intersects ℓ trivially, and at zero there are S+L extra occurrences. From the dimensions of intersections it is
```
(L+1)p^s + S p^(s−1) + A(H)(p^s−p^(s−1)).
```
Equating them gives **A(H)=p−L/p^(s−1)**. In particular L is divisible by p^(s−1). Thus an overlapping optimal cover can have seam excess only at one of the p grid points p^(s−1),2p^(s−1),...,p^s. This is a necessary condition, not a construction of all intermediate values.

For H containing ℓ, let B(H) count big spaces wholly contained in it. The same count gives A(H)+pB(H)=p. Thus there is either one big space and no small one, or no big space and exactly p small ones. For a nontrivial Frobenius element g, take H=ker evaluation at g; the two formulas give the exact arithmetic weight directly from local incidence.

Both endpoint values do occur. For L=0 use the multiplication-graph optimal partition in the cited note. For L=p^s choose a spread of the 2s-dimensional quotient V/ℓ (e.g. the lines of F_(p^s)² over F_(p^s)); take full preimages of its p^s+1 members. This has S=0 and all overlaps equal ℓ. The intermediate construction problem and the actual prime lower bounds remain open in this note.


## The binary rank-five intermediate value is impossible

For p=2,s=2, the divisibility leaves L=0,2,4. We rule out L=2. Write V=U⊕X with X of dimension two and project U to U/ℓ, also dimension two. The two additional large spaces project to graph maps X→U/ℓ whose difference is invertible. A shear and changes of basis make these maps 0 and I. Every small graph f:X→U must now have both its projection A:X→U/ℓ and A−I invertible, or it would meet one of the two large spaces off U. In GL2(F2) the only such A are the two elements of order three, A and A²: cyclically permuting the three nonzero vectors is the only way to fix none of them. For each x≠0 their two images exhaust the two quotient positions not covered by 0 and I. Both lifts in U of either position must therefore be filled by two small graphs with that same projected map. The difference of those two lifts is a linear functional X→ℓ. It has a nontrivial kernel, so two such graphs necessarily meet off U. Contradiction. Thus the smallest higher odd binary rank already has only the two endpoint solutions, although the hyperplane congruence alone allows a midpoint.
