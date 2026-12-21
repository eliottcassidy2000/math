# Short-walk shear collisions force a shared divisor direction or two thick tori

The [first-return census](https://github.com/eliottcassidy2000/math/blob/23799528293e1301e7f0d27db53938c6ba661624/research/cauchy-riesel-grid-shear-global-delay-census-550.md) separates shear tori by their return moments. Here is an exact restriction on how a late collision can start. The relevant square-grid invariant is the shortest nonzero ℓ¹ length in the kernel lattice.

Let q be a unit mod n and L_q={(a,b)∈ℤ²:a+qb≡0 mod n}. Suppose two inequivalent unit shears have identical moments through r, r²<n. Then either both lattices have no nonzero vector of ℓ¹ length ≤r, or, after reflecting and swapping axes, they have the same shortest vector v=d(a₀,b₀), with d>1, d|n and gcd(a₀,b₀)=1. In the second case both shears satisfy the *same* primitive congruence
```
a₀ + q b₀ ≡ 0 mod n/d,
```
and b₀ is a unit mod n/d. Thus each such early collision with a short relation lies in a definite divisor bank of lifts, rather than coming from two unrelated directions. In particular a collision at prime n in this window has to lie in the first alternative.

Proof. A pair of vectors of ℓ¹ norm ≤r has determinant at most r²; in L_q its determinant is a multiple of n. Therefore all such vectors lie on one line. The first nonzero length ℓ≤r has just two opposite shortest vectors. Moments below ℓ only count plane walks with zero displacement. At ℓ the surplus is exactly 2 binom(ℓ,|a|) if the vector is (a,b): a shortest walk to that displacement uses no backtracking. The binomial coefficients increase strictly on the first half up to the symmetric middle, so equality of the moments identifies {|a|,|b|}. Coordinate swaps and sign changes give exactly the allowed shear equivalences; use them to align the vectors. Its primitive integer direction w=(a₀,b₀) has the property that the least positive m with m w∈L_q is the additive order of a₀+q b₀ mod n. Shortestness forces that order to be d, so d|n and the claimed congruence follows. A prime divisor of n/d dividing b₀ would also divide a₀, which is impossible. Finally d=1 forces the two aligned shears equal mod n.

The result gives a geometry-first split for the conjectured global delay ceiling: nonprimitive short vectors fall into a common divisor family, whereas two lattices without any vector in the small diamond require a different argument. It does not claim the eventual n/4 or n/5 upper bound. This is a return-walk result for square-grid tori, not a Riesel covering construction.
