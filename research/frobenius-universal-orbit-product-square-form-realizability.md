# Universal orbit-product criterion for Frobenius square-form charts

Let V=F₂[t]/(t^n), J=1+t, n≥2. Let q be any J-invariant quadratic form, and B its alternating polarization. An orientation may use an invariant direction set S contained in {q=1}. We ask when it comes from a pure-switching chart with the marked square form q, i.e. from the extension E of V by {±1} with that square form. For spanning S this is also a necessary test on any chart with square form q. This generalizes the separate [rank-four](https://github.com/eliottcassidy2000/math/blob/4aadcc108e2e0d1fd1bce1c38e9dd7adb0dde50f/research/euler-frobenius-rank-four-chart-attains-threshold.md) and [rank-six](https://github.com/eliottcassidy2000/math/blob/7358f597ff82f678a609e21277ee79021eb9f86f/research/euler-frobenius-rank-six-chart-ceiling.md) constructions: testing an explicit sign cocycle on every orbit is not necessary.

**The universal test.** If B is degenerate or n is not a power of two, every such S is realizable. If B is nondegenerate and n is a power of two, S is realizable iff it does not mix a valuation-zero direction with a positive-valuation direction whose orbit sum is nonzero. For n≥4 the only such positive active valuation is exactly n/2, so for a fixed nondegenerate q the largest allowed S is obtained uniquely by deleting that full middle layer. The price is exactly **2^(n/2−1)** directions.

## Multiply the signed orbit in order

A lift ρ of J to E exists because J preserves q and q determines the marked central extension (squares and commutators of basis lifts give a collection presentation). Write z for the central minus sign. For a direction a with orbit length L, choose a lift e and set e_i=ρ^i(e), i=0,...,L−1; write ρ^L(e)=z^λe. Set P=e₀e₁...e_(L−1), projecting to s=ΣJ^i a. Rotating the product gives
```
ρ(P) = z^(λ+B(a,s)) P.
```
Only e₀ is moved across the other terms, and the sign is their total commutator with e₀, namely B(a,s). If s=0 then P is central and λ=0. If s=v=t^(n−1), write τ for the sign change of ρ on either lift of v. Then
```
λ = τ + B(a,v).
```
The orbit sum is t^(L−1)a, so s is either 0 or v, and s=v precisely when L=n−val(a). Twisting ρ by a linear character with value 1 on v toggles τ. Thus a lift closing on every active orbit exists iff all rollover directions in S demand the same value of B(a,v). Once it exists, assign either sign on each lifted direction orbit and use a section s(x) with the usual f(s(x)^−1s(y)) orientation. Necessity for a chart with spanning support follows from its unique signed Jordan lift and the same product identity.

## Where the conflicting demand actually lives

The radical is J-invariant, so if nonzero it contains v. Always B(tV,v)=0 by J-invariance. If B is nondegenerate then B(1,v)=1. Thus the sole difference between demands is that valuation zero asks for τ=1 when n itself is a power of two, while positive rollover valuations ask for τ=0. All nonrollover orbits close regardless of τ.

Suppose n=2r is a power of two, r≥2, and B is nondegenerate. The adjoint of multiplication by t is t/(1+t), so B(t^iV,t^jV)=0 if i+j≥n. By q(tx)=B(x,tx), this gives q=0 on t^(r+1)V, while
```
q(t^r) = B(t^(r−1),t^r) = B(1,t^(n−1)) = 1.
```
Also B(t^rV,t^rV)=0, so exactly the whole valuation-r layer is positive there. All positive rollover valuations exceed r except r itself, because n−i must be a positive power of two. Finally v pairs to 1 with every unit a, and q(v)=0. Adding v flips q on the valuation-zero layer, which therefore has 2^(n−2) active directions. Removing all of those is strictly more expensive than removing the middle layer of size 2^(r−1). Both allowed supports are realized by selecting τ appropriately. In particular **no full nondegenerate square-form support is realizable at a dyadic ambient depth n≥4**, regardless of its Arf invariant. For n=2 the test still applies as stated, and the anisotropic form reproduces the four-address obstruction.

## Transfer

The full ordered product records the missing bit without separately normalizing any local orbit lift. This is a finite version of Mac Lane's distinction between coherent brackets and zero defect; the commutator is the actual carry. It also uses the same two registers as the Ferrers allocation (valuation and actual sum) and the deepest named seam in the tournament bank. It classifies fixed square-form realizability; classification or counting of the invariant forms themselves is a separate task. No new halting reduction is asserted.
