# A sharp height bound for marked invariant lifts

The [whole-group fixed-class test](https://github.com/eliottcassidy2000/math/blob/7fe3eb1bad85db47344efcf1cf26147d32e2e1cf/research/balanced-cut-multiview-fixed-lifts-eight-slot-local-global-obstruction.md), independently derived in [Hadamard’s comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md), decides whether the same marked comparison class admits a common integral fixed lift. It does not decide its height. Here the height cost is exact.

**Theorem.** For a permutation action with orbit lengths ℓ_i and gcd g, put w_i=ℓ_i/g and Δ=max_i w_i. Every balanced-cut class that admits an integral fixed lift admits one of coordinate sup height at most **Δ**. This bound is best possible for every Δ≥1. Already with two orbits, a class with an unmarked height-one representative can require common fixed height Δ. Thus checking liftability does not make the height cost disappear.

Take an orbit-constant binary representative b of the desired class with sum w_i b_i even (replace by the complement first if that is the liftable representative). The target is to solve
```text
sum w_i z_i=0,   z_i≡b_i mod2,   max |z_i|≤Δ.
```
The proof keeps the given representative and gives an explicit lift.

## Choose one anchor and walk in its residue group

Choose an anchor * with w_*=Δ. For all other indices initially take y_i=0 when b_i=0 and y_i∈{−1,1} when b_i=1, choosing signs greedily against the running sum. Then U=sum_(i≠*) w_i y_i has |U|≤Δ. The required correction is
```text
sum_(i≠*) w_i t_i ≡ −(U+Δ b_*)/2   (mod Δ),
z_i=y_i+2t_i (i≠*),   z_* = −(U+2 sum_(i≠*) w_i t_i)/Δ.
```
The numerator on the right is even by the chosen parity. Since the w_i have gcd one, the nonzero generators ±w_i mod Δ give a connected undirected Cayley graph on Z/Δ. If Δ=1 take every t_i=0. Otherwise that graph has diameter at most floor(Δ/2): a connected finite vertex-transitive graph has no cut vertex (a spanning-tree leaf is not a cut vertex), so any intermediate distance layer separating a pair at distance D has at least two vertices, and Δ≥2D. Walk along a shortest path to the required residue. Its signed step counts give t with sum |t_i|≤floor(Δ/2), using only w_i<Δ. This makes z_* integral with its required parity b_*.

For Δ odd, every nonanchor height is at most 1+2 floor(Δ/2)=Δ, and the anchor satisfies |z_*|≤1+2 floor(Δ/2)=Δ. For Δ even the anchor bound improves to
```text
|z_*| ≤ [Δ + 2(Δ−1)(Δ/2)]/Δ = Δ.
```
All other heights are already at most Δ unless one coordinate uses t_i=±Δ/2 and its initial bit is 1. In that exceptional case no other t is nonzero, and reversing the sign of t_i preserves the congruence (the change is Δ w_i). Pick the sign opposite to y_i. The height there is then Δ−1, and the anchor bound is unchanged. This proves the exact bound.

## Extremizers

For Δ≥2 use two orbits with lengths 2Δ and 2(Δ−1). The normalized weights are coprime. Choose parity bits (Δ−1,Δ) mod 2, one on and one off. The two orbit lengths are even, so this is an even representative of Q. The fixed-lift equation has only
```text
(z_1,z_2) = t(Δ−1,−Δ)
```
and the mark forces t odd. The complement is not liftable, because the normalized total 2Δ−1 is odd. Thus the exact least fixed height is Δ. Dropping the fixed constraint allows height one by balancing plus and minus within the illuminated orbit. For Δ=1 use four singleton orbits and a class with exactly two illuminated coordinates of height one.

### Every cyclic check can be height one while the common optimum is unbounded

Take G=(C₂)^d, d≥2, acting regularly on one orbit of size 2^d and through any nontrivial character on a two-point orbit. Light the large orbit and leave the small orbit dark. The normalized weights are (Δ,1), with Δ=2^(d−1). A common fixed lift therefore has z_large odd and z_small=−Δ z_large, and its minimum height is exactly Δ (the complement violates the normalized parity). But every nonidentity g splits the large orbit into 2^(d−1) swaps; give half of those pairs +1 and half −1 and keep the small orbit zero. This is a g-fixed lift of height one. The identity is equally easy. Hence **all cyclic heights are 1, yet the common height grows without bound even when the common obstruction is zero**. This is a cardinality-and-height loss in the same marked comparison, not just a failure to choose one cyclic chart.

The eight-slot no-lift example can likewise be made height-one at every cyclic check: light the three pairs carrying the distinct nonzero characters, leaving the repeated pair dark. Every nonzero group element swaps exactly two lit pairs (give them opposite constant signs) and fixes the third lit pair (give its two entries opposite signs). Global parity is still odd on the three lit orbits, so a common fixed lift does not exist.

This gives a finite counterexample to any rule bounding the height by the order of the obstruction quotient alone: the obstruction can vanish but the marked representative still moves from height one to Δ. The quotient orbit sizes, not a choice of rational coordinates, fix that price. Compare the [fraction-free Walsh comparison](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96) and the [finite proper/paired Artin tests](https://github.com/eliottcassidy2000/math/blob/7fe3eb1bad85db47344efcf1cf26147d32e2e1cf/research/balanced-cut-multiview-fixed-lifts-eight-slot-local-global-obstruction.md). This is not a bound for an arithmetic shtuka or a construction of a mixed-characteristic Frobenius.
