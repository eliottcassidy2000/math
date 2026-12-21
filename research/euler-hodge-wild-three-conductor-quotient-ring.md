# Ring structure of the wild ternary conductor quotient

Start from the [conductor calculation](hadamard-hodge-wild-three-crossed-order-conductor.md). On the three-coordinate component put `τ=Tr/3`, `J=3 ker τ + 3^s Z₃`, and write the conductor as `(3^s,3,π^e)`. The cases `(d,s,e)` are `(3,2,6),(4,2,5),(5,3,7)`. The quotient is not just a group of cardinality 81, 27 or 243. As a unital ring it is respectively
```
(Z/9)  ⋉ F₃²,
(Z/9)  ⋉ F₃,
(Z/27) ⋉ F₃².
```
Here the right summand is a square-zero ideal, and the left summand acts on it by reduction mod 3.

Indeed, the diagonal scalar section and the cubic-only ideal identify the conductor quotient with the split extension of `Z/3^s` by `J/π^e O`. The second rational coordinate holds no extra data since it is congruent to the first mod 3. The scalar section is well-defined because `3^s O ⊂ π^e O` in all cases. For d=3,4, `J⊂π³ O`, so `3J⊂π⁶ O` and `J²⊂π⁶ O`, both killed by the conductor.

For d=5 use its different `D=π⁵ O`: `π O = 9 D^(-1)`, so `Tr(π O) ⊂ 9 Z₃` by trace duality. Reduction of τ mod 3 therefore agrees with ordinary residue reduction on O (it agrees on scalar representatives, and kills πO). Hence `ker τ ⊂ π O` and `J ⊂ π⁴ O`. Now `3J⊂π⁷ O` and `J²⊂π⁸ O`, again both killed by the conductor. The ideal is consequently an F₃-vector space in all three cases. The trace coordinate splits O as Z₃ plus ker τ, giving `[O:J]=3^(s+2)`, so the dimension in general is `e−s−2`, which is 2,1,2 in the listed cases.

The quotient has embedding dimension and socle dimension respectively 3, 2, 3 in these cases; its maximal ideal has nilpotence index s. The local rings are thus all non-Gorenstein. The difference between d=3 and d=4 survives not just as a different conductor exponent but as one additional square-zero direction. This is an elementary invariant of the spectral coefficient order, not a claim about the geometric cycle image.
