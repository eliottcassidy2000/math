# Tournament mask orbits are modular covers, with an exact genus-zero cutoff

This combines [the equivariant level-five cusp identification](https://github.com/eliottcassidy2000/math/blob/f5abf34d9ed31437c6f4de640eb16e6fad2294c2/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md) with the [prime MRB signed-cycle theorem](https://github.com/eliottcassidy2000/math/blob/23125ed3abb30f9644a208ffd4a3d35a437ce344/research/mrb-prime-radical-tournament-mask-fermat-criterion.md). The generalization keeps the modular Borel action; it does not assume PSL₂(F_p) acts on p letters for other primes.

Fix p≥5 prime, m=(p−1)/2, and the tournament masks that choose one of each {d,−d} in F_p^×. In G=PSL₂(F_p) use the Borel B stabilizing the first coordinate line and its unipotent U. The action on differences is conjugation on U: the image of a diagonal a,a^(-1) multiplies by a². Thus B/U is exactly the square multipliers, not the whole multiplier group. Induce the mask set along B→G. A square-multiplier orbit of length t gives one transitive piece G/H_t, where H_t contains U and diagonal entries whose images under squaring stabilize that orbit. H_t has index t in B; upstairs in SL₂ its diagonals lie in the unique subgroup A⊂F_p^× of index t (which contains −1).

Precisely the t|m with m/t odd occur. The number of pieces at t is
```
1/t · Σ_{d|t, t/d odd} μ(t/d) 2^d .
```
Indeed a full multiplier orbit of length 2t splits into two square orbits of length t. Signed words of length 2t with advancing t complementing every bit number 2^t. Sorting these words by least period 2d gives the relation 2^t=Σ_{d|t,t/d odd} P(d), where P(d) counts words of exact period 2d and extending by an odd number of half-periods preserves the rule. Möbius inversion gives P(t), and P(t)/t counts the square orbits. This also proves that every induced piece is a full cusp cover G/U if and only if p is a Fermat prime (including all known prime examples, with no claim they exhaust the list).

## The compactified covers

Take the preimage of H_t in PSL₂(Z) and compactify its associated modular curve. Cusps, their widths, and elliptic points can be counted just from the G-set:
- G/H_t can be represented by nonzero vectors (x,y) modulo multiplication by A. The degree is (p+1)t. Acting by U leaves exactly t classes with y=0 fixed and permutes the others in t orbits of length p. Thus there are 2t cusps, t of each width 1 and p.
- A lift of the modular order-two element has eigenvalues ±i if split. The order of A is 2m/t, with m/t odd, so it never contains an element of order four. Hence no order-two elliptic points survive.
- The order-three element acts with split eigenvalues of order 3 or 6 exactly when 3|m. Both eigenvalues lie in A iff 3|m/t. In that case the two eigenspaces each give t fixed classes. Otherwise there are none. Write e₃=2t·1_{3|m/t}.

The orbifold Euler characteristic of the punctured curve is −(p+1)t/6, via −1/6 for PSL₂(Z) (equivalently index 2(p+1)t times −1/12 in SL₂(Z)). Since there are 2t cusps and each order-three point subtracts 2/3, the genus is
```
g(p,t)=1+(p−11)t/12 − (2t/3)·1_{3|m/t}.
```
In the first branch genus zero requires (11−p)t=12; this gives (p,t)=(5,2),(7,3). In the second it requires (19−p)t=12 and 3|m/t; this gives (7,1),(13,2). **Those four are all the genus-zero pieces.** At level five there are two such pieces, both 12-element cusp sets, agreeing with the two labeled icosahedral orbits. At level seven there are two size-8 pieces and two size-24 pieces, all genus zero. At 13 the two smaller size-28 pieces are genus zero and the full width-six pieces have genus two. Thus the Fermat no-phase-loss condition and compactified genus zero already separate at 7 and 17.

The group used for the induced cover is the matrix group acting on cusp labels. The number of ordinary unlabeled tournaments plays no role in the formula, and the modular genus cutoff does not bound Fermat primality.
