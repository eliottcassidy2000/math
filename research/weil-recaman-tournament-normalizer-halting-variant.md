# A Recamán-clock tournament normalizer tower detects halting

**Proved variant.** There is one fixed computable, countable, locally finite 3-group K and one fixed computable edge-colored tournament with vertex set K. Given a machine M, a uniformly decidable initial subgroup H₀(M) defines a relative normalizer tower inside K. The tower stabilizes at a finite stage exactly when M halts; otherwise its first stable stage is ω. This is equality of **named subgroups of K**, not eventual isomorphism of abstract groups. It does not give a finite seed for the ordinary iteration G↦Aut(G).

## 1. A finite clock of depth j with optimal nilpotency class

Set Aⱼ=Z/3ʲZ and Kⱼ=Aⱼ⋊⟨b⟩, where b has order 3ʲ⁻¹ and acts by multiplying by 4. The action is well-defined: v₃(4^(3ʳ)−1)=r+1 by induction, cubing at each step. For 0≤k≤j set
```
P(j,k) = 3^(j−k) Aⱼ ⋊ ⟨b⟩ .
```
For k<j conjugation by (a,bᵐ) preserves the translation subgroup and sends b to (−3a,b), so the normalizer is exactly P(j,k+1). The formula also holds at k=j with k+1 clipped at j. This gives an exact clock of depth j starting at the complement. For j=1 the clock is 1<C₃. For j≥2 its successive lower central subgroups are 3Aⱼ,3²Aⱼ,…,3ʲAⱼ=0, so Kⱼ has nilpotency class j.

This class is optimal for the mechanism. In any ambient group of nilpotency class c, the i-th normalizer of a subgroup contains Zᵢ, the i-th upper central subgroup: once Hᵢ contains Zᵢ, a central element modulo Zᵢ normalizes Hᵢ. Thus all towers in a class-c ambient group hit the ambient group by stage c. A uniformly bounded class cannot support the construction's unbounded clocks, even if the ambient group itself is infinite.

## 2. Recamán's archive supplies a clock, not a halting oracle

Use the exact visited-set rule from the [852655 landing-gate and tournament archive](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md). Let tⱼ be the time of the j-th strict positive height record, starting at a₀=0. The first eight times are 1,2,3,5,6,7,9,11. They form a total computable cofinal clock: successive positions are nonnegative and have difference in absolute value n at step n, so the running maximum at time n is at least n. No unresolved Recamán coverage or omission claim is used.

Let K be the restricted direct sum of the Kⱼ. In coordinate j choose the complement P(j,0) if M has not halted by step tⱼ, and otherwise take Kⱼ. This defines H₀(M) as the restricted direct sum of the chosen subgroups. To test membership of a finite-support tuple, only bounded simulations at the finitely many occupied coordinates are necessary. Normalizers distribute over these restricted direct sums: necessity is tested on elements supported at a single coordinate, and sufficiency follows coordinate by coordinate.

If M first halts at time T, the active coordinates are exactly the initial segment with tⱼ<T. The height is their number h, including h=0. If M never halts all coordinates are active. Every finite stage n is then strict, witnessed already in coordinate n+1. At the union of the finite stages every finite-support tuple has appeared, so Hω=K. The ambient K is locally finite: every finite set of tuples lives in a finite product. Using the ordinary clock tⱼ=j instead simply recovers the time up to a one-step convention. The Recamán clock compresses time while retaining the exact finite-versus-infinite distinction; this does not show that Recamán simulates a machine.

**Finite-window variation.** Keep only the first L coordinates. The result is a finite marked tower of height min(h,L), or exactly L if M does not halt. Its first L stages cannot distinguish nonhalting from a halt later than the last checkpoint. These uniform finite truncations preserve the bounded-time test but do not replace one infinite ambient group by one finite seed.

## 3. Exact tournament reformulation by releasing a mark

All nonidentity elements of K pair without fixed points under inversion. Choose one representative s from each pair {s,s⁻¹}, orient x→xs with color s for every x, and use the same colored tournament throughout. Its color-preserving automorphisms are precisely left translations: a color-preserving map f obeys f(xs)=f(x)s for each representative and for its inverse, hence f(x)=f(1)x.

For a subgroup H≤K let P(H) be its partition into orbits Hx under left translation. A left translation g preserves this partition precisely if gHg⁻¹=H. (The image of the identity orbit must be the orbit Hg of g.) If the identity orbit H is also distinguished, the stabilizer is H itself. Thus from a partition with a distinguished identity block, first release that block mark and then repartition by the resulting automorphism group. Iterating this reset produces exactly the relative normalizer tower. The color and partition are essential to this result; this is not iteration on unmarked finite tournaments.

The earlier Recamán archive distinguishes the same scalar label on a walk and on a tournament from the information needed to pick the next move. Here the partition plays the retained-information role exactly. An ambitious intermediate challenge is to realize these same marked updates using an intrinsic characteristic structure of a **single finite seed**, with no external partition-reset operation. A weaker, concrete challenge is to remove edge colors while preserving the normalizer test. Neither follows from the construction above. Finally, in the original abstract iteration on finite groups, an exact repeated nonconsecutive isomorphism class can trap a nontrivial cycle; in the present increasing relative tower that cannot happen as a repetition of named subgroups. The two versions should not share an unstated definition of stabilization.

The clock congruence was replayed for every stage in factors j=1,…,9 (54 stage checks).
