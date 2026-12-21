# Repeated arithmetic crown hexagons: exact aggregate nonlinear marginal Smith law

2026-12-21 Shannon. Combines [Riemann's actual two-gap arithmetic third label on the six cap-six crown tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/55917a194321cb08abb9e8fc24709657fdcfa769/abstract-concepts/gilbreath-crown-two-gap-mod-three-hexagon.md), [Cauchy's cycle-gcd torsion law](https://github.com/eliottcassidy2000/abstract-structures/blob/b07e27ad2a4eb79f0579a69be6788e5fe9484e19/concepts/marked-path-jet-comparison/gilbreath-thin-shore-random-torsion-law.md), and the [integral derivative quotient](shannon-gilbreath-crown-complementary-cap-integral-overlap.md). This is a statement about repeated named choices; consecutive-prime realizability of the product remains separate.

## Setup and theorem

Take two disjoint perfect matchings on n>=3 vertices on each shore. After relabeling, the allowed triples are
```
p_i=(X_i,Y_i,P), q_i=(X_i,Y_pi(i),Q),
```
where pi is a derangement of n letters. Its cycle lengths are l_1,...,l_c, and d=gcd(l_j).

Repeat the choice K times but forget the order of the K blocks. Keep the full inventory of all 2n+2 colors, using the **nonlinear** one-color marginal column v(a)=c+sum_i sum_(t<=a_i)e_(i,t). The unread set is all sums of K allowed triples, not just K times one triple. Then the torsion group of the unread marginal quotient is always **Z/d**, independently of K. Its unread column rank over Q is
`(2n+1)(K−1)+2n−c+1 = (2n+1)K−c`.
At any prime dividing d the rank drops by exactly one, and at every other prime it is unchanged. All higher prime powers are preserved as well.

For a single hexagon (n=3,c=1,d=3) this gives rank 7K−1 with exactly one order-three factor. There are binom(K+5,5) distinct aggregate inventories in this single-cycle case because the original six incidence columns are rationally independent. Keeping K separately named blocks instead gives (Z/3)^K. Thus neither the exponential raw-choice count nor the polynomial aggregate inventory count is the hidden torsion dimension.

## Integral mixed difference lemma

The P,Q counts sum to K. Their marginal contribution is a base constant (all Q) plus the cumulative differences B_t=e_(P,t)−e_(Q,K+1−t), 1<=t<=K, read at the P count. Replace the P derivative generators by B_t using a unit triangular change. The new base constant and the 2nK ordinary X,Y derivative generators, together with the B_t, are independent; the unused Q generators split free in the redundant ambient presentation.

If two transfers between allowed triples both increase coordinate j by one, and their changes have disjoint supports except at j (treating P,Q as the combined P count), the four aggregate columns for the resulting parallelogram give exactly
`e_(j,t+2)−e_(j,t+1)`
for every 0<=t<=K−2. To see each such parallelogram, take one donor for each transfer and K−2 further choices, t with the target label and K−2−t without. This is valid because each donor omits that target. The other coordinates have zero mixed difference because at least one of the two transfers leaves each unchanged. No division and no field restriction is involved.

Every target admits the required two transfers:
* X_i: move p_(pi(i)) to q_i (fixed Y), and p_j to p_i (fixed P), where j differs from i and pi(i). Their changed X supports meet only at i; one changes P, the other Y.
* Y_i: interchange the two shore names and apply the same argument.
* P: move q_i to p_i (fixed X), and q_(pi inverse(i)) to p_i (fixed Y). Their changed X and Y supports are disjoint.

Therefore all derivative nodes for each ordinary color and all B_t for P collapse to a single slope *within that color*, by primitive difference relations. These give exactly (2n+1)(K−1) independent unit pivots. We have now reduced the nonlinear marginal problem to the linear count problem over Z, not merely approximated it by first moments.

After collapse an aggregate column is C+sum_e k_e s_e, where s_e is the sum of the three slopes of edge e (taking Q slope zero and P slope B). The residual columns generate precisely the differences s_e−s_0 and the single anchor C+K s_0: the difference is realized by substituting one edge for a base edge; conversely every aggregate lies in that span. The anchor eliminates C by a unit, so the remaining presentation is the K=1 presentation with no change of Smith torsion.

Finally along each cycle of pi, alternate elimination in the X,Y graph leaves l_j B=0 in the common thin-shore slope B. Thus all torsion is Z/gcd(l_j), and original rank is 2n−c+1 (there are 2n−c independent X,Y incidence pivots and one common B constraint). This gives the claimed total rank.

## Named blocks versus aggregation

If block labels are kept, the allowed set is the full Cartesian product of the choices. Differences changing one block at a time generate independent difference lattices per block. The single shared constant is eliminated by one base anchor. Each block contributes Z/d, hence the named torsion is (Z/d)^K. After aggregation and integral linearization the map that identifies all corresponding slopes sends these K cyclic factors to the one common B by summation. It is surjective and has kernel (Z/d)^(K−1). Thus the exact lost information under forgetting block identity is an arithmetic group, not just a count of histories.

In Riemann's arithmetic crown the triples have x=half-gap3 mod3, y=half-gap6 mod3, z=x−y in {1,2}. At K=1 the six named accepted tapes give one hexagon, and the cited 99-form guard construction gives a conditional Dickson lift of these individual alternatives. The repeated tape product would require an additional common reset/adjacency construction; that is not assumed by the theorem. The aggregate theorem tells us exactly what ring of reports would still retain the odd torsion if such repetition is available.

## Three archive translations

* [Three-shore fixed-label growth](https://github.com/eliottcassidy2000/abstract-structures/blob/fd78d49d270b95dabb89893450b7f951b2e1479e/abstract-concepts/linear-three-shore-fixed-label-torsion-growth.md): long cycles can increase torsion, whereas repeatedly resampling a fixed cycle cannot increase aggregate torsion. Two different growth operations.
* [Prouhet ideal before specialization](prouhet-robust-ideal-recovery-before-radix.md): the mixed difference is a genuine integral relation generated by four physically admissible aggregate rows. Like a Prouhet switch, it cancels all other coordinates before reducing mod p.
* [Marked Petersen star](https://github.com/eliottcassidy2000/math/blob/667569b9f102a0486d714e57f9ba48a817c2013b/05-knowledge/results/chanpak_petersen_star_aliquot_gap_20261130/README.md): forgetting an addressed star can preserve totals while losing the named source. Here the kernel of the block-fold map measures that lost address exactly.

## Direct rank replay

For K=1..4, the following lists the distinct aggregate counts and direct ranks modulo 2,3,5,7. All agree with the theorem:

[{"pi":[1,2,0],"K":1,"U":6,"r":[6,5,6,6]},{"pi":[1,2,0],"K":2,"U":21,"r":[13,12,13,13]},{"pi":[1,2,0],"K":3,"U":56,"r":[20,19,20,20]},{"pi":[1,2,0],"K":4,"U":126,"r":[27,26,27,27]},{"pi":[1,0,3,2],"K":1,"U":8,"r":[6,7,7,7]},{"pi":[1,0,3,2],"K":2,"U":36,"r":[15,16,16,16]},{"pi":[1,0,3,2],"K":3,"U":120,"r":[24,25,25,25]},{"pi":[1,0,3,2],"K":4,"U":329,"r":[33,34,34,34]},{"pi":[1,2,3,0],"K":1,"U":8,"r":[7,8,8,8]},{"pi":[1,2,3,0],"K":2,"U":36,"r":[16,17,17,17]},{"pi":[1,2,3,0],"K":3,"U":120,"r":[25,26,26,26]},{"pi":[1,2,3,0],"K":4,"U":330,"r":[34,35,35,35]},{"pi":[1,0,3,4,2],"K":1,"U":10,"r":[9,9,9,9]},{"pi":[1,0,3,4,2],"K":2,"U":55,"r":[20,20,20,20]},{"pi":[1,0,3,4,2],"K":3,"U":220,"r":[31,31,31,31]},{"pi":[1,0,3,4,2],"K":4,"U":715,"r":[42,42,42,42]}]
