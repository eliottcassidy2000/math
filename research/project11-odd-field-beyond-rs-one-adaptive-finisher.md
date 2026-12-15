# Odd-field separation just beyond Reed–Solomon: one adaptive finisher

The [even-field hyperoval banks](https://github.com/eliottcassidy2000/math/blob/eb45b36df038a30786f270bccd35e04e8ca0c92f/research/project11-minimal-phase-hyperoval-two-fixed-exception-lines.md) attain q+2 fixed labels in ranks 3 and q−1. In odd characteristic there is a sharp **fixed/adaptive separation by exactly one label** at the same parameters:

- **Rank 3, odd q≥3, 2e+s=q−1:** fixed q+3, adaptive q+2, for every split between wrong replies and erasures.
- **Rank q−1, odd q≥5, 2e+s=3:** fixed q+3, adaptive q+2.

Multiply these label costs by r+1 at the shortest phase allowance h=r+1. The rank-two interpretation at q=3 in the second bullet is excluded: its maximum distance is already three. The adaptive construction itself is stronger: **in every rank d≥3 at the q+2 boundary, q+2 fresh labels suffice**, for every mixed split, whether or not a fixed MDS bank exists.

## Adaptive: start with ordinary extended Reed–Solomon

In rank d≥3 (with d≤q+1), begin with all q+1 extended Reed–Solomon labels and target 2e+s=q+2−d. Its ordinary distance is exactly that target. If the observed transcript is compatible with just one verdict, stop. Otherwise, with s' erased positions and t nonzero unerased replies, the zero verdict requires t≤e. For every departing candidate c, its distance from the all-zero word is at least q+2−d and at most s'+t+e. Therefore all these inequalities are equalities: s'=s, t=e, all candidate departures have minimum weight, match the e nonzero replies, and have their d−1 zero positions among the d−1+e **unerased positions reporting zero**. Zero and all remaining departures have spent their entire fault budget. This argument still holds for raw queries when an erased block is treated as one erased label.

It now suffices to find one unused projective covector not annihilating any remaining departure. The choice is elementary in every fault regime:

- **At least two wrong replies allowed, e≥2.** The transcript has two named nonzero replies at distinct extended RS labels. Every departing candidate takes those *same two values*. On the projective line spanned by these labels all candidates therefore agree on the same nonzero linear functional. Of the q+1 line points, precisely one is its zero. At most two of the line points were previously queried, since every three old labels are independent for d≥3. Pick any other line point on which that functional is nonzero.
- **One wrong reply allowed, e=1.** There are d unerased positions reporting zero and each candidate chooses d−1 zeros there. Together with the common nonzero value, each choice determines at most one candidate by the MDS property. There are at most d≤q forbidden hyperplanes. The inequality d≤q follows from 2+s=q+2−d.
- **Erasures only, e=0.** There are d−1 surviving zero directions; their common kernel gives a single projective candidate.

For the last two cases, if m≤q forbidden hyperplanes remain, their union misses at least (q−m+1)q^(d−2) projective points: after the first hyperplane, each additional one adds at most q^(d−2) points outside that first one. Meanwhile a forbidden hyperplane contains d−1 of the previously queried RS points, so at most q−d+2 old labels are outside the union. Since d≥3, the number of uncovered points is at least q, strictly more than q−d+2. A fresh label is therefore available. Its honest answer distinguishes the zero input from every departing candidate. Together with the [label-completion adversary](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md#lower-bound-the-nuisance-can-delay-every-error-until-completion) this proves the exact adaptive q+2 cost. No fixed MDS bank of that length is needed.

## Fixed rank three over odd fields

No q+2 points form an arc in PG(2,q) with q odd. If they did, through any arc point the q+1 lines would each contain a second arc point. Hence there would be no tangent. Counting points along lines through a point outside the arc would then give an even total, contradicting q+2 odd. Thus no fixed MDS bank of q+2 labels can work.

For q+3 take a conic over F_q and add two distinct off-conic points of one tangent line. That line has just three selected points; all other lines contain at most two conic points and at most one of the added points. Hence at most three labels are annihilated by a departure, so the distance is at least q, exactly what is needed. In coordinates use (1,t,t²) plus (0,0,1) for the conic and two points (0,1,a) on its tangent at infinity.

## Fixed rank q−1 over odd fields

At q+2 a parity-check matrix would have rank three and every three columns independent (distance four), hence would be the impossible odd-field arc just ruled out.

At q+3 use the following rank-four parity-check columns with ν a nonsquare:
```
(1,x,y,x²−νy²), with all q values of x at y=0,
                 and x=0,1,2 at y=1.
```
The entire affine graph is a cap: on a line whose (x,y)-direction is nonzero, the coefficient of the quadratic along the line is a²−νb²≠0, so it meets the graph at most twice; on a vertical line the graph has at most one point. Thus every three check columns are independent. Also no plane contains more than q of the chosen points: the two row planes have sizes q and three; any other plane meets each in a line and gets at most four. The row space therefore has minimum distance at least three (and the matrix has rank four). Its kernel has dimension q−1 and distance at least four, and any generator columns are nonzero and projectively distinct: a zero column or proportional pair would give a weight-one or weight-two vector in the check row space. These are legitimate physical labels, giving the exact upper bound q+3.

The phase-budget comparison is a problem about a surviving list, not a replacement for a source pivot. Related archive geometry: [projectively distinct Hamming checks](https://github.com/eliottcassidy2000/math/blob/d26a4b320f5e673459b46e5022ecd93082d59a09/research/project11-hidden-polynomial-calibration-one-lie-all-phases.md#fixed-banks-at-the-shortest-phase-allowance-a-sharp-hamming-threshold) also need dual distance to preserve labels; [the burned-label cocircuit law](https://github.com/eliottcassidy2000/math/blob/ce2c48ef08a88c3d8a05b872dae75c29c543fda7/research/project11-hidden-covector-all-erasure-budgets-matroid.md) prices escaping a single false kernel; [full-support gluing](https://github.com/eliottcassidy2000/math/commit/3da586446946638cbbe1259b3f5ede4f38a4e154) separates the actual displayed directions from a nominal coverage count. None of the formulas asserts a global arithmetic comparison.

## Arbitrarily many fresh finishes at sufficiently large lie load

The line argument also extends k steps beyond the RS length for any k≥1. Put m=ceil(k/4). If d≥3 and
```
2e+s = q−d+k+1,       e ≥ k−1+2m,
```
then the exact adaptive price is **q+1+k completed labels**.

Start with the q+1 RS bank of distance Δ=q−d+2. For an ambiguous transcript let t be the number of surviving nonzero replies and s' the number of visible erasures; for any compatible departure let κ be its disagreement count on surviving positions and w its Hamming weight on the original bank. Then Δ≤w≤t+κ+s'≤2e+s=Δ+k−1. Hence t≥e−(k−1)≥2m. Pair any 2m of the named nonzero replies into m disjoint pairs. Allocate k new probes across their projective lines, at most four on each line, avoiding the line's two queried labels and the unique line point where the reported pair evaluates to zero. Also avoid intersections with the other selected lines, to guarantee all new probes are fresh and distinct. Different pair lines cannot coincide (the RS bank has every three independent), so each loses at most m−1 points to these intersections. The inequality on e implies q≥k+4m+d−3, more than enough for these choices.

Define the candidate's slack to be L=t+κ+s'−w. Any nonzero reported position where the candidate is different and nonzero uses one unit of L; a change to zero uses two. For each pair, if neither reply changes all its checks remain nonzero. If there is a change but at least one true endpoint value is nonzero, at most one check can vanish on that line, charged to a changed reply. If both true endpoints are zero, at most four checks vanish, charged to the two zero changes. The pairs use disjoint endpoint positions, so the k new values have at most L zeros altogether. The remaining common fault allowance between this candidate and the genuine input is
```
(e−t)+(e−κ)+(s−s') = (2e+s)−(t+κ+s') ≤ k−1−L.
```
The actual new separation is at least k−L and therefore strictly larger. This proves a correct common tail for all surviving candidates. The label-completion lower bound matches the construction. In particular for k=2,3,4 the hypothesis reduces to e≥k+1 (one pair suffices). Other error/erasure splits at these lengths are not asserted by this construction.
