# Four-direction affine cap: an infinite characteristic-three counterfamily to the prime-field obstruction

Gauss's all-prime residue theorem (Slack 1797919422.204549 and 1797919450.102089) excludes omitted label sets of size at least 2 in every selected class, totaling q+2 without triple concurrence, for four directions over a prime field. This exact obstruction is FALSE over infinitely many prime powers.

For q=3^f, f>=3 choose any surjective F3-linear map pi:F_q->F3^2. Write F3^2 as pairs (a,b). Since the slopes are x,y,y-x,y-2x (all coefficients in F3), every direction commutes with pi. On the nine-element quotient take omitted labels

    A={(a,b): b!=0},  B=C={(0,0)}, D={(1,0),(2,0)}.

No three omitted lines pass through one point. Indeed B=C would force x=y=0, then neither A nor D holds. A and B or A and C force y-2x to have nonzero second coordinate, so D fails. B and D or C and D force x to have zero second coordinate, so A fails. These exhaust all triples.

Pull the four sets back under pi. Each quotient value has h=q/9 preimages. Thus the omitted class counts are (6h,h,h,2h), total 10h=q+h, with no triple concurrence. All counts are >=2 when f>=3. In particular q+h>=q+3, so removing any h-2 omitted names if desired leaves exactly q+2 while retaining at least two labels per class (e.g. delete only from A).

Equivalently the complementary selected lines form a double cover with 4q-10h=(26/9)q successes and no class containing more than q-2 selected lines. This refutes the proposed prime-field capped clean-cover obstruction in all these extension fields. It does NOT by itself give a better adaptive one-erasure strategy, whose first read and subsequent live choices could still need additional successes.

## Explicit q=27 witness

Use a vector space basis 1,theta,theta^2 of F27 and let pi extract the first two coordinates. There are 3 preimages per quotient label. Omitted class sizes (18,3,3,6) total 30, hence 78 selected lines. On the quotient the pointwise numbers of omitted lines 0,1,2,3,4 have histogram (20,32,29,0,0). Pullback multiplies that histogram by 9, giving (180,288,261,0,0) on all 729 points. Thus the double-cover count is exact without numerical search. These histograms are also direct enumerations over the nine quotient labels. For q=9 the singleton B,C fail the cap requirement, explaining why the first counterfamily rung is 27 rather than 9.

## Three archive transfers

* [Width-42 nested ternary Lucas omission projections](https://github.com/eliottcassidy2000/math/commit/e567aad8a2f90e481e5a30f6e8a33db67d7fcaf4) suggests lifting a small exact omitted pattern along a full low-digit fiber. Here all four directions commute with the same linear quotient.
* [Branching quotient repair moments](https://github.com/eliottcassidy2000/math/commit/9b073bb0b465343ff1bd01d89c1814756e26d14c) retains one joint image rather than multiplying separate branch bounds; here triple concurrence is checked on one common quotient.
* [Golay repair pair projection erased ternary Smith directions](https://github.com/eliottcassidy2000/math/commit/fab062931daf213592badcf6484b5da721706e6f) keeps the characteristic-specific kernel; here the extra fiber size is what repairs the prime-field cap while preserving no-triple incidence.

A finite and infinitely lifted counterexample to a particular clean-cover obstruction, not a disproval of an adaptive cost formula or a result about unmarked tournaments.
