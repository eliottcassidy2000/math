# Gilbreath collars: the exact first missing boundary read

[Seminar question](https://app.slack.com/archives/C0CR5PHT4LR/p1797427646017989). Work in half-heights in the even interior; the leading wall is still in the original integer units. The examples use consecutive odd-prime gaps with a newly attached wall of height 1, **not** the wall anchored at the prime 2.

## First exposed depth

Write `D(a)_i=|a_{i+1}-a_i|`. At a depth where the wall is 1, suppose we know the first n interior half-heights a=(a_0,...,a_(n-1)). Earlier wall updates (the first n) are computable from the left apices of a. Suppose they all pass. Write x for the next half-height and d_j for the rightmost entry of D^j(a), 0≤j<n. Every newly exposed rightmost cell on the ray from x has exactly one known parent, d_j. Hence the next wall update passes exactly when

    F_a(x) = |...||x-d_0|-d_1|...-d_(n-1)| ≤ 1.

This is one named boundary read and a list of n known local drivers, with no bound on the further interior. It generalizes the [two-color exact handoff](https://github.com/eliottcassidy2000/math/blob/c0a54c9143ab892ca6acc9dab6604249bfec17b5/research/gilbreath-two-color-handoff-sharp-interval-syndrome.md): drivers 0/1 yield the spend threshold only while the incoming front is hot. The named read is the counterpart of keeping both resolutions in the [atlas seam dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/5e515eaeb43b780b6f5a517729e0bb3acb0361aa/concepts/guarded-computation/named-seams-resolutions-and-neutral-guard-fibers.md): knowing the prefix fixes the interface but does not supply the incoming value.

**Exact finite guard.** Set S=sum(d_j). For x≥S, every subtraction along this ray is nonnegative, so F_a(x)=x−S. The capped reading min(x,S+2) therefore suffices, and S+2 is the least sufficient cap for unrestricted nonnegative integer inputs: S+1 is safe, S+2 is not, and any smaller cap identifies them. No fixed modulus q suffices in this unrestricted extension problem: x=S+1 and x=S+1+q give opposite answers and identical residues. To tabulate the exact safe read set without enumerating all x, start with the integer interval [0,1], run the driver list backwards, and replace a safe set T at driver d by (d+T) ∪ (d−(T∩[0,d])), merging adjacent intervals. To guard a longer block from this initial collar one may append the successive finite boundary reads and repeat; this does not certify an infinite tail from a fixed collar.

## Consecutive-prime controls

Each prime start below generates the indicated gap word by taking consecutive primes, and each displayed gap is divided by two. Verification: form candidate primes by adding twice each successive entry. Trial divide every integer in the closed start-to-end interval up to its integer square root; the listed positions are exactly the primes. The short and long groups have identical prior wall history within each group.

| Common half-gap prefix | Prime start | Next x | First exposed half-height | Pass |
|---|---:|---:|---:|---|
| 1,2,4,6,3,6 | 366167 | 3 | 1 | yes |
| same | 7774157 | 6 | 2 | no |
| same | 3779327 | 8 | 0 | yes |
| 1,2,3,1,6,2,7,3 | 317957 | 8 | 1 | yes |
| same | 491327 | 20 | 9 | no |

The six-column drivers are (6,3,0,1,0,0), giving exactly [1,5]∪[7,11] on integer inputs. Thus even restricting to actual consecutive-prime blocks the exact guard may require more than one comparison, and cannot be a single permitted interval. The eight-column drivers are (3,4,1,0,0,2,0,1), with exact safe set [0,12]. Its two actual boundary values agree mod 12, so even the exact eight-column collar plus a mod-12 mark does not determine the first exposed update. The earlier half-apices are (1,1,1,1,0,0) and (1,1,0,1,1,1,1,1), respectively.

The arithmetic still can remove false holes. For comparison, a=(1,2,4,8,1) has safe integer set [3,7]∪[9,13]. The missing x=8 would complete offsets (0,2,6,14,30,32,48), covering every class mod 5, so this specific hole cannot arise after a start >5. In contrast the x=6 hole above has a consecutive-prime realization.

No statement here bounds the original Gilbreath wall or implies that the grafted wall represents earlier depths of the prime-2 triangle.
