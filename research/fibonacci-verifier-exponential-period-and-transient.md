# A Fibonacci verifier with exponential period and transient

The [least-period and exact-level monoid theorem](singleton-multicover-least-period-and-semigroup-realization.md) characterizes every singleton-target multicover. The generic complete-subset construction in that note uses order q probes to produce a single exact-level generator q. Here a Fibonacci construction reduces this to **O(log q) probes**, with fractional hitting number fixed at two. Combining two such verifiers yields an exponentially delayed onset even when the actual eventual period is one.

## Two opposite copies force the whole Fibonacci ray

Take n≥2 and two named sets X={x_1,…,x_n} and Y={y_1,…,y_n} of probes. For each following subset S include **both** S and its complement as rival failure supports:
```
Y;
(Y minus y_i) union {x_i},                  for 1≤i≤n;
(Y minus y_2) union {x_1};
(Y minus y_i) union {x_(i−2),x_(i−1)},      for 3≤i≤n.
```
There are at most 4n distinct supports. In any fractional one-cover the two complementary inequalities imply total weight ≥2. With total weight exactly two each of those inequalities is an equality, because both side sums are at least one and sum to two. In particular the summed weight of Y is one, equality for the exchange sets gives x_i=y_i in weight, and the remaining exchanges give x_1=x_2 and x_i=x_(i−2)+x_(i−1). (We use the same names for the coordinates and their assigned weights.) This forces the unique optimum to be
```
x_i = y_i = F_i/q,  F_1=F_2=1,  q=∑_(i=1)^n F_i=F_(n+2)−1.
```
That vector is positive and actually satisfies every side equality, so the fractional optimum is exactly 2. At any level k, exact cost 2k holds **iff** q divides k, since the unique scaled weights have first coordinate k/q. Therefore the least eventual period of B(k)−2k is q, exponential in n, even though every constraint is a plain 0–1 failure support and the fractional slope stays equal to two.

Now construct a second version with two extra probes x_*,y_* and with the extra exchanges forcing x_*=y_*=x_1. The full Y side in construction is enlarged by y_*. To pin equality add the exchanges
```
(Y minus y_*) union {x_*},
(Y minus y_*) union {x_1},
```
again with complements. The original n coordinates satisfy the same recurrence, but the normalizing denominator is now q+1. Its exact level set is exactly the multiples of q+1.

## Join: the exact period becomes one, but only after an exponential threshold

Place these verifiers on disjoint probes; make each new rival support a union of one failure support from each of the two. The weakest weighted union is the sum of the two weakest supports. For integer multiplicity vectors of total cost 2k, let the two weakest weights be r and s. A k-cover must have r+s≥k, while the two independently normalized lower bounds give total cost ≥2r+2s. Thus at exact cost one must have r+s=k and attain exact cost in each block. Conversely independent exact covers of levels r and s give exact cost at level r+s. The exact levels are therefore
```
E=⟨q,q+1⟩.
```
The joined fractional slope is still two: the preceding lower bound works with real weights as well, and a full unit cover in either constituent attains it. The least eventual period is one, but the defect is zero at *every subsequent level* for the first time at
```
q(q−1) = (F_(n+2)−1)(F_(n+2)−2).
```
Indeed the smallest representable integer in residue j mod q is j(q+1), so the last missing residue value overall is q(q−1)−1. This uses only 4n+2 probes and O(n²) rival supports. It proves an exponential-in-probe-count stabilization transient with fixed slope and fixed least period. For n=3 one gets q=4, exact levels ⟨4,5⟩ and onset 12 using 14 probes.

The exchange equations are a linear comparison analogue of keeping both sides of a marked Zeckendorf address, not an identification of Fibonacci numbering with a verification fault mechanism. Equal fractional values and equal ultimate period do not justify removing the integral seams.
