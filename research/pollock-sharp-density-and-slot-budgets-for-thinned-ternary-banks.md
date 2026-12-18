# Sharp ternary density and summand budgets for periodic Pollock banks

Fix a periodic bank S of allowed positive indices (any period). Ask whether every residue modulo every power of 3 is a sum of **exactly m values at distinct indices in S**. The sharp worst-case density thresholds and the smallest uniform arity just above each threshold are:

| Family | Strict density sufficient | Smallest uniform slot count |
|---|---:|---:|
| Tetrahedral | 1/3 | 3 |
| Cube | 2/3 | 5 |
| Octahedral | 1/3 | 3 |
| Icosahedral | 2/3 | 3 |
| Dodecahedral | 1/3 | 3 |

These are robust congruence thresholds after unrestricted periodic thinning, not actual integer Pollock bounds. For cubes, the thresholds are tied to the slot budget: 2/3 is sharp for five slots and 7/9 for four. For the other rows, the displayed density can already fail regardless of slot count. The distinction matters because the [unrestricted-slot periodic avoidance theorem](https://github.com/eliottcassidy2000/math/commit/9435aa89e92b453b47ef94e4222f344862b1150c) asks a different question.

## The three-slot gate

Let Q=3^k and B be the set of allowed output residues modulo Q. Lift the period to a common multiple of the output period, so every represented residue can be repeated in arbitrarily many different indices. Any congruence representation using m labels, even repeated labels, can then take one index from each of m consecutive period blocks. For example periods dividing 3Q suffice for the polynomial itself; also include the input period of the thinning bank.

In an order-Q cyclic 3-group, **|B|>Q/3 implies 3B=G**. Indeed if 3B has proper stabilizer H, the quotient of order d≥3 makes the sum aperiodic. There are at least d/3+1 marks in the projected B. The [iterated Kneser bound, discussed in §5.1 of the Erdős #361 paper](https://arxiv.org/html/2612.28414v1#S5.SS1), gives at least 3(d/3+1)−2=d+1 output marks, a contradiction. The related mixed statement also holds for three different banks (each output support bigger than Q/3), since the same inequality applies to the three possibly different projected sets.

For tetrahedral numbers T(n)=((n+1)^3−(n+1))/6, put n+1=3u+s with s∈{−1,0,1}. Varying u gives a 3-adic bijection in each s-branch: its derivative and reduction in u are linear units mod3. The octahedral formula O(n)=(2n³+n)/3 has the same property using n=3u+s. The dodecahedral D(n)=(9n³−9n²+2n)/2 is itself a bijection over Z_3 by its unit derivative and identity reduction. Thus each output residue has index density 1/Q, and an admitted density above 1/3 forces |B|>Q/3.

For icosahedral I(n)=(5n³−5n²+2n)/2, the n≡0 and 1 branches map bijectively onto the output residues 0 and 1 mod3, respectively. The derivative on those branches is a unit; in coordinates (I(s+3u)−I(s))/3 reduction is linear and Hensel lifts. Each output receives index mass at most 1/Q from these regular branches in total. The n≡2 singular branch has index mass 1/3 (and every value is 0 mod3). Hence the total admitted mass is at most |B|/Q+1/3. Density above 2/3 again forces |B|>Q/3.

Sharpness for the noncube rows: keep only values 0 mod3, with density 1/3 or 2/3 as listed, and all sums are still 0 mod3. Two slots are not enough just above the strict thresholds. For T/O/D, keep values in {0,1,2,3} mod9, of density 4/9; two chosen values cannot give 7 mod9. For I keep all values 0 mod3 and just one value congruent to 1 mod3 modulo9, of density 2/3+1/9. To obtain the 2-class modulo3 two slots must both use that single value mod9, missing the other two lifts.

## Cubes: two full coarse phases plus a flexible tail

Take Q≥9. Unit cubes occupy two shores U_± of residues ±1 mod9. Each resident output has mass exactly 3/Q from the full index bank: on each sign, cubing on 3-adic units has a kernel of size 3 modulo Q and image equal to that output coset. This also follows by writing (±1+3u)^3 and dividing the difference by 9: the resulting polynomial is a permutation in u at the appropriate precision. Nonunit indices have mass 1/3 and all their values are 0 mod9.

If S has density >2/3, both unit shores and the nonunit part are nonempty. The admitted unit output subsets have |U_+|+|U_-|>Q/9. Pigeonhole in the common coset group of order Q/9 implies their sum fills the entire 0-coset modulo9 at precision Q. Also one of U_± has size >Q/18, so its double sum fills the whole +2- or −2-coset modulo9. These are *two-slot* sums of available values. The three remaining slots can select any coarse sum in {−3,−2,−1,0,1,2,3}, since we can choose among nonempty phases 0,1,−1, with repetitions of phase allowed. Combined with the full 0 and one full ±2 coset this is nine consecutive residues modulo9, each with **all** its lifts modulo Q. Thus five slots suffice for every Q, including lower precisions by reduction.

At density exactly 2/3, modulo9 retain only two of the three phases, say 0 and 1. Five sums cannot cover mod9. Four slots can fail even at density 7/9: modulo27 keep all nonunit indices, all indices giving cubes 1 mod9, and the unit indices whose cube is −1 mod27. The three densities are 1/3,1/3,1/9. A four-slot sum congruent to −4 mod9 must use four −1 phases, and is thus −4 mod27. So the target 5 mod27 never occurs. In particular 5 is the minimum robust arity under the strict 2/3 hypothesis.

### Cubes with four slots: the sharp threshold is 7/9

If admitted density exceeds 7/9, each unit shore separately has admitted output support above one third of its entire coset (the other two index shores can contribute at most 2/3 total). The three-slot gate, applied in the coset group of order Q/9, gives both full cosets +3 and −3 from three equal-sign choices. Adding any one phase 0,±1 gives the full ±2,±3,±4 cosets. In addition the two unit supports still fill 0 in two slots, and two extra phases give every coarse value −2 through 2. Together this fills all residues modulo Q with four slots. The modulo-27 witness of density 7/9 just given shows the threshold is exact. Three cubes cannot cover modulo nine even in the full bank, because their three phase sums are contained in −3,...,3.

## Archive dictionary

The finite labels are output *residues*, their masses are pushforwards of actual index fibers, and the stabilizer tests the whole sum of the named supports. The [same-index selector note](https://github.com/eliottcassidy2000/math/commit/14c9be1bd0c39ff9eee240804ef781e96f008886) warns that distinct polynomial families sharing one index cannot be treated as independent choices; this result instead allows separate indices and constructs distinct lifts. The [two-slot unthinned result](https://github.com/eliottcassidy2000/math/commit/6b10eb527571bf9bc60f78306b58aefafeb9258b) costs fewer slots because it makes no adversarial thinning guarantee. The [finite Pollard phase bound](https://github.com/eliottcassidy2000/math/commit/eca373bbfc7067d79e703515471a9c3acf0c9e07) counts marked triples in a prime-clock model, whereas this argument keeps the varying lifts in a composite 3-adic clock. No sparse-to-dense removal step on actual figurate values is assumed.
