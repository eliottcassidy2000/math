# Exact least active prime for parity, at the optimal switch count

This sharpens [the exact copy formula and compact parity construction](https://github.com/eliottcassidy2000/math/commit/1f40efcea87266416ecf10d7da396efcb77cb2c0) and [Euler's parity copy theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/0837fa8603fe4203d39234ac3cadcbed0a6ca323). For m≥2 let r=2^(m−1). Require weight 2 on even settings and 1 on odd settings, one varying prime, an admissible union, and the optimal total number m r/2 of physical boxes. The possible active primes are **exactly** the primes q with
~~~
q ≥ r+3   if m is even;
q ≥ r+5   if m is odd.
~~~
The bound concerns the active modulus, not the final span after global isolation.

## Forced matchings and the odd obstruction

At optimal cost the alternating sum argument must be tight: exactly r full singleton terms, all even, and every physical box serves one positive and one negative request. Indeed total literal capacity is m r, and the alternating sum of the vacancy table is λr after a positive integer scaling λ. Any additional nonconstant term or λ>1 would exhaust more capacity. The vacancy baseline is one, so each even setting has its own target residue. Thus for each bit the switches give a perfect matching on these r target residues.

There must be at least one occupied fixed class and one permanent hole, so q≥r+2; q odd makes q≥r+3. Suppose m is odd and q=r+3 is prime. There are at most two fixed occupied classes because r target classes are not fixed and at least one class is permanently vacant. At q≥5 a midpoint box with M nonzero modulo q has four distinct fixed residues b,b+M,b+3M,b+4M. Therefore here M is zero: all target edges are local reflections around one of at most two fixed centers. In the underlying simple graph these reflections form a forest on the targets. A simple cycle would have to alternate the two reflection centers c_1,c_2, with 2h steps composing to translation by 2h(c_1−c_2). With distinct centers this forces q dividing h; a 2q-cycle cannot fit on r vertices. A forest has at most one perfect matching, by the usual alternating-cycle symmetric difference. Consequently every bit would use the same pairs of even assignments, and each such pair would differ in every bit. For odd m this is impossible. Hence the next possible odd q is at least r+5.

## Constructions

**Even m.** Complementing all m bits preserves the even cube. Pair the even assignments with their complements. Give each pair an arbitrary distinct opposite residue pair among ±1,…,±(r/2), give every bit this matching, and put every box midpoint at zero. For q≥r+3 all these residues are distinct, zero is fixed rather than a target, and at least one class remains permanently vacant. Fill any extra classes other than one selected permanent hole.

**Odd m.** Write r=4h. In the even-assignment cube use two independent translations: δ flips the first m−1 bits, and η flips the first and last bits. Their cosets have four vertices. For bits 1,…,m−1 use the perfect matching by δ; for the last use η. In the j-th coset, 1≤j≤h, set a=j and b=2h+2−j and label its four vertices by ±a,±b. The δ edges are (a,−a),(b,−b), centered at zero. The η edges are (a,b),(−a,−b), centered at ±(h+1). The three center residues are not targets. For q≥4h+5 all targets and three centers are distinct, and ±(2h+2) are available as permanent holes. Thus all requests are served using r/2 boxes per bit. Fill remaining classes other than one permanent hole.

In both constructions select even lifts with M≡0 at the active prime, space boxes disjointly, add fixed filler labels, and isolate the prime by the same dilation as in the general programming construction. The entire first difference row is fixed and common-union admissibility is preserved. For example the true smallest active primes at m=2,3,4,5 are 5,11,11,23, respectively. This remains a sieve-weight statement with unbounded gaps.
