# All odd multiplication tables, and a sharp first-crossing carry budget

Index the two-sided integer graph by x in Z. A vertex x is assigned the unique outgoing arc marked by the multiplication table of order m=|4x+1|. This is a bijection onto the positive odd table orders. The chart m=1 is the zero loop. At x!=0 use n=|x|, s=sign(x), so m=4n+s. Define the arc in magnitudes using its marked row n:
- At n odd take the representative of −n in [0,m), namely m−n=3n+s.
- At n even take the least nonnegative representative of 2^(-1)n mod m, namely n/2.
Retain the original sign at the target. Thus the plus rail is ordinary 3n+1 and the minus rail is ordinary 3n−1. The negative rail starts 1→2, 2→1, 3→8, 4→2 with labels 3,7,11,15 as requested. On this particular bijective indexing the positive 1→4→2→1 has labels 5,17,9; labeling those same positive vertices by 4n−1 gives 3,15,7 instead, but uses the labels already on the negative rail. None of the indexing assumes that the positive three-cycle is the only cycle.

## The row overlap, not a quotient-ring identification

For a column j=4q+r, 0≤r≤3, the same exact integer product admits
```
n(4q+r) = q(4n+s) + (rn−s q).
```
The two signs share the middle term rn, but their marked defects are −q and +q. On the common column range 0≤j≤4n−2, if r>0, both rn−s q lie in their nonnegative canonical ranges, so their sum is literally 2rn. For r=0,q>0 the plus representative wraps and the sum is 4n+1; retain that wrap explicitly. The canonical quotient-ring overlap for these two same-n moduli is only modulo 1, since gcd(4n−1,4n+1)=1. The shared integer product and marks are what glue the boards beyond that trivial ring overlap.

## Child guard: sharp carry at the first multiplicative crossing

Combine each odd step with its first halving, giving the shortcut T_s. For a length-k parity word with o odd positions j_1<...<j_o (one-based), its value is
```
T_s^k(n) = (3^o n + s B)/2^k,
B = sum_i 3^(o−i) 2^(j_i−1).
```
For each sign each word determines exactly one input residue modulo 2^k: extend a prefix by replacing n by n+2^j, which changes its jth endpoint by the odd value 3^(number of odds). This is the classical parity-address framework; see [Lagarias's stopping-time survey](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml). The two signs' residue addresses are negatives of one another, by the signed affine formula and the uniqueness of the address.

Suppose k is the **first** j with multiplier 3^(o_j)/2^j below 1. Set alpha=log(2)/log(3). The final step is even and o satisfies alpha(k−1)<o<alpha k (the strict lower inequality is for k>1). For i≥1 the preceding j_i−1 steps must already contain enough odds, so
```
j_i−1 ≤ floor((i−1)/alpha).
```
All those upper bounds are attained simultaneously: choose the prefix counts ceil(alpha j) for j=1,...,k−1 and append the final even step. The carry is coordinatewise increasing in the j_i. Thus its exact extremal normalized values over all words with these k,o are
```
B_min/3^o = 1 − (2/3)^o ,
B_max/3^o = (1/3) sum_(i=0..o−1) 2^(−fractional_part(i/alpha)).
```
For the minimum put all odds first, which also has the required first crossing. The case k=1 (o=0) has both carries zero. Since 1/alpha is irrational, equidistribution gives B_max/3^o = o/(6 log 2)+o(o), where the little-o term is as the odd count tends to infinity. This is an exact finite guard with a sharper leading constant than charging one third per odd step.

The minus rail descends at this first coefficient crossing. The plus rail descends whenever
```
n > B_max/(2^k−3^o).
```
This guard is optimal as a bound on the affine carries across the specified parity words. It need not be attained as a seed threshold on the actual residue class of the maximal word. There is a refinement: if d marked odd positions are strictly earlier than their latest slots, one loses at least d/12 in normalized carry, since each maximal summand is at least 1/6 and an advance halves it. A seed that still has not descended at the crossing must therefore obey d ≤12[B_max/3^o − n(2^k/3^o−1)]. These are exact filters once a contracting prefix exists; they do not force every orbit to find one, or decide Collatz.

Transfer cards: [signed diagonal clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md) keep residues separate from chosen representatives; [ordered boundary weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) suggest retaining when a contribution arrives; [one-minority rail percolation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-rail-one-minority-step-percolation-density.md) illustrates why the ordered path carries information not in its final multiplier.
