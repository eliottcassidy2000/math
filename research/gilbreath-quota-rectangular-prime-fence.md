# The repeated quota block strengthens the prime fence

Retain the physical two-level endpoint of the [two-primorial-fence theorem](https://github.com/eliottcassidy2000/math/blob/a79ba1dadc721f263d6d26850927df7559348356/research/gilbreath-one-extra-quota-physical-two-primorial-fences.md). Suppose e≥2. In half-offset units put d=ea+b, with low half-gap a and high half-gap a+b. Let P be the number of progression points named there. At each odd prime p below the first physical prime, the following stronger tests hold:

* If p divides a and p≤P+2, then p divides d.
* If p does not divide a and p≤P+e, then p divides d.

In particular the unconditional odd primorial on d can be extended through P+2, and the further primes up to P+e must divide d or a. These are necessary conditions on a literal endpoint, not existence or exclusion of all parity lifts.

## Keep the entire physical residue rectangle

Measure half-offsets from the start of the trailing low run. The repeated normal blocks, together with the first e positions of that trailing run, include
```
j d+i a,  −P+1≤j≤0,  0≤i≤e−1.
```
The exceptional initial block additionally gives −P d−b at its first point and −P d+i a for 1≤i≤e−1. This follows by summing its extra high pulse at the first gap; once that gap has been traversed the extra pulse cancels from the remaining offsets. The trailing run also gives 0,a,…,eQ a.

Assume d is a unit modulo p. If a=0 modulo p, the rectangle gives the points jd for −P+1≤j≤0, the partial initial row adds −P d, and its first point is −(P+1)d since b=d. These are P+2 successive multiples of a unit.

If a is a unit, the rectangle alone fills the field for p≤P+e−1: its two summand sets have sizes min(P,p) and min(e,p), and their sumset has size at least min(p,P+e−1) by Cauchy–Davenport when neither is already the field. Alternatively, the first set is a cyclic interval in units of d; each addition of a further translate by the unit a grows a proper union by at least one.

At the boundary p=P+e, rescale by d and write c=a/d. The missing set of the j-interval in the rectangle is the cyclic interval I={1,…,e}. If a point z remains missing after the i-translates, then z,z−c,…,z−(e−1)c all lie in I and are distinct, so they exhaust I. In particular I and I+c overlap in at least e−1 points. Here P>e: from the physical parameters P=Q((Q+m)/e−1)+1, and m≥e, Q>e give P>Q>e. For an interval of e<p/2 sites on a cycle, overlap at least e−1 with a nonzero translate forces the shift to be +1 or −1 (count directly at the two ends). Thus c=1 or c=−1. For c=1 the only possible missing point is e, present in the trailing low run. For c=−1 it is 1, present in the partial first row at i=e−1 because −P−(e−1)=1 modulo p. This proves the strengthened test at the boundary as well.

The extra two points in the a=0 branch and the partial row at the boundary come from retaining the marked initial pulse. Collapsing the repeated block to its endpoint progression loses both.
