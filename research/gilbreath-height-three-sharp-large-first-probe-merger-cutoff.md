# The last irreversible first-probe merger at height three is 3k−7

Use the [two-boundary observer](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md) and [Weil's first-probe interval obstruction](https://github.com/eliottcassidy2000/math/blob/484bafc15f11ea8a71ec99a1a76ef8febc14f1cb/research/weil-gilbreath-first-probe-linear-height-floor-and-prime-witnesses.md). Old heights lie in {0,1,2,3}. At every width k≥5, the **largest** first probe that can irreversibly merge different left edges with the same old right edge is 3k−7. It is not the least safe probe: holes below it are possible. Nor does a safe first probe guarantee any specified later cap or deadline.

## The merging pair

Write 0^j for j zeros and use strips
```
A=(3,0^(k−3),2,3),    B=(3,0^(k−4),2,2,3).
```
Their right edges both equal (3,1^(k−2),0). Their left edges are (3^(k−2),1,0) and (3^(k−3),1,1,0). To see the right edge, while the leading zeros remain, the right tails evolve by left padding with zero and taking differences. For the two-site tail (2,3) this is stationary at (2,1) after one step. The three-site tail (2,2,3) alternates between (2,0,1) and (2,2,1). The final three-site row on the latter branch is (3,2,1); both branches reach the row (1,1), then 0. This simultaneously verifies the displayed left edges. After stripping k−3 common entries 3 from x=3k−7, the incoming height is 2, folding the differing entries 3 and 1 to the same value. The entire updated left edge agrees.

## Why every larger input is safe

Let j index the first differing left entry, starting at 1. It cannot be k because the apex is already known from the right edge. Merging at this entry requires the incoming height to be the midpoint r=1 or 2 of the differing pair (0,2) or (1,3). For any common prefix the largest antecedent of r under the absolute-difference cascade is its sum plus r (each reverse step adds at most the current edge). Hence if j≤k−2 the probe is ≤3(k−3)+2=3k−7.

Suppose j=k−1 and x>3k−7. Relative to a prefix of k−2 threes, its deficit D must be ≤1 if r=1 and ≤2 if r=2. A left value of 1 or 2 forces its next left value to be ≤2, since the other parent is between 0 and 3. A 0 uses all three deficit units. Thus the only candidate prefixes are all threes, or threes followed by one 2, one 1, or two 2s. An initial run of threes determines the corresponding raw prefix uniquely as (3,0,…,0): adding a new raw height s to this prefix gives apex 3−s, since the two endpoint signals meet only at the apex.

* **All threes.** The penultimate raw heights are 3 and 1 for r=1, or 2 and 0 for r=2. Equality of the first right difference forces the common last raw height to be 2 or 1, respectively. For r=1 the next right difference differs (0 versus 2), since the preceding raw entry is zero. For r=2 the right value stays 1 all the way to the penultimate row (left-zero iterates preserve 1 with either penultimate raw height 2 or 0); the left values 1 and 3 then give different apices. Both contradict equal right edges.
* **Nonconstant prefix, r=2.** The last common left value is 1 or 2, so the next value cannot be 3. This excludes the differing pair (1,3).
* **Nonconstant prefix, r=1.** The sole deficit is a final 2. The corresponding raw prefix is (3,0^(k−4),1). For the next raw height s, after k−4 differences the three-site row is (3,1,φ^(k−4)(s)) with φ(z)=|1−z|. Here k≥5, so the last entry is at most 2. The apex of that triple is 2−|1−φ^(k−4)(s)|≥1. It cannot produce the required left value 0.

These are all cases. The result concerns arbitrary synthetic future probes, with the two competing old right edges already equal. No representation of these long zero-padded strips by consecutive primes is asserted.

The exact small-width computation, independent of the case argument, gives largest unsafe values 4,6,8,11,14,17,20,23 through widths 3,…,10. Compare [staged right-edge handoff](https://github.com/eliottcassidy2000/math/blob/954fdd1e7baa7e3a6cba7f5948dd0b2ae0274e58/research/gilbreath-boundary-reveal-deadlines-width-seven-eight.md): their exact deadline caps depend on subsequent probes and can be larger even when the first probe is safe.
