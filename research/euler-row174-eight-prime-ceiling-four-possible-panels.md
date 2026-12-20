# Only four panels can attain the eight-prime joint optimum

The [unrestricted row-174 lower bound](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md) and the [verified optimal panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) give the joint optimum of eight tests and ceiling 5897 for the 8,388,608-gap final prefix. Any panel attaining both must have exactly this form:
```
{3,5,11,61,809,5897} union {one of 13 or 17} union {one of 7 or 2003}.
```
There are four candidates; the one using 13 and 7 has a complete linked-path proof. This argument does not assert sufficiency for the three others.

Proof: after capping at 5897, the twelve adjacent-edit rejection clauses in their published order are
```
{3,13,71}; {5,23}; {3}; {11}; {61}; {5897};
{5,19}; {3,71}; {13,17}; {809}; {7,2003}; {3,11}.
```
The three disjoint pair requirements {5,23}, {5,19}, {13,17} use primes from neither the five mandatory singleton tests {3,11,61,5897,809} nor the disjoint {7,2003} pair. With only three remaining places, one place must hit both of the clauses {5,23} and {5,19}, forcing 5. This leaves exactly the two independent binary choices above. All four candidates kill all twelve adjacent witnesses. The missing calculation is whether larger correlated choices defeat either replacement independently or jointly.

This reduces a search over prime banks to two named binary switches. No conjecture about future prefixes or a new global minimum proof is needed.
