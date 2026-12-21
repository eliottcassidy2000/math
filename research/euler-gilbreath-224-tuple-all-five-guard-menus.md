# Every five-prime guard menu works for the full cap-six phase

The [sharp 224-form construction](https://github.com/eliottcassidy2000/math/blob/5d59c4876a7366e4212639461b17a0193fae83dc/research/gauss-gilbreath-full-phase-five-guard-224-tuple.md) finds the smallest possible size and ceiling among common guard menus. In fact **every five distinct primes above 11** work, with the same 224 retained forms and with additive roots on both arrays.

Keep the five guard roles in the linked construction: two row-dependent short roles, two column-dependent short roles and one constant short role; on the long array the five roles are row, column, two shared holes and one dormant guard. In the attaining five-prime assignment, each old guard takes one role separately on each array. Given any new five-prime menu, retain each common prime in its old roles on both arrays and biject the unfilled roles with the new primes, which are all at least 31.

For every such new prime, assigning a guard to any hole is safe: the hole and every retained offset are distinct even integers in [0,78]. If their difference were a nonzero multiple of the odd prime, its absolute value would be at least twice that prime. Thus only 31 and 37 need a check, since the next prime is 41. Neither causes a retained collision for any of the prescribed roles. Here is a short complete replay, including the dormant long role:

```python
Pfx=['3263','3245','3623','5423']
Sfx=['453436','615436','633436','435436']
S=[a+b for a in Pfx for b in Sfx]
L=[a+'54264351' for a in ['333','513','3353','5153']]
def sites(word):
    x=0
    out={0}
    for a in word:
        x+=2*int(a)
        out.add(x)
    assert x==78
    return out
for i,w in enumerate(S):
    r,c=divmod(i,4)
    h=[(12,22,12,6)[r],(18,12,10,12)[r],
       (42,36,36,46)[c],76,(40,46,42,40)[c]]
    assert all((x-y)%p for x in sites(w) for y in h for p in [31,37])
for i,w in enumerate(L):
    h=[(22,22,18,18)[i],(10,6,10,6)[i],42,46]
    assert all((x-y)%p for x in sites(w) for y in h for p in [31,37])
    # The dormant role permits a common safe phase, chosen separately below.
```

Each finite phase in a non-dormant role still varies in at most one index. For the dormant role, if the guard is replaced, choose a common safe phase on all four long tapes: their union has at most sixteen offsets. For primes ≤224 not in the wheel or current guard menu, also choose a common safe phase when possible. There is one minor precaution for unused primes 13 or higher: the union of all retained offsets is the sixteen-site wheel, and 13 can in principle be covered by that union, so check the safe phase directly. At 13 and 17 the union *does* omit residues (respectively 4 and 3 are examples for the omitted *offset* residues, so take their negatives as root phases); all other unused primes are ≥19, where cardinality suffices. A guard above 224 is included in the common CRT modulus, while primes above 224 not included avoid a fixed obstruction simply because there are only 224 forms.

With the base wheel and used guards imposed, every skipped point is composite at large positive parameter. Raising roots by multiples of the common modulus makes the twenty intervals disjoint without losing additivity. The earlier four-prime obstruction is unchanged, so this describes the entire minimal-menu class. The affine family is admissible; simultaneous primality is still conditional on Dickson.
