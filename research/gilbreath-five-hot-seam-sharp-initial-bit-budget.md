# Five hot Gilbreath carries: sharp initial bit budgets at the 1279 seam

[Ramanujan's five-carry extension](https://github.com/eliottcassidy2000/math/blob/5391a92d9ab945c089c47f06dbbd300bf30bf674/research/ramanujan-gilbreath-five-hot-prime-seam-and-box-barrier.md) gives the prime-derived incoming state (3,4,2,4,2) and verified binary drive 10001. Fix the first height at 3. A step replaces each carry, from left to right, by its absolute difference with the newly computed carry on its left (the external bit for the first carry). The question is how much of the initial state must be retained to prove that all five are binary after this drive.

* In the tight cap box (4,2,4,2) for the last four coordinates, **one bit is necessary and sufficient**: carry 2 is even. The twelve bad states have carry 2 in {1,3}, carry 3 in {0,2}, carry 4 equal to 4, and carry 5 arbitrary in [0,2].
* In the larger box [0,8]^4, **all four residues mod 4 are insufficient**: (3,4,2,8,2) has the same residues as the true state and ends at (1,1,1,3,3). Nevertheless **six individual initial bits suffice, and five cannot**. The fourth and highest named bit of a height is the 8's place; these are individual bit reads, not general XOR or adaptive queries.

## Small certificate, and a six-witness lower bound

Select masks (9,3,5,0) in the four unknown carries, with the observed values from the true state. The surviving states have carry 2 in {0,2,4,6}, carry 3 equal to 2, carry 4 in {4,6}, and carry 5 arbitrary in [0,8]. For fixed upstream heights, an interval of integer possibilities for the last carry maps exactly to an interval: under x -> |x-d| the endpoints give the maximum, and the minimum is the distance from d to the interval. Hence it suffices to propagate an interval along each of eight upstream traces. Each of the first four final heights is 1, and the final interval for carry 5 is contained in [0,1].

The following six initial tails all fail. Their sets of differing bits from (4,2,4,2) are pairwise disjoint, so any successful bank must hit each of the six, regardless of how many other candidate states it eliminates.

    (5,2,4,2), (4,2,5,0), (4,2,8,2),
    (4,3,6,2), (4,8,4,2), (8,2,4,6)

The distinction is the same as in the [Pascal coset atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6bb58a082680be49e0cea393344ef6455c0a718c/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md): parity reads the low-bit path but does not determine whether the integer path is in the binary band. Here the modulo-4 twin even has exactly the same binary path at every intermediate step. That is not enough to cool it by step five. Conversely the six marked bits do not recover any unique height state; 72 states pass. For a general triangular carry cascade the same last-column interval rule is lossless once its preceding trajectory is fixed, so one can stop measuring trailing columns whenever the intervals already fit the wall certificate. No assertion about arbitrary prime edges or a proof of Gilbreath follows.

```python
from itertools import product

def run(tail):
    s = [3, *tail]
    for b in (1,0,0,0,1):
        for j, x in enumerate(s):
            s[j] = b = abs(x-b)
    return s

def safe(tail):
    return max(run(tail)) <= 1

def box(caps):
    return product(*(range(c+1) for c in caps))

ref = (4,2,4,2)
assert run(ref) == [1]*5
assert set(x for x in box((4,2,4,2)) if not safe(x)) == set(
    product((1,3),(0,2),(4,),range(3)))
assert run((4,2,8,2)) == [1,1,1,3,3]
cert = (9,3,5,0)
kept = [x for x in box((8,)*4) if
        not any((a^b)&m for a,b,m in zip(x,ref,cert))]
assert len(kept) == 72 and all(map(safe, kept))
used = [0]*4
for x in [(5,2,4,2),(4,2,5,0),(4,2,8,2),
          (4,3,6,2),(4,8,4,2),(8,2,4,6)]:
    assert not safe(x)
    d = [a^b for a,b in zip(x,ref)]
    assert not any(a&b for a,b in zip(used,d))
    used = [a|b for a,b in zip(used,d)]
```
