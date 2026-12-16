# Positive cap-three collars: an exact safe-block test and five prime terminal maps

Write Δx for adjacent absolute differences. At a time when the left wall is 1, let x be the adjoining interior row in half-height units. As long as the wall stays 1, the update with index j (zero-based) is safe exactly when the first entry of Δ^j x is 0 or 1. Only the first D interior leaves matter for D updates.

## A whole block, from two marks

If all D leaves are in {1,2,3}, the block is safe exactly when:

1. The first leaf is 1.
2. The first leaf different from that 1 is 2, or there is no different leaf.

When the first differing leaf is 3, its index is the first failure. More generally, on any alphabet contained in the integer interval [a,a+2], replace test 1 by “the first leaf is at most 1” and test 2 by “the first differing leaf is at distance 1 from it, or is absent.”

Here is the extremal fact behind the test. On [0,M], an apex can reach M only when every one of its leaves lies in {0,M}. Induct on depth. One child of an M apex is M, so its entire footprint is extreme by induction. The other child's footprint differs by one outer leaf. If that new leaf is nonextreme, its value stays nonextreme along the one outer chain, since each companion is computed entirely from extreme leaves; the other child cannot then be zero. On an extreme footprint the usual XOR recurrence determines whether M actually occurs.

Now take one difference of a width-two alphabet: the new row has cap two. Zero initial leaves in this row give zero apices on all shorter prefixes. Its first nonzero leaf survives a zero prefix unchanged, so if it is 2 it fails immediately. If it is 1, every longer prefix contains a nonextreme leaf and its apex cannot reach 2. This proves both tests and the exact failure index. A direct replay over 29,523 positive words of lengths 1 to 9 checked the failure indices.

**Actual-prime consequence for an already placed wall.** If the leaves are consecutive-prime half-gaps starting at a prime greater than 3, all in {1,2,3}, and D≥2, the block is safe iff its first two gaps in prime units are **2,4**. Two initial gaps of 2 would give three successive odd numbers of which one is divisible by 3. This is an exact test for grafting a wall at the left of a capped prime window. It neither certifies a cap on arbitrary prime windows nor moves the statement to the genuine prime-2 wall.

## All terminal maps on positive cap-three collars

Fix a collar W of at least two leaves, all positive and at most 3. Append a variable x∈{0,1,2,3}. Record the apex as a four-digit word at the four choices of x. Exactly six different words are possible, at every collar length ≥2:
`0101, 1010, 1012, 1210, 2101, 3210`.

To prove exhaustion let b be the last leaf of W and let A=ΔW. The transfer first sends x to |x−b| and then uses the right edge of A as the successive fold centers. If A contains 1, the terminal results for x=1,2,3 are binary by the extremal fact applied to cap two. As a function of x successive outputs differ by exactly 1, since each individual fold preserves that adjacency. The output at x=0 is at most 2 by the cap-three extremal fact (a 1 or 2 occurs in W). This gives 0101, 1010 or 2101. If A contains only 0 and 2, all right-edge centers are 0 or 2. Center 0 is the identity; a positive even number of folds across 2 acts by 0121 and an odd number by 2101. If b=2 in this case, every leaf of W is even and thus equals 2, giving 2101. If b=1, the two parities give 1012 or 1210. If b=3, the same two words result when a fold across 2 occurs, and 3210 results when none occurs. Realizing witnesses of arbitrary length are the three constant words, (3,1,…,1), and (2,1,…,1), (3,2,…,2); the last two have alternating binary outputs of opposite phase since their bottom rows differ by 1 and their first-difference rows coincide.

For four or more cap-three half-gaps of consecutive primes starting above 5, the all-3 word is impossible by reduction modulo 5. Thus **at most five** maps remain, and all five occur already at width four, with starting primes respectively:
`0101→7, 1010→11, 1012→3299, 1210→47, 2101→13`.
These are terminal maps conditional on x belonging to the displayed range. In the first two cases all possible immediate replies are safe, yet the numeric output differs by one at every input. A further prescribed fold against height 2 distinguishes the two phases. A safety flag is therefore not even an exact compositional description on this genuinely prime-supported palette.

For comparison the full map count is ten when zero-height leaves are allowed at an interior time: a nonextreme leaf forbids output 3, leaving the eight length-three walks on 0–1–2. Extreme-only collars supply identity and reversal on [0,3]. All ten are realized by collars of length at most three; zero padding on the left of the data is not needed for the at-most-three statement.

```python
from itertools import product
from math import isqrt
def diff(A):
    return [abs(a-b) for a,b in zip(A,A[1:])]
def first_failure(A):
    k=0
    while A:
        if A[0] > 1: return k
        A=diff(A); k+=1
def apex(A):
    while len(A)>1: A=diff(A)
    return A[0]
def transfer(A):
    return ''.join(str(apex([*A,x])) for x in range(4))
for n in range(1,10):
    for A in product(range(1,4), repeat=n):
        j=next((i for i,x in enumerate(A) if x!=1),None)
        expected=0 if A[0]!=1 else j if j is not None and A[j]==3 else None
        assert first_failure(A)==expected
G={transfer(A) for n in range(1,4) for A in product(range(4),repeat=n)}
assert len(G)==10
def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))
for p,R in [(7,'0101'),(11,'1010'),(3299,'1012'),(47,'1210'),(13,'2101')]:
    P=[p]
    for k in range(4):
        x=P[-1]+1
        while not prime(x): x+=1
        P.append(x)
    assert prime(p)
    A=[(b-a)//2 for a,b in zip(P,P[1:])]
    assert max(A)<=3 and transfer(A)==R
```
