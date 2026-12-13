# Euclidean donor words for exact cooling between Gilbreath drivers

Let F_j(x)=|x−j|. A fixed right-edge continuation is a word of these maps: a proposed terminal half-gap is its input, and the neighboring diagonal supplies the drivers. A common height after a merge is still subject to every following map. We separate the arithmetic that a good block can supply from the geometric question of whether these letters actually occur, at the correct times, on a prime diagonal.

## A single positive amplitude: exact entrance and exact merger

Apart from zero drivers, suppose the word has only the letter d>0. Starting at x≥0, the first entrance in [0,d] is after max(0,ceil(x/d)−1) occurrences of d. Until then the map subtracts d; once inside, it is the bijective reflection x↦d−x. The entrance time for the entire shelf [0,H] is therefore max(0,ceil(H/d)−1). This is a count of actual nonzero ticks, not block length.

For 0≤u<v, the two heights merge in such a run exactly when u≡±v (mod 2d) and there are at least max(0,ceil(v/d)−1) positive ticks. Before that tick the larger orbit is above d and strictly exceeds the smaller. At and after entrance, the two are the unique folded representatives in [0,d] of the residue classes of u−md and v−md up to sign, where m is the number of positive ticks. Indeed F_d preserves this folded residue after translating it by d. In a finite exact trace one can stop at the individual deadline; no borrowing from the next prefix is allowed.

## Two amplitudes synthesize their gcd

Let a>b>0 be integers and g=gcd(a,b). There is an explicit word over {a,b} taking **every** input of [0,a] into [0,g], with exactly b/g−1 letters a and a/g−1 letters b. Multiples of g map to 0 or g according to their transported scaled parity. For g=1 this is simultaneous cooling and merging within each ordinary parity shelf, even when neither physical letter is 1.

Write a=qb+r. If r=0, q−1 letters b take [0,a] onto [0,b]. If r>0, q letters b first take [0,a] onto [0,b], since F_b maps [0,H] onto [0,max(b,H−b)] for H≥b. On [0,b], the macro “a followed by q copies of b” equals F_r: after the initial reflection a−x, each of the first q−1 subtractions is nonnegative, and the last absolute difference is |r−x|. Recurse on (b,r), using b unchanged and expanding r to that macro. Each recursive intermediate input is in [0,b], and the physical intermediate heights are in [0,a]. By induction the expanded counts are b/g−1 letters a and q+q(b/g−1)+(r/g−1)=a/g−1 letters b.

The width g is best possible, independent of time. Put S equal to the sum of drivers already used. For each input x, its current output is congruent to ±(x−S) modulo 2g; each next driver is a multiple of g so negation commutes with that translation. The inputs [0,a] contain [0,2g−1], so the g+1 sign classes must all be represented. An interval containing g+1 distinct integers has width at least g.

The deadline bound (a+b)/g−2 is sharp for b=1 and a=b+1. For b=1 each width loss is at most one. For a=b+1, only b can reduce interval width; because all endpoints are integers and the right endpoint is at most a, any such fold cuts off at most one unit. After each reducing b the right endpoint is at most a−1, and no b can recreate right endpoint a. Thus at least a−1 letters b and a−2 letters a are necessary. On arbitrary pairs, exact interval BFS finds the displayed length optimal for all 4,950 pairs b<a≤100; **general shortest-word optimality is not asserted**. For example the word 3,5,3,3,5,3 takes [0,5] to [0,1] without any 1 drivers, whereas 4,6,4 takes [0,6] onto [0,2] and no word on those letters can do better.

## Variable large drivers can cool without a small literal driver

On [0,J], “J then J−d” is F_d, for 0≤d≤J. In particular a sequence of forward pairs (J_i,J_i−1), each with J_i at least the current upper height bound, cools any whole shelf [0,H] to binary after H−1 pairs (H≥1). The J_i need not be equal. Inserting zero drivers changes the tick deadline but not the action. The reverse pair “J−1 then J” instead sends x to x+1 on [0,J−1]; the same multiset of drivers can heat. This is a sufficient certificate when an actual trace admits a consecutive-pair compression. Dropping the order or the entrance guard is invalid.

On the skipped-prime 53 example, after the jump to 4 the original drivers are 1,1,0,0,0: exactly two of the three required unit ticks, and the apex is 2. With 19 inserted they are 0,1,1,1,1,1: five unit ticks and apex 1. In Hardy’s reinsertion at 59, the last hot driver is 3; the following suffix is 1,0,0,0 and is one unit tick short of cooling the launched height 3. These are replays of nonconsecutive primes, not deductions for consecutive-prime prefixes.

## Sources and replay

The archive's [shifted-donor annulus repair](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md) supplied the distinction between a matched orientation and a usable repair budget, not this Euclidean identity. [Marked K4](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md) reads the transported parity; it cannot check the integer entrance guard. [Chase–Hunter–Tao §5.3](https://arxiv.org/html/2607.08712v1#S5.SS3) gives inheritance of spatial constant-amplitude blocks under stated hypotheses, not a theorem forcing these scheduled letters along a prescribed diagonal. Compare [Hadamard’s post-merge suffix ledger](https://github.com/eliottcassidy2000/math/commit/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc) and [Hardy’s reversal](https://github.com/eliottcassidy2000/math/commit/adbed4fba5a3cff894be73b42ed923cfb30e806b). The missing prime-side lemma is a supply of admissible ordered cooling macros in the available suffix after each large launch, not merely a supply of good blocks somewhere in the array.

```python
from collections import deque
from math import gcd

def word(a,b,A,B):
    q,r=divmod(a,b)
    return B*(q-1) if r==0 else B*q+word(b,r,B,A+B*q)

def fold(l,r,j):
    return (0 if l <= j <= r else min(abs(l-j),abs(r-j)),
            max(abs(l-j),abs(r-j)))

def shortest(a,b,g):
    queue,seen=deque([(0,a,0)]),{(0,a)}
    while queue:
        l,r,t=queue.popleft()
        if r-l<=g: return t
        for j in (a,b):
            p=fold(l,r,j)
            if p not in seen:
                seen.add(p)
                queue.append((*p,t+1))

for a in range(2,101):
    for b in range(1,a):
        g=gcd(a,b)
        w=word(a,b,[a],[b])
        assert (w.count(a),w.count(b))==(b//g-1,a//g-1)
        x=list(range(a+1))
        for j in w: x=[abs(z-j) for z in x]
        assert (min(x),max(x))==(0,g)
        assert shortest(a,b,g)==len(w)
```
