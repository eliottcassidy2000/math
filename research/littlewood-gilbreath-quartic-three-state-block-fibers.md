# A quartic-block Gilbreath fiber has at most three states

**Exact for bounded synthetic continuations.** Fix the actual 159,999,997 anchor, width 4,080, half-gap cap 8,192 and M=1,155. Read the site residues modulo M and the power moments through degree four in every aligned block of eight half-gaps. Each block has at most three possible integer realizations. Moreover some such coarse observation, with the actual consecutive-prime residue data, has exactly 3^510 full tapes, all with different normalized apex histories. Thus a worst-case side label for *the entire history*, with arbitrary encoded observations rather than physical reads, needs exactly 510 trits or 809 bits. This does not bound the actual prime gaps or determine prime adjacency.

## Every difference, not only the isolated flip

The [sharp isolated-flip analysis](https://github.com/eliottcassidy2000/math/blob/abd9efd27ab11e405802590fde1e3ed967de19f6/research/fermat-gilbreath-3977-quartic-block-and-pooled-quintic.md) uses all-odd block differences. Here allow both parities at each coordinate.

The normalized difference between two feasible blocks is the coefficient vector of P(X)=(1-X)^5(a+bX+cX²), with all coefficients in [-7,7]. Common site residues imply that gap differences are divisible by M, since 2 is invertible mod M. Common degree 0 through 4 moments give the factor (1-X)^5. The fifth binomial moment, in units of M, changes by -Q(1)=-(a+b+c), with Q=a+bX+cX².

The complete list of feasible triples consists of zero and both signs of:
```
(1,1,0)  (0,1,1)  (1,1,1)  (1,2,1)  (2,3,2)
```
Consequently distinct feasible tapes in one block have fifth-binomial-moment distances, divided by M, in {2,3,4,7}. In particular fifth moment modulo 5M identifies a candidate without tailoring the read to the fiber. If adapting the encoding to the coarse data, at most three symbols suffice: translate the least moment to zero, then all others lie in {2,3,4,7}, with pairwise distances in the same set. A check of this four-element set shows that at most two of them can coexist. For candidate enumeration, one may choose any three of the eight half-gaps within their residue classes, then solve the five moment equations on the remaining positions by an invertible Vandermonde matrix.

## Sharp with the actual residue labels

Let h be the vector of actual half-gaps in any of the 510 blocks. Each of the following three block choices is h plus M times one row:
```
0 4 0 0 5 1 1 1
1 0 5 0 0 5 0 1
1 1 1 5 0 0 4 0
```
The shifts of the last two from the first are coefficient vectors for Q=1+X and Q=1+2X+X². They preserve all five moments and have distinct parities, since their difference also has an odd coefficient. Their absolute common observations need not be those of the true prime tape, but every candidate site has its true residue mod M. The first 4,080 true half-gaps after the anchor have maximum 75, by the cited prime replay, so the three choices are positive and bounded by 75+5M=5,850, inside the certified cap. Every combination is legal independently across the blocks. This witnesses 3^510 possibilities for one common coarse observation. The [interval Pascal inverse and binary-cooling certificate](https://github.com/eliottcassidy2000/math/blob/ad6a57aadd20f49da0a8441a15eb34832b7b1853/research/littlewood-gilbreath-3977-isolated-apex-moment-obstruction.md) distinguish all those choices as normalized apex histories, while the original prime-2 wall remains one. As 2^808 < 3^510 < 2^809, a single encoded label can fit in 809 bits, and no smaller worst-case label suffices. A local modulo-5M reading per block is a concrete alternative, not an assertion that arbitrary aggregate bits can be obtained using a physical query of that cost.

## Exact finite checks

```python
from itertools import product, combinations
from math import comb
f = [(-1)**j*comb(5,j) for j in range(6)]
def coef(q):
    return tuple(sum(q[j]*f[i-j] for j in range(3)
                     if 0 <= i-j < 6) for i in range(8))
want = {(1,1,0),(0,1,1),(1,1,1),(1,2,1),(2,3,2)}
# |a|,|c| <= 7 by endpoints, |b| <= 42 by the X coefficient.
got = {q for q in product(range(-7,8),range(-42,43),range(-7,8))
       if max(map(abs,coef(q))) <= 7}
assert got == want | {(0,0,0)} | {tuple(-x for x in q) for q in want}
D={2,3,4,7}
assert not any(all(v-u in D for u,v in combinations((0,)+x,2))
               for x in combinations(sorted(D),3))
assert 2**808 < 3**510 < 2**809
```
