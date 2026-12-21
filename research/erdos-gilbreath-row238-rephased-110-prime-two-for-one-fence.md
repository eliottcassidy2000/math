# A 110-prime rephased row-238 composite fence

Starting with [Hardy's 111-prime integer bank](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md), delete 105 mod 619 and 477 mod 653 and insert 524 mod 769. Reassign the four old singleton primes to **558, 3742, 4408, 4438**. There are **110** paid classes. The largest added prime increases to **769**, so keep the cap-677 bank for the separate cap objective. The nine rigid phases do not change.

This is a two-for-one exchange in the paid rows, with free retuning of the old singletons. Enumerating deletions only requires the private holes and the holes covered by exactly the two deleted rows. A candidate replacement prime covering two of those holes must divide their difference, so the search for a multi-hole repair is finite even without a cap. The following certificate does not depend on the search or its random seed. CRT gives infinitely many positive starts that make every unmarked offset composite. It does not give primes at all marked offsets. In particular this does not contradict the leading-column statement in Gilbreath’s conjecture.

The [cap-599 integral exclusion](https://github.com/eliottcassidy2000/math/blob/273ec634fc91d64be22454fd64e915b0457f5148/research/euler-gilbreath-row238-integral-cap599-exclusion.md) is independent of this construction. The fixed-intercept problem is also distinct.

## Standalone Python verifier

```python
from math import isqrt
Q = set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
old = set([2,3,5,7,11,13,61,809,5897,29,67,73,2628827,71,2702879,17,63968039])
rigid = [[3,2],[5,4],[7,6],[11,6],[13,7],[17,16],[29,6],[67,21],[73,35]]
other = [[61,59],[71,37],[809,257],[5897,558],[2628827,3742],[2702879,4408],[63968039,4438]]
paid = [[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,117],[131,31],[137,90],[139,124],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,173],[223,153],[227,217],[229,183],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,31],[349,313],[353,31],[359,188],[367,99],[373,354],[379,50],[383,160],[389,146],[397,10],[401,60],[409,84],[419,160],[421,235],[431,406],[433,81],[439,129],[443,188],[449,324],[457,136],[461,439],[463,309],[467,193],[479,22],[487,27],[491,206],[499,156],[503,130],[509,212],[521,517],[523,150],[541,192],[547,51],[557,430],[563,107],[569,70],[571,263],[577,144],[587,575],[593,543],[599,288],[601,312],[607,85],[613,87],[617,41],[631,279],[641,86],[643,284],[647,68],[659,501],[661,102],[673,418],[677,360],[769,524]]
rows = rigid + other + paid
def isprime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))
assert len(Q) == 240
assert len(paid) == 110 and max(p for p,r in paid) == 769
assert all(p not in old for p,r in paid)
assert all(p in old and p != 2 for p,r in rigid+other)
assert len(rows) == len({p for p,r in rows})
assert all(isprime(p) and 0 <= r < p and all(d%p != r for d in Q) for p,r in rows)
holes = [d for d in range(0,4483,2) if d not in Q and all(d%p != r for p,r in rigid)]
assert len(holes) == 515
assert all(any(d%p == r for p,r in other+paid) for d in holes)
assert all(any(d%p == r and sum(d%q == s for q,s in other+paid)==1 for d in holes) for p,r in paid)
x, M = 1, 2
for p,r in rows:
    x += M*((-r-x)*pow(M,-1,p)%p)
    M *= p
x += M
assert x % 2 == 1 and x > max(p for p,r in rows)
assert all((x+r)%p == 0 for p,r in rows)
assert all((x+d)%p for d in Q for p,r in rows)
assert all(any((x+d)%p==0 for p,r in rows) for d in range(0,4483,2) if d not in Q)
```

## Frozen-prime stability: up to three changed phases

Ignore the four freely reassigned large old singleton primes, and keep the
nine rigid wheel rows. The remaining bank has 113 named rows (110 paid plus
61, 71, and 809). Any change to one, two, or three of their residue classes
leaves **at least five** of the rigid holes unguarded, even after allowing
each changed row its best admissible new residue. Four old singletons
therefore cannot absorb such a change. One change attains five: replace
188 mod 359 by 199 mod 359. This leaves 906, 3742, 3778, 4408, 4438.

For a nonempty block B of rows, the exposed offsets are precisely the holes
whose old covering-name set is a subset of B. Bound the number that can be
recovered by summing the largest admissible contribution from each changed row
on this exposed set, with its old residue excluded. This overcounts if the
new classes overlap, so its shortfall is a lower bound. A genuinely changed
residue hitting no exposed offset can be replaced for the purpose of this
upper bound by any new residue that hits one. If a row has no admissible
new residue hitting this set, its contribution is simply zero.

This checks a different move from [the three-for-two prime exchange](https://github.com/eliottcassidy2000/math/blob/f7bfe47f480850fd7d352dc1c93de2bced5c371e/research/cauchy-gilbreath-row238-cap769-three-for-two-exact-barrier.md):
the prime names here stay fixed, and the three small flexible old phases
may move. It is not an exclusion of a different 109-prime bank or cap.

```python
from itertools import combinations
from collections import Counter, defaultdict

S = [row for row in other + paid if row[0] <= 2241]
assert len(S) == 113
forbid = [set(q % p for q in Q) for p,r in S]
bins = defaultdict(list)
for u in holes:
    bins[tuple(i for i,(p,r) in enumerate(S) if u % p == r)].append(u)
assert sorted(bins[()]) == [558,3742,4408,4438]

def exposed(B):
    return [u for k in range(len(B)+1)
              for J in combinations(B,k) for u in bins.get(J,())]

for k in (1,2,3):
    least = len(holes)
    for B in combinations(range(len(S)),k):
        A = exposed(B)
        cap = 0
        for j in B:
            p,r = S[j]
            if len(forbid[j]) == p-1:
                # There is no admissible change to this row.
                break
            c = Counter(u % p for u in A if u % p != r and u % p not in forbid[j])
            cap += max(c.values(),default=0)
        else:
            least = min(least,len(A)-cap)
    assert least >= 5

T = [(p,199 if p==359 else r) for p,r in S]
assert all(u%359!=199 for u in Q)
assert [u for u in holes if all(u%p!=r for p,r in T)] == [906,3742,3778,4408,4438]
```
