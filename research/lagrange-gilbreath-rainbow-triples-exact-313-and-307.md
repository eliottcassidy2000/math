# The first two rainbow triple brackets close at 183 and 181 guards

Keep [Kaczynski's fixed word and wheel phase](https://github.com/eliottcassidy2000/each-problem/blob/98a1eb71bbaca95deca7bbeb995a3c856556d0d6/gilbreath/first-rainbow-triple-exact-guard-cost.md): short-gap positions (3,4,10), phase 631618781 modulo the wheel through 29, and 283 unguarded half-offsets. When the extra primes are required to be at least 313, the exact bill is **183**. At prime floor 307 it is **181**. In both cases all other unguarded sites receive singletons using distinct primes greater than the span. This is a fixed-input arithmetic packing certificate, not a prime run.

The 313 case saves 100 guards. The previously identified capacity sum is 101, but the unique maximum 317 triple and 953 pair both use site 13, giving the upper bound of 100 savings. The packed witness below attains it.

The 307 case saves 102 guards. A **nonnegative rational price on each site and each prime label** gives an upper bound of 102.394 on savings: every potential class assignment S at prime p costs at least |S|−1 in the combined prices. A valid packing spends each price at most once. Because total savings are integral, 102 is an upper bound, matched by the second witness below. This strengthens the two discrete collision constraints: the price check includes the smaller conflict contributions across all remaining sites. An optimization solver was used to discover the witnesses and prices, but the certificates require only integer arithmetic to check.

## Exact replay (standalone Python)

```python
from itertools import combinations
from math import isqrt

WHEEL = (3,5,7,11,13,17,19,23,29)
S = [0]
for i in range(16):
    S.append(S[-1] + (3 if i in (3,4,10) else 75))
R = [x for x in range(985) if x not in S and
     all((631618781+2*x)%p for p in WHEEL)]
P = [p for p in range(307,985) if all(p%q for q in range(2,isqrt(p)+1))]
assert len(R) == 283

def allowed(p):
    groups = {}
    protected = {x%p for x in S}
    for x in R:
        if x%p not in protected:
            groups.setdefault(x%p, []).append(x)
    return list(groups.values())

# A row is [prime, covered half-offsets ...].
A313 = [[313,25,651,964],[317,271,588],[331,393,724],[337,348,685],[347,328,675],[349,300,649],[353,283,636],[359,304,663],[367,399,766],[373,288,661],[379,294,673],[383,346,729],[389,211,600],[397,336,733],[401,265,666],[409,339,748],[419,301,720],[421,333,754],[431,295,726],[433,330,763],[439,255,694],[443,358,801],[449,250,699],[457,234,691],[461,280,741],[463,321,784],[467,238,705],[479,166,645],[487,258,745],[491,244,735],[499,291,790],[503,190,693],[509,181,690],[521,235,756],[523,216,739],[541,270,811],[547,249,796],[557,193,750],[563,220,783],[569,169,738],[571,204,775],[577,246,823],[587,91,678],[593,223,816],[599,256,855],[601,273,874],[607,243,850],[613,165,778],[617,178,795],[619,99,718],[631,195,826],[641,199,840],[643,138,781],[647,124,771],[653,151,804],[659,229,888],[661,159,820],[673,210,883],[677,154,831],[683,106,789],[691,174,865],[701,118,819],[709,180,889],[719,49,768],[727,78,805],[733,108,841],[739,105,844],[743,115,858],[751,129,880],[757,96,853],[761,133,894],[769,144,913],[773,70,843],[787,141,928],[797,139,936],[809,130,939],[811,168,979],[821,85,906],[823,81,904],[827,46,873],[829,66,895],[839,61,900],[853,18,871],[857,103,960],[859,90,949],[863,55,918],[877,48,925],[881,40,921],[883,63,946],[887,64,951],[907,24,931],[911,4,915],[919,39,958],[929,34,963],[937,36,973],[941,28,969],[947,1,948],[953,13,966],[967,3,970]]
A307 = [[307,369,676],[311,25,336,958],[313,40,666,979],[317,13,330,964],[331,333,664],[337,348,685],[347,358,705],[349,375,724],[353,346,699],[359,319,678],[367,294,661],[373,360,733],[379,339,718],[383,211,594],[389,304,693],[397,399,796],[401,235,636],[409,270,679],[419,181,600],[421,273,694],[431,244,675],[433,258,691],[439,234,673],[443,220,663],[449,271,720],[457,321,778],[461,280,741],[463,291,754],[467,223,690],[479,250,729],[487,288,775],[491,328,819],[499,249,748],[503,265,768],[509,229,738],[521,295,816],[523,243,766],[541,300,841],[547,216,763],[557,199,756],[563,238,801],[569,166,735],[571,174,745],[577,204,781],[587,139,726],[593,190,783],[599,256,855],[601,138,739],[607,246,853],[613,210,823],[617,178,795],[619,165,784],[631,195,826],[641,130,771],[643,168,811],[647,193,840],[653,283,936],[659,91,750],[661,159,820],[673,255,928],[677,154,831],[683,106,789],[691,99,790],[701,103,804],[709,180,889],[719,169,888],[727,78,805],[733,141,874],[739,105,844],[743,115,858],[751,129,880],[757,108,865],[761,133,894],[769,144,913],[773,70,843],[787,96,883],[797,124,921],[809,151,960],[811,39,850],[821,118,939],[823,81,904],[827,46,873],[829,66,895],[839,61,900],[853,18,871],[857,49,906],[859,90,949],[863,55,918],[877,48,925],[881,85,966],[883,63,946],[887,64,951],[907,24,931],[911,4,915],[929,34,963],[937,36,973],[941,28,969],[947,1,948],[967,3,970]]

def verify(A, cut, savings):
    used, colors = set(), set()
    for p,*v in A:
        assert p in P and p >= cut and p not in colors and len(v) >= 2
        assert len(v) == len(set(v)) and not used.intersection(v)
        assert any(set(v) <= set(a) for a in allowed(p))
        used.update(v)
        colors.add(p)
    assert sum(len(row)-2 for row in A) == savings

verify(A313,313,100)
verify(A307,307,102)
# Capacities at 313, including the literal clash at offset 13.
assert sum(max(0, max(map(len, allowed(p)), default=0)-1)
           for p in P if p >= 313) == 101
assert [a for a in allowed(317) if len(a)>=3] == [[13,330,964]]
assert [a for a in allowed(953) if len(a)>=2] == [[13,966]]

# Integer units of 1/1000, in ascending R order, then ascending P order.
dual = [465,516,527,447,488,479,429,492,483,463,466,474,465,446,393,384,375,433,438,421,429,404,408,340,388,331,380,383,313,375,375,363,295,358,349,341,340,268,321,259,325,313,242,304,300,291,286,280,215,271,268,263,197,250,179,250,170,230,222,152,213,206,134,125,188,117,179,183,170,172,175,161,167,152,155,72,138,63,142,117,45,113,117,105,27,97,18,81,0,0,75,0,45,55,59,47,50,0,18,30,0,14,0,0,9,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,9,0,18,0,0,0,0,0,0,0,0,72,0,18,0,27,0,45,0,117,4,63,0,134,12,21,152,29,90,25,99,108,59,197,67,206,143,87,152,224,95,161,104,100,242,109,250,129,125,268,206,145,142,154,224,150,233,158,242,167,250,322,187,195,340,277,200,212,208,295,375,237,313,233,242,253,331,402,270,278,358,275,283,295,447,303,456,311,465,316,474,336,420,492,429,353,350,361,518,456,375,536,386,474,535,554,492,562,563,500,485,538,428,1078,1040,984,938,959,951,893,934,884,875,896,901,892,840,831,867,813,851,786,834,768,818,809,750,742,784,724,776,715,697,743,679,726,661,652,634,693,668,660,581,572,563,626,618,536,527,518,585,577,568,492,560,543,456,527,447,438,429,502,485,402,393,460,367,435,340,410,402,394,304,377,369,277,352,259,327,224,206,294,188,277,179,269,161,236,134,227,125,202,99,194,90,161,54,0,27,0,9,0,0,0,0,0,0]
assert len(dual)==len(R)+len(P) and min(dual)>=0
assert sum(dual)==102394<103000
D = dict(zip(R,dual))
C = dict(zip(P,dual[len(R):]))
edges = 0
for p in P:
    for a in allowed(p):
        for k in range(2,len(a)+1):
            for v in combinations(a,k):
                assert C[p]+sum(D[x] for x in v)>=1000*(k-1)
                edges += 1
assert edges == 2327
```

The full set of admissible coverage classes is represented even when two guard classes overlap: assign each covered site to exactly one chosen guard, then discard singleton classes when counting savings. The remaining disjoint assigned lists are subsets of the original classes, and the price check includes every such subset. The [marked port principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) is used twice: each price knows its physical site or prime label, and neither can be spent twice. Protected positions stay admissible under the resulting CRT progression; simultaneous prime values there would still need Dickson's conjecture.
