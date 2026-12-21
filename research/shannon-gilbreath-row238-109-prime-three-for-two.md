# Row 238: 109 paid classes using a three-for-two exchange

Two strict two-for-one exchanges followed by one three-for-two exchange turn an independent cap-683 bank into a **109-paid-class** rephased integer fence. The cap is 1327, so keep Hardy's cap-677 construction for the separate cap objective. The rephased unrestricted cardinality bracket is now **96–109**, using the exact fractional lower bound. No claim of global optimality.

## Exact exchange rule

Let U be the rigid holes and let S_p be the chosen class of prime p restricted to U. Delete a set D of paid rows. Define H as the union of the old uncovered holes and all holes whose nonempty set of covering prime names was contained in D. Replacement rows work iff their union misses at most four members of H. A replacement class containing at least two members of H has prime dividing one of their nonzero differences, so the multisite replacement search is finite with no prime cap. A singleton replacement can use an arbitrary fresh prime greater than the window. In particular, for a three-for-two repair, enumerate the finite prime-factor banks of pair differences, plus singleton options, and test pairwise unions (distinct prime names).

The two-for-one exchanges:
[[[509,179],[563,288],[709,197]],[[653,281],[677,360],[1327,441]]]

The three-for-two exchange:
remove [[317,282],[569,51],[683,658]], add [[1307,282],[857,658]].

Final singleton offsets: [1822,2650,3546,3666]. The starting cap-683 bank used 112 paid rows and singleton offsets [906,1768,1822,2650]. A local-switch search retaining individual coverage counts rather than aggregate weights produced it.

## Independent verifier

```python
from math import isqrt
Q=set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
base=set([2,3,5,7,11,13,61,809,5897,29,67,73,2628827,71,2702879,17,63968039])
rigid=[3,5,7,11,13,17,29,67,73]
x0=1955268054811
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,70],[131,31],[137,90],[139,124],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,173],[223,153],[227,217],[229,114],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[331,40],[337,94],[347,31],[349,313],[353,31],[359,192],[367,99],[373,354],[379,50],[383,160],[389,146],[397,10],[401,60],[409,84],[419,248],[421,235],[431,406],[433,81],[439,129],[443,188],[449,324],[457,418],[461,360],[463,309],[467,193],[479,48],[487,383],[491,206],[499,156],[503,130],[521,517],[523,150],[541,80],[547,136],[557,430],[571,459],[577,144],[587,301],[593,543],[599,288],[601,312],[607,85],[613,87],[617,558],[619,598],[631,355],[641,504],[643,284],[647,68],[659,501],[661,102],[673,22],[709,197],[1327,441],[1307,282],[857,658]]
flex=[[61,59],[71,37],[809,257],[5897,1822],[2628827,2650],[2702879,3546],[63968039,3666]]
def prime(p): return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
rows=[(p,-x0%p) for p in rigid]+flex+F
assert len(Q)==240 and len(F)==109
assert len(rows)==len(set(p for p,r in rows))
assert max(p for p,r in F)==1327
assert all(p not in base for p,r in F)
assert {p for p,r in flex}==base-set(rigid)-{2}
assert all(prime(p) and 0<=r<p and all(q%p!=r for q in Q) for p,r in rows)
U={d for d in range(0,4483,2) if d not in Q
  and all((x0+d)%p for p in rigid)}
assert len(U)==515
assert {d for d in U if all(d%p!=r for p,r in flex[:3]+F)}==set([1822,2650,3546,3666])
assert all(any(d%p==r for p,r in rows) for d in range(0,4483,2) if d not in Q)
x,M=1,2
for p,r in rows:
    x+=M*((-r-x)*pow(M,-1,p)%p)
    M*=p
x+=M
assert x>max(p for p,r in rows) and x%2==1
assert all((x+r)%p==0 for p,r in rows)
assert all((x+q)%p for q in Q for p,r in rows)
```

## Three archive transfers

From the [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the wired open-leg hexagon retains incompatible local minima; the root-perspective line graph carries named incident edges rather than degrees; the Toda tree/chord gauge retains the cycle-product obstruction. The common operation here is to retain the set of covering row names at every hole, then price only the support that disappears when a specified block is deleted. A union-weight bound for disjoint blocks of primes preserves their internal overlap. The three-for-two repair goes further: each block must contain one actual selected residue in each row.

This is an unconditional composite fence, not proof of simultaneous primality of the marked sites or a resolution of Gilbreath. 
