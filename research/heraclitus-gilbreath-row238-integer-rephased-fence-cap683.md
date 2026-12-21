# A rephased integer fence at cap 683: 112 paid classes

Follow-up to [Kaczynski's exact fractional cutoff](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/gilbreath-row238-prime-fence-exact-fractional-thresholds.md) and [Euler's cap-691 integer fence](https://github.com/eliottcassidy2000/math/blob/c6e39335709f89c993e0b5c5099b5a36280387c9/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md). Keeping the nine rigid phases, there is a one-residue-per-prime fence with **112 new primes, all at most 683**. The four pre-existing large singletons go to offsets **1176, 2058, 2440, 4176**, the only holes left by the smaller classes. Thus the rephased cap bracket becomes **[599,683]**, and the unrestricted rephased cardinality bracket becomes **[96,112]**. The fixed-intercept bracket is unchanged.

The finite solve reused the old cap-691 assignment minus 691 and ran local switching. Every move changed the class of one prime; temporarily increasing penalties on uncovered offsets helped leave local minima. The accepted endpoint does not use fractional assignments. Every paid row, and each of the seven rephased original rows, has a private offset. This is minimal by deletion within the displayed bank, not a global optimum.

## Standalone verifier

Each pair (p,r) means choose the new start x with x≡−r mod p. Distinct primes make the system CRT-compatible. The code checks the marked offsets, every other even offset, and an exact positive CRT representative. The code also checks the pairwise-distinct prime budget, including the original constraints. All unmarked odd offsets yield even integers; require x>683 so that a covered positive value is genuinely composite, not one of the small primes themselves. For the large original primes one may add the CRT modulus to exceed all primes used.

```python
from math import isqrt
Q = set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
base = set([2,3,5,7,11,13,61,809,5897,29,67,73,2628827,71,2702879,17,63968039])
rigid = [3,5,7,11,13,17,29,67,73]
x_reference = 1955268054811
flex = [[61,10],[71,31],[809,733],[5897,1176],[2628827,2058],[2702879,2440],[63968039,4176]]
paid = [[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,18],[53,36],[59,26],[79,63],[83,29],[89,48],[97,46],[101,50],[103,94],[107,22],[109,85],[113,64],[127,116],[131,44],[137,90],[139,36],[149,46],[151,42],[157,42],[163,95],[167,138],[173,141],[179,6],[181,125],[191,127],[193,30],[197,156],[199,100],[211,170],[223,55],[227,204],[229,149],[233,69],[239,91],[241,157],[251,155],[257,157],[263,52],[269,152],[271,41],[277,241],[281,136],[283,82],[293,12],[307,191],[311,305],[313,105],[317,253],[331,155],[337,180],[347,130],[349,23],[353,76],[359,168],[367,212],[373,283],[379,124],[383,137],[389,279],[397,70],[401,282],[409,172],[419,274],[421,351],[431,356],[433,296],[439,20],[443,58],[449,325],[457,430],[461,360],[463,274],[467,91],[479,110],[487,20],[491,386],[499,339],[503,448],[509,204],[521,60],[523,339],[541,365],[547,26],[557,554],[563,250],[569,466],[571,428],[577,548],[587,411],[593,125],[599,523],[601,158],[607,427],[613,312],[617,40],[619,273],[631,13],[641,532],[643,241],[647,465],[653,192],[659,234],[661,102],[673,440],[677,361],[683,120]]

def isprime(p):
    return p >= 2 and all(p % d for d in range(2,isqrt(p)+1))

rigid_rows = [(p,(-x_reference)%p) for p in rigid]
rows = rigid_rows + flex + paid
assert len(paid)==112 and max(p for p,r in paid)==683
assert {p for p,r in flex}==base-set(rigid)-{2}
assert len(rows)==len({p for p,r in rows})==128
assert all(p not in base for p,r in paid)
assert all(isprime(p) and 0<=r<p and all(q%p!=r for q in Q) for p,r in rows)
U = {d for d in range(0,4483,2) if d not in Q
     and all(d%p!=r for p,r in rigid_rows)}
assert len(U)==515
assert {d for d in U if all(d%p!=r for p,r in flex[:3]+paid)} == {1176,2058,2440,4176}
assert all(any(d%p==r for p,r in rows) for d in range(0,4483,2) if d not in Q)
assert all(any(d%p==r and sum(d%q==s for q,s in rows)==1 for d in U)
           for p,r in flex+paid)

x, M = 1, 2
for p,r in rows:
    x += M*((-r-x)*pow(M,-1,p)%p)
    M *= p
x += M
assert x > max(p for p,r in rows) and x%2==1
assert all((x+r)%p==0 for p,r in rows)
assert all((x+q)%p for q in Q for p,r in rows)
```

This guarantees that unmarked positions are composite throughout the positive CRT progression, not that all marked positions are prime. The Dickson implication and the distinction between a local wrong-height pattern and the prime-2 wall remain as in the source.
