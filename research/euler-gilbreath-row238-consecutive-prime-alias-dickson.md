# A full adjacency fence for the wrong row-238 height

The [admissible wrong-height translate](./gilbreath-row238-translated-wrong-height-global-wheel-alias.md) can be upgraded to an exact **conditional consecutive-prime** result. This does not refer to the apex of the triangle starting at 2. Rather, the same 239 coarse gap bands can occur arbitrarily far out, with the wrong local height pair (0,0), assuming Dickson's conjecture.

The 240 marked offsets Q run from 0 to 4482. Between them are exactly 2002 unmarked even offsets; all odd offsets give even integers because the starting site is odd. Preserve the existing residue choice x=1955268054811 for the sixteen-test wheel. This intercept choice already forces divisibility at 1512 of the 2002 unmarked even offsets and never at a mark. The remaining 490 offsets can all be fenced by **122 additional prime residue constraints**, the largest additional prime only **1117**. This is an explicit upper bound, not an optimum.

For each entry (p,r) in F below require the absolute starting site N=-r mod p. The entries use distinct primes outside the original wheel and avoid every mark. The construction greedily covered with 109 primes using classes with at least two unmarked offsets still uncovered, then used thirteen unused primes to patch individual remaining offsets. The data below are the certificate; no greedy tie conventions are needed to verify them.

With CRT write N=N0+Mt. For primes dividing M, no marked linear form N0+Mt+q is ever divisible by that prime. For primes not dividing M, t maps bijectively to N mod p, and the translated mark set is admissible as in the linked note. Therefore the 240 affine forms meet [Dickson's admissibility hypothesis (Maynard, *Dense clusters of primes in subsets*)](https://compositio.nl/Content/prize2018_maynard.pdf). If Dickson holds, they are simultaneously prime for infinitely many t. For sufficiently large such t, all unmarked integers between the endpoints are composite by the fence, so this would be a block of 240 **consecutive** primes. Differences and both local heights are unchanged by translation. Without Dickson, the exact conclusion is a sieve progression with every nonmark composite and an admissible marked tuple.

## Certificate

```python
from math import isqrt
Q=set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
base=[2,3,5,7,11,13,61,809,5897,29,67,73,2628827,71,2702879,17,63968039]
x=1955268054811
F=[[19,5],[23,7],[31,30],[37,14],[43,38],[41,31],[53,36],[47,18],[59,26],[79,42],[89,48],[97,65],[103,94],[107,44],[137,10],[83,29],[113,64],[101,37],[109,8],[131,57],[151,65],[163,47],[127,70],[139,74],[149,85],[157,49],[167,25],[173,141],[179,2],[181,71],[191,187],[193,140],[229,219],[239,136],[257,111],[269,103],[281,240],[331,40],[197,115],[199,175],[211,102],[223,107],[227,130],[233,104],[241,116],[251,160],[263,203],[271,6],[277,99],[283,82],[293,56],[307,4],[311,305],[313,201],[317,273],[347,71],[349,313],[353,76],[359,50],[373,202],[383,52],[397,9],[449,355],[457,309],[461,229],[571,459],[661,12],[709,156],[337,151],[367,318],[379,50],[401,243],[409,21],[419,21],[421,139],[431,303],[433,60],[439,431],[443,125],[463,436],[467,6],[487,307],[499,159],[503,211],[521,58],[523,22],[541,282],[547,264],[557,324],[563,172],[569,554],[599,467],[601,327],[613,563],[619,55],[643,210],[647,53],[673,447],[719,321],[733,339],[757,475],[773,183],[857,608],[863,367],[919,242],[947,578],[1009,152],[1063,897],[1117,8],[479,441],[509,311],[577,560],[491,262],[587,46],[593,112],[389,100],[631,244],[607,450],[617,516],[641,382],[677,288],[653,490]]
def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
assert len(Q)==240 and min(Q)==0 and max(Q)==4482
assert all((x+q)%p for q in Q for p in base)
assert len(F)==122 and max(p for p,r in F)==1117
assert len({p for p,r in F})==len(F)
assert all(prime(p) and p not in base for p,r in F)
assert all(q%p!=r for q in Q for p,r in F)
gaps=set(range(0,4483,2))-Q
assert len(gaps)==2002
left={d for d in gaps if all((x+d)%p for p in base)}
assert len(left)==490
assert all(any(d%p==r for p,r in F) for d in left)
# Directly verify admissibility: p>240 cannot be filled.
assert all(len({q%p for q in Q})<p for p in range(2,241) if prime(p))
```
