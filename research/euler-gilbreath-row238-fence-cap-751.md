# Row-238 wrong-height adjacency fence with 121 classes and prime cap 751

Shares the fixed original-wheel intercept 1955268054811 and the same marked wrong-height profile with the [earlier cap bracket](gilbreath-row238-adjacency-fence-prime-cap-613-769.md). A new explicit fence uses **121** extra residue classes and maximum **751**. The peer's lower certificate still gives 613, so the current bound for this fixed intercept is **613–751**. This improves both the previous 124-class cap-769 fence and the previous 122-class cap-1117 fence. The local repair search was heuristic; the resulting certificate below is exact. A failed search at a lower cap is not an exclusion.

A move replaces a prime's chosen residue by one containing a currently uncovered offset. Its score is the gained uncovered weight minus the newly uncovered weight. Weighting hard-to-cover offsets and temporarily limiting reversals lets a chain of replacements repair the fence after its largest prime is removed. The proof of feasibility is only the direct verifier below; no search assumptions enter it.

```python
from math import isqrt
Q=set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
base=[2,3,5,7,11,13,61,809,5897,29,67,73,2628827,71,2702879,17,63968039]
x=1955268054811
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,18],[53,36],[59,26],[79,42],[83,29],[89,48],[97,65],[101,37],[103,94],[107,44],[109,54],[113,64],[127,109],[131,74],[137,10],[139,99],[149,46],[151,28],[157,42],[163,47],[167,25],[173,116],[179,2],[181,71],[191,68],[193,90],[197,115],[199,88],[211,167],[223,5],[227,35],[229,219],[233,104],[239,58],[241,72],[251,122],[257,134],[263,99],[269,152],[271,6],[277,49],[281,102],[283,47],[293,202],[307,16],[311,147],[313,155],[317,141],[331,75],[337,48],[347,240],[349,313],[353,76],[359,41],[367,153],[373,327],[379,152],[383,162],[389,9],[397,371],[401,282],[409,328],[419,149],[421,130],[431,133],[433,82],[439,435],[443,172],[449,376],[457,430],[461,272],[463,309],[467,193],[479,48],[487,315],[491,333],[499,40],[503,24],[509,350],[521,60],[523,70],[541,156],[547,136],[557,101],[563,74],[569,205],[571,263],[577,32],[587,117],[593,582],[599,283],[601,200],[607,12],[613,466],[617,10],[619,251],[631,133],[641,504],[643,313],[647,372],[653,448],[659,22],[661,164],[673,607],[677,418],[683,204],[691,139],[701,52],[709,121],[719,435],[727,339],[733,303],[739,699],[743,12],[751,161]]
def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
assert len(Q)==240 and min(Q)==0 and max(Q)==4482
assert all((x+q)%p for q in Q for p in base)
assert len(F)==len({p for p,r in F})==121
assert max(p for p,r in F)==751
assert all(prime(p) and p not in base for p,r in F)
assert all(q%p!=r for q in Q for p,r in F)
U={d for d in range(0,4483,2) if d not in Q and all((x+d)%p for p in base)}
assert len(U)==490
assert all(any(d%p==r for p,r in F) for d in U)
assert all(any(sum(d%p1==r1 for p1,r1 in F)==1
               for d in U if d%p==r) for p,r in F)
```

Each listed class is individually indispensable **within this bank**. That does not establish global cardinality optimality. CRT makes all unmarked integers composite (for sufficiently large starts); obtaining simultaneous primality of the marked sites still requires the separate Dickson hypothesis described in the [adjacency construction](euler-gilbreath-row238-consecutive-prime-alias-dickson.md).
