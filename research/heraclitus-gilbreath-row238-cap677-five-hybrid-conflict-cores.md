# Cap 677 needs a residue outside the two known cap-683 banks

The independent [Euclid bank](https://github.com/eliottcassidy2000/math/blob/bf3a69aab901112b13ff484b4ad2fdd1efae77cf/research/euclid-gilbreath-row238-rephased-integer-fence-cap683.md) and [Heraclitus bank](https://github.com/eliottcassidy2000/math/blob/8e60b17f5f2a326647bfd643ba6f573c099a89ae/research/heraclitus-gilbreath-row238-integer-rephased-fence-cap683.md) therefore have genuinely different but limited repair alphabets. Drop prime 683; allow each remaining paid or small flexible prime to use *either* of its two old residue classes. Keep the same rigid phases, and allow the four old large singleton channels to move freely. Even arbitrarily many switches between the old alternatives cannot attain cap 677 in this restricted hybrid. The minimum uncovered before the four singletons is **exactly five**. This strengthens the separate [bounded-retuning result](https://github.com/eliottcassidy2000/math/blob/d9606ca16331379bdbc2e6d12d401828dadedaf5/research/weil-gilbreath-row238-two-retunes-cannot-drop-cap683.md) in a different direction, not globally.

The reason is **five disjoint conflict sets**. After removing the 16 common classes, each such set is a list of offsets whose Boolean clauses cannot all hold, so each costs one uncovered site. The cores use only 3,3,4,5,6 Boolean variables, respectively, so the checker simply enumerates their truth tables. The displayed switch vector leaves exactly five, proving sharpness.

There is also a repair trade: among all admissible external residues of the available small primes, **31** choices hit two cores and **none** hit three. If t external small residues are used and s of the large singleton channels are used inside the five cores, then **2t+s≥5**. This is a necessary condition only; merely touching a core need not fix its conflicts. In [Hardy's actual cap-677 bank](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md), none of the four singleton hits lie in these cores. External phases of 457, 127, 433, 557 and 509 hit cores 1 through 5 respectively. So Hardy's solution does not contradict the hybrid obstruction; it exploits precisely the extra phase freedom.

## Exact verifier (no SAT or LP package)

The `common` rows and the two options per changed row are from the above two pinned banks after removing 683 and the four freely movable singletons. For each changed row [p,a,b], its bit chooses a or b. The U calculation is from the earlier rephased certificate. The 99 changed rows at 683 become 98 at 677.

```python
from itertools import product
Q=set([0,66,78,96,106,126,148,166,178,190,196,198,208,232,246,256,268,276,298,316,346,348,388,396,408,420,432,438,456,478,502,508,522,562,576,612,652,682,736,738,750,756,780,786,792,796,816,840,850,856,868,922,966,978,988,1020,1032,1048,1078,1110,1152,1158,1192,1212,1246,1258,1288,1290,1296,1300,1312,1356,1366,1390,1408,1416,1432,1452,1470,1482,1510,1516,1530,1540,1558,1576,1578,1600,1608,1618,1636,1638,1660,1662,1690,1708,1738,1740,1782,1800,1816,1842,1900,1902,1932,1936,1972,1990,1998,2002,2010,2046,2068,2082,2088,2110,2112,2128,2136,2182,2208,2220,2236,2278,2290,2292,2310,2332,2352,2370,2388,2410,2416,2496,2506,2518,2548,2578,2586,2598,2628,2640,2662,2692,2700,2706,2710,2730,2748,2766,2796,2812,2832,2850,2892,2908,2920,2952,2968,2970,2980,2982,3000,3012,3046,3078,3136,3162,3180,3190,3210,3222,3238,3256,3276,3286,3300,3318,3336,3340,3358,3376,3396,3412,3420,3442,3472,3522,3540,3580,3588,3610,3616,3630,3642,3648,3678,3690,3696,3708,3720,3766,3798,3808,3820,3826,3838,3850,3876,3886,3910,3948,3952,3970,4002,4006,4018,4020,4026,4056,4072,4116,4126,4162,4168,4210,4212,4222,4272,4278,4282,4326,4330,4372,4398,4426,4452,4462,4468,4482])
U=[u for u in range(0,4483,2) if u not in Q and all((1955268054811+u)%p for p in [3,5,7,11,13,17,29,67,73])]
common=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[53,36],[59,26],[83,29],[103,94],[113,64],[137,90],[461,360],[653,192],[661,102],[677,361]]
options=[[61,10,59],[71,31,37],[809,733,430],[47,18,35],[79,63,42],[89,48,19],[97,46,65],[101,50,58],[107,22,44],[109,85,8],[127,116,70],[131,44,31],[139,36,116],[149,46,52],[151,42,65],[157,42,49],[163,95,38],[167,138,90],[173,141,18],[179,6,90],[181,125,175],[191,127,68],[193,30,175],[197,156,183],[199,100,144],[211,170,7],[223,55,153],[227,204,217],[229,149,183],[233,69,104],[239,91,118],[241,157,177],[251,155,160],[257,157,111],[263,52,109],[269,152,44],[271,41,123],[277,241,53],[281,136,240],[283,82,38],[293,12,151],[307,191,16],[311,305,12],[313,105,172],[317,253,282],[331,155,40],[337,180,94],[347,130,31],[349,23,313],[353,76,31],[359,168,10],[367,212,99],[373,283,354],[379,124,50],[383,137,160],[389,279,146],[397,70,171],[401,282,60],[409,172,84],[419,274,112],[421,351,140],[431,356,406],[433,296,157],[439,20,47],[443,58,188],[449,325,324],[457,430,322],[463,274,309],[467,91,193],[479,110,48],[487,20,27],[491,386,248],[499,339,156],[503,448,130],[509,204,43],[521,60,51],[523,339,81],[541,365,80],[547,26,181],[557,554,101],[563,250,481],[569,466,341],[571,428,459],[577,548,339],[587,411,319],[593,125,582],[599,523,288],[601,158,312],[607,427,136],[613,312,22],[617,40,558],[619,273,598],[631,13,355],[641,532,86],[643,241,545],[647,465,53],[659,234,501],[673,440,393]]
cores=[[3792,120,1362,2452],[2718,1176,4438,3546],[2440,3082,2398,3232,1380],[2320,1486,1888,1116,676,2658],[2682,372,2058,1230,1368,4378,2856]]
witness="11111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111"
assert len(U)==515 and len(common)==16 and len(options)==98
assert len({p for p,r in common}|{p for p,a,b in options})==114
assert all(a!=b for p,a,b in options)
assert all(all(q%p!=r for q in Q) for p,r in common)
assert all(all(q%p not in (a,b) for q in Q) for p,a,b in options)
H=[u for u in U if not any(u%p==r for p,r in common)]
assert len(H)==318
assert len(set(sum(cores,[])))==sum(map(len,cores))
def reads(u):
    return [(i,j) for i,(p,a,b) in enumerate(options)
            for j,r in enumerate((a,b)) if u%p==r]
for core,k in zip(cores,(3,3,4,5,6)):
    assert all(u in H for u in core)
    cs=[reads(u) for u in core]
    ix=sorted({i for c in cs for i,j in c})
    assert len(ix)==k
    for bits in product((0,1),repeat=k):
        z=dict(zip(ix,bits))
        assert not all(any(z[i]==j for i,j in c) for c in cs)
assert [u for u in H if not any(int(witness[i])==j for i,j in reads(u))]==[1380,2452,2658,2856,3546]
hist=[0]*6
for p,allowed in [(p,[r]) for p,r in common]+[(p,[a,b]) for p,a,b in options]:
    marked={q%p for q in Q}
    for r in range(p):
        if r not in marked and r not in allowed:
            hist[sum(any(u%p==r for u in core) for core in cores)]+=1
assert hist==[18619,1313,31,0,0,0]
```

The obstruction is to recombining these specific banks. It does not change the unrestricted cap bracket or certify a prime realization.
