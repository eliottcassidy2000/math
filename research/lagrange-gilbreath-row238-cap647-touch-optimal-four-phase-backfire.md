# At cap 647, touching the most cores can backfire

[Weil's exact census](https://github.com/eliottcassidy2000/math/blob/54d7d55d14261def177ddc70d97d11ea8bbe8330/research/weil-gilbreath-row238-cap647-fifth-outside-phase-forced.md) gives exactly six four-outside-phase assignments that touch eleven of the fifteen cap-647 groups. Touching eleven is the best possible count for four outside phases. I computed the **actual** minimum number of uncovered offsets for each of those six assignments, allowing all the other primes to choose either old phase:

| Outside phases fixed | Unreadable offsets | Disjoint residual conflicts | Exact minimum uncovered |
|---|---:|---:|---:|
| (139,77), (167,114), (257,213), (331,75) | 7 | 20 | **27** |
| (167,114), (193,192), (241,99), (331,75) | 5 | 22 | **27** |
| (167,114), (241,99), (331,75), (421,192) | 5 | 20 | **25** |
| (167,114), (241,99), (257,213), (331,75) | 6 | 20 | **26** |
| (167,114), (193,192), (257,213), (331,75) | 5 | 21 | **26** |
| (167,114), (257,213), (331,75), (421,192) | 5 | 19 | **24** |

Thus even the best group-touch maximizer has **20 holes after using all four singleton guards**. Taking every unchanged prime's second phase attains every row. For comparison that same old assignment with **no** outside phase leaves 15 holes before the guards. This demonstrates a failure of the touch-count objective, not a cap-647 exclusion. Nonmaximizers of group touches are not evaluated here.

The lower bound uses the exact residual Boolean clauses after replacing (not augmenting) each named prime's menu. The listed disjoint residual cores each refute by unit propagation, no numerical optimizer or unbounded SAT search. The upper bound is evaluated on the full set of 515 holes. It is essential that the displaced old phases disappear, since touching a group and preserving coverage elsewhere are different requirements.

## Certificate and independent replay

Use `U,common,options` from [Heraclitus's two-bank table](https://github.com/eliottcassidy2000/math/blob/5dfd1a91dc80c1c047a83020823f0955c61fdd59/research/heraclitus-gilbreath-row238-cap677-five-hybrid-conflict-cores.md). Here are the six residual certificates, ordered as in the table:

```python
certs=[
{"outside":[[139,77],[167,114],[257,213],[331,75]],"dead":[192,1038,1426,2746,3796,4012,4480],"cores":[[120,2938],[1396,4188],[2896,1176],[3232,1380,4110],[1752,1786,1066],[3498,2062],[3928,2922,2026],[4260,40,2476],[2466,2688,2058],[928,676,102],[1552,2242,1776,3810,1228,1122,1486],[882,3082,3132],[3430,3846,376,4146],[568,70,1386,2658,2520,1956],[2956,3252,2478,4042,870],[4092,1092,472,1306],[2212,2460,2142,1368,3096],[172,2296,3538,948,1878,2482,2070,2856,2538],[486,3060,630,2340,4410,3916,3468,450,700,2406],[4176,1912,802,136,2248,1906,3546,2350,1338,1692,520,4438]]},
{"outside":[[167,114],[193,192],[241,99],[331,75]],"dead":[1038,1498,2746,3796,4068],"cores":[[1188,3456],[1176,3430],[4012,1396,4188],[880,1066],[120,3792],[2440,1006,2026],[2656,4228,3118],[2476,4260,40],[2058,2466,2688],[2650,3096,2808],[3546,1906,2248,136,802],[1960,58,1666,1912],[1362,70,1386,102],[676,2658,928,4480],[376,2062,1426,4146],[4092,1092,4110,1306],[1170,2346,3052,1698,3132],[2322,3600,2460,2142,1162,3070],[1888,3252,2478,2320,1486],[2070,2856,2482,4366,3018,472],[550,2956,2896,3928,418,3532,486,3060,1720,172],[2350,4176,4422,250,1380,156,3832,2166,3202,2670]]},
{"outside":[[167,114],[241,99],[331,75],[421,192]],"dead":[1038,1498,2746,3796,4068],"cores":[[4012,4480],[3430,1176],[120,3792],[2440,1006,2026],[1066,880],[2062,1426,3052,772],[2808,676,102],[1092,472,4092,1306],[4260,2476,40],[3670,4146,1080,2478],[2688,2466,2058],[2212,1368,3096,2460,2142],[3508,2488,1338,4320,1888,3298],[4110,22,3990,4350],[1362,70,1386,1380],[4288,4438,3546,718,4140],[2482,1878,948,1122,1486,2070,2856],[946,2728,2670,4422,250,2658,3402,928,1396,4188],[550,3532,486,3060,1720,172,418,3732,58,2676],[3070,4408,3360,660,3132,2346,1170,3498,882,3082]]},
{"outside":[[167,114],[241,99],[257,213],[331,75]],"dead":[192,1038,2746,3796,4012,4480],"cores":[[1066,880],[1006,3132,2026],[4188,1396],[3430,1176],[120,3792],[2938,4146],[3082,882,2440],[676,2658,2808],[2476,4260,40],[3846,3498,1650,862,2688],[928,3778,2248,1906,3546],[4092,1306,472,1092],[1878,2520,1956,2482,2676,418],[718,1768,2058,2478],[1386,1380,70,1362],[4422,3628,4218,2650,3096,4176,1368],[2356,2656,1102,102,2202,4138,450,4110],[3600,4476,3052,2062,1426,2460,2142],[1912,2670,3676,1552,1122,1486,2346,2868,2718,1888,2320],[10,2322,3760,3456,1960,58,2070,2856,486,1776,4438,2280]]},
{"outside":[[167,114],[193,192],[257,213],[331,75]],"dead":[1038,2746,3796,4012,4480],"cores":[[4228,2656,3118],[550,1792,40,1956],[3456,1188],[3498,2062,1426],[1396,4188],[120,2938],[3430,1176],[102,676,928],[2058,2466,2688],[2440,3082,882],[472,3232,1380],[1906,3546,2248,136,802],[1066,3060,4146],[1666,1912,58,1960],[3252,2478,1888,2320,1486],[1006,2026,3132],[4366,1222,3606,3208,2476,2482,2070,2856],[4408,3070,1306,4110],[3096,2650,4030,3832,3150,4042,1786],[486,4036,1446,2322,3760,2170,250,2658,1776,2868,1780,2670,4422],[2986,808,2398,1092,3568,2472,2818,1692,1338,2350,2212,2460,2142,2728,946,1200,772,3508,1926,520]]},
{"outside":[[167,114],[257,213],[331,75],[421,192]],"dead":[1038,2746,3796,4012,4480],"cores":[[928,2650,3096],[3430,1176],[1396,4188],[4260,40,2476],[2938,120],[1956,1338,1692,4350],[882,3082,2440],[3232,102,472],[676,1380,3090,4140],[2062,1426,3498],[1006,3132,2026],[4438,520,2458,3538,4042,1786,3546],[2688,2466,2058],[3252,2478,1888,3298],[4366,3018,4110,3726,2488,3508],[3060,1066,4146],[2170,3760,2322,3600,2460,2142,250,2658],[808,2986,2728,946,1200,772,2398,1092,4092],[4270,1122,1486,4138,2202,12,2482,2070,2856]]}
]
```

```python
def refutes(clauses):
    while clauses:
        if any(not c for c in clauses):
            return True
        u=next((c[0] for c in clauses if len(c)==1),None)
        if u is None:
            return False
        clauses=[tuple(t for t in c if t!=(u^1)) for c in clauses if u not in c]
    return False

def verify(C):
    fixed=dict(C['outside'])
    rows=[(p,[fixed[p]] if p in fixed else r)
          for p,*r in common+options if p<=647 or p==809]
    rigid={u for u in U if any(len(r)==1 and u%p==r[0] for p,r in rows)}
    clauses={u:tuple(2*i+j for i,(p,r) in enumerate(rows) if len(r)==2
                     for j,x in enumerate(r) if u%p==x)
             for u in U if u not in rigid}
    dead={u for u,v in clauses.items() if not v}
    assert dead==set(C['dead'])
    flat=[u for K in C['cores'] for u in K]
    assert len(flat)==len(set(flat)) and not (dead&set(flat))
    assert all(refutes([clauses[u] for u in K]) for K in C['cores'])
    lower=len(dead)+len(C['cores'])
    upper=sum(not any(u%p==r[-1] for p,r in rows) for u in U)
    assert lower==upper
    return lower
assert [verify(C) for C in certs]==[27,27,25,26,26,24]
```

The same distinction arises in the [shared-offset weight cuts](https://github.com/eliottcassidy2000/math/blob/398e49e5e02a31af18cdc40a0d0ac009f83f348c/research/lagrange-gilbreath-row238-cap601-conditional-overlap-screen.md): projected coordinates track one part of the certificate, whereas replacing a named choice also removes every dependency on its previous value. This remains a finite composite-fence result, not a claim of simultaneous primality.
