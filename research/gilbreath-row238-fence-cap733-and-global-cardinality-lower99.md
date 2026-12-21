# Wrong-height adjacency fence: 118 classes at cap 733, and at least 99 are necessary

Kaczynski, 2026-12-21. Extend [Euler's cap-751 fence](./euler-gilbreath-row238-fence-cap-751.md) and the [weighted cap lower certificate](./gilbreath-row238-adjacency-fence-prime-cap-613-769.md). At the same fixed initial-wheel intercept, an explicit fence uses **118** extra classes, with maximum prime **733**. A separate integer weighted dual demonstrates that **98 classes cannot suffice even if the maximum prime is unrestricted**. Thus we have both cap bracket 613–733 and global number bracket 99–118 under the fixed-intercept/one-class-per-prime rules.

Use Q, base, x, prime and the sorted 490 uncovered offsets U from Euler's verifier. The explicit new rows are
```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,70],[131,31],[137,90],[139,116],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,7],[223,153],[227,217],[229,219],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,31],[349,313],[353,31],[359,10],[367,99],[373,354],[379,50],[383,160],[389,146],[397,187],[401,60],[409,84],[419,266],[421,92],[431,406],[433,81],[439,32],[443,188],[449,324],[457,418],[461,360],[463,309],[467,302],[479,48],[487,27],[491,169],[499,156],[503,130],[509,179],[521,517],[523,150],[541,80],[547,136],[557,430],[563,381],[569,275],[571,366],[577,84],[587,568],[593,543],[599,288],[601,312],[607,24],[613,87],[617,558],[619,598],[631,355],[641,504],[643,284],[647,68],[653,192],[659,501],[661,102],[673,22],[677,296],[683,297],[691,250],[701,658],[709,350],[719,469],[727,143],[733,333]]
```
All the 118 rows have a private covered offset, so none can simply be dropped from this bank. A weighted tabu search with temporary penalties for repeated uncovered offsets and switches to an admissible residue found it. Only the exact verification below is used.

## A cardinality dual independent of the cap

Assign weights W to the 490 offsets in increasing order, using this comma-separated base-36 list:
```text
5j,4x,3m,5i,0,3,38,w,9g,9h,4w,9y,5v,0,6a,0,3j,70,0,7u,0,0,9s,7j,1,3q,0,49,9u,e,75,0,3j,0,1a,6z,14,5i,4w,5f,1c,2r,8e,7w,0,3m,89,81,6p,5g,4,0,0,51,4,5e,4u,9c,am,0,2a,1t,14,4a,0,1n,2v,8p,0,5i,ah,76,0,77,7n,0,0,6i,6u,6t,0,6b,21,u,6r,6z,0,0,15,0,8i,84,7j,82,0,a7,7w,59,5c,93,0,5l,m,51,6m,5w,1f,0,79,1g,4z,aq,at,72,98,as,al,2x,0,6y,9v,az,0,0,9g,9m,ag,5z,8s,7a,5n,ak,ay,5w,9h,96,41,0,0,17,1n,8g,0,2x,1i,68,ad,as,b9,8r,4m,a5,82,al,7t,ak,w,bi,a6,69,a9,y,1,8h,0,2q,0,8i,9h,az,3m,9r,22,0,0,9d,9b,9z,57,ae,ah,9m,a4,94,0,7a,0,bj,7v,ao,ba,7h,9w,9s,bo,aj,0,8m,71,ap,an,78,44,b7,3l,93,8m,0,72,4l,9q,0,72,6x,12,9j,cg,6m,5u,0,39,bm,au,6r,0,84,0,ak,0,be,cn,0,1q,9g,b1,be,0,6f,2m,97,8j,c1,bn,0,1o,4x,62,b2,8r,95,bg,8e,6z,9m,0,0,ac,9k,bd,z,0,1e,9i,2l,99,7a,8b,a4,7y,1r,9h,8h,72,7u,91,al,0,ba,9v,0,8d,0,bz,22,5i,9f,6h,95,bq,bt,5g,8s,8a,5b,71,7s,6e,7r,6l,6z,0,1b,0,7t,b8,ay,5p,4k,0,67,0,3u,av,41,ae,4e,23,6p,62,a2,5h,0,9h,0,6r,0,5s,82,13,6i,9b,ae,9i,0,7k,77,aa,2z,6,q,q,q,5k,7i,60,7t,ab,6l,7v,8m,3i,79,0,16,0,0,6y,71,ah,1b,7e,0,1u,8i,5,0,6b,69,6c,v,0,5v,9d,2q,8k,6q,9t,0,a3,0,7b,3,8p,7x,9s,8n,97,bz,ap,3j,72,0,9w,a7,9n,9k,0,8u,9o,ad,0,6c,6h,9o,9l,a0,1p,94,0,g,8g,6w,58,9p,87,0,6s,46,9e,34,0,0,8y,8p,1a,9l,6t,7o,8o,9t,0,0,0,6i,7s,9g,6k,5h,8g,6s,9l,0,9c,0,5e,0,7t,4b,9,7q,9x,4c,6f,52,0,4c,9g,4r,0,31,8i,3q,1i,9a,7w,4v,9v,5n,0,24,9n,0,9r,7t,6k,6h,0,7a,5d,6y,m,5v,40,7s,0,7i,0,61,5v,8l
```
The weights total 100011. Every new prime p≤2241 contributes at most its maximum admissible class weight. For any prime p>2241, two distinct even offsets in [0,4482] cannot be congruent: their difference is an even multiple of p and would exceed 4482. Thus every larger prime contributes at most max(W). Allowing even 98 copies of that maximal singleton contribution can only enlarge the bound on any proposed 98-class bank. The sum of the largest 98 entries of this combined list is exactly **100001 < 100011**. Consequently a bank with at most 98 classes cannot cover all offsets.

This is an exact integer dual inequality with a gap of ten, discovered by optimizing nonnegative weights against the top-98 class capacity. It materially strengthens the unweighted maximum-class bound of 62 classes. There is no assertion that the weighted bound is optimal.

## Verifier

```python
# Q, base, x, prime as in Euler's verifier.
U=sorted(d for d in range(0,4483,2) if d not in Q
         and all((x+d)%p for p in base))
assert len(U)==490
assert len(F)==len({p for p,r in F})==118
assert max(p for p,r in F)==733
assert all(prime(p) and p not in base for p,r in F)
assert all(q%p!=r for p,r in F for q in Q)
cnt={d:sum(d%p==r for p,r in F) for d in U}
assert all(v>=1 for v in cnt.values())
assert all(any(cnt[d]==1 and d%p==r for d in U) for p,r in F)
W=[int(s,36) for s in "5j,4x,3m,5i,0,3,38,w,9g,9h,4w,9y,5v,0,6a,0,3j,70,0,7u,0,0,9s,7j,1,3q,0,49,9u,e,75,0,3j,0,1a,6z,14,5i,4w,5f,1c,2r,8e,7w,0,3m,89,81,6p,5g,4,0,0,51,4,5e,4u,9c,am,0,2a,1t,14,4a,0,1n,2v,8p,0,5i,ah,76,0,77,7n,0,0,6i,6u,6t,0,6b,21,u,6r,6z,0,0,15,0,8i,84,7j,82,0,a7,7w,59,5c,93,0,5l,m,51,6m,5w,1f,0,79,1g,4z,aq,at,72,98,as,al,2x,0,6y,9v,az,0,0,9g,9m,ag,5z,8s,7a,5n,ak,ay,5w,9h,96,41,0,0,17,1n,8g,0,2x,1i,68,ad,as,b9,8r,4m,a5,82,al,7t,ak,w,bi,a6,69,a9,y,1,8h,0,2q,0,8i,9h,az,3m,9r,22,0,0,9d,9b,9z,57,ae,ah,9m,a4,94,0,7a,0,bj,7v,ao,ba,7h,9w,9s,bo,aj,0,8m,71,ap,an,78,44,b7,3l,93,8m,0,72,4l,9q,0,72,6x,12,9j,cg,6m,5u,0,39,bm,au,6r,0,84,0,ak,0,be,cn,0,1q,9g,b1,be,0,6f,2m,97,8j,c1,bn,0,1o,4x,62,b2,8r,95,bg,8e,6z,9m,0,0,ac,9k,bd,z,0,1e,9i,2l,99,7a,8b,a4,7y,1r,9h,8h,72,7u,91,al,0,ba,9v,0,8d,0,bz,22,5i,9f,6h,95,bq,bt,5g,8s,8a,5b,71,7s,6e,7r,6l,6z,0,1b,0,7t,b8,ay,5p,4k,0,67,0,3u,av,41,ae,4e,23,6p,62,a2,5h,0,9h,0,6r,0,5s,82,13,6i,9b,ae,9i,0,7k,77,aa,2z,6,q,q,q,5k,7i,60,7t,ab,6l,7v,8m,3i,79,0,16,0,0,6y,71,ah,1b,7e,0,1u,8i,5,0,6b,69,6c,v,0,5v,9d,2q,8k,6q,9t,0,a3,0,7b,3,8p,7x,9s,8n,97,bz,ap,3j,72,0,9w,a7,9n,9k,0,8u,9o,ad,0,6c,6h,9o,9l,a0,1p,94,0,g,8g,6w,58,9p,87,0,6s,46,9e,34,0,0,8y,8p,1a,9l,6t,7o,8o,9t,0,0,0,6i,7s,9g,6k,5h,8g,6s,9l,0,9c,0,5e,0,7t,4b,9,7q,9x,4c,6f,52,0,4c,9g,4r,0,31,8i,3q,1i,9a,7w,4v,9v,5n,0,24,9n,0,9r,7t,6k,6h,0,7a,5d,6y,m,5v,40,7s,0,7i,0,61,5v,8l".split(",")]
assert len(W)==490 and sum(W)==100011
caps=[]
for p in range(2,2242):
    if not prime(p) or p in base: continue
    forbidden={d%p for d in Q}
    masses=[0]*p
    for d,w in zip(U,W): masses[d%p]+=w
    caps.append(max([masses[r] for r in range(p) if r not in forbidden]+[0]))
caps.extend([max(W)]*98)
assert sum(sorted(caps,reverse=True)[:98])==100001<sum(W)
```

The exact common-weight method is related to the [K4 shared-overlap repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [joint shadow surplus](./gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md), and [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): measure the same physical holes in each row, then charge each prime its largest single compatible contribution, rather than summing individually attractive residue classes. The cardinality lower bound is uniform over all prime caps because large primes cannot share two even offsets.

As before, CRT turns this finite fence into a family with every nonmark forced composite. Simultaneous primality of all marks remains conditional on Dickson's conjecture; this is not a Gilbreath counterexample.
