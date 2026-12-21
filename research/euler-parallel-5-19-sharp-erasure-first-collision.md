# The first possible 5–19 stopping-time erasure collision is at height 259

In the [5–19 erasure calculation](gauss-parallel-5-19-one-erasure-stopping-time-collision.md), keep the 5-read, 2-read and exact complete rung. The smallest upper bound on both coordinates of both colliding inputs is **259**, attained by (256,256) and (255,259). Their reads are respectively 1024, 2814, and rung 267.

**Lower bound.** Put s(x)=popcount(x). After exchanging the two candidate inputs if needed, equality of 5-reads writes them as (x,y) and (x−d,y+3d), with d≥1. Equality of 2-reads requires
```
s(x−d)−s(x)+s(y+3d)−s(y)=9d.
```
Suppose all heights are ≤258. Any digit sum is at most eight, and the digit sum of a positive height is at least one. The left side is therefore ≤14, forcing d=1. If k=v₂(x), the first difference is k−1. The second difference is at most s(3)=2 (binary addition cannot increase weight by more than the weight added). It follows that k≥8. Under the height cap this forces x=256, and the second difference must be exactly two.

Now y+3≤258. If y+3≤255, the maximum height of the new seed is ≤255, so its complete rung is at most 265: every u≤255 satisfies u+v₂(u)≤262. The old seed completes at 267, the record for 256. The only remaining possibilities are y=253,254,255. Their increments to 256,257,258 reduce digit sum rather than adding two. This exhausts all smaller heights.

At (256,256)→(255,259), the first digit sum gains seven and the second gains two. The local ruler record at 256 is 264 and no u from 257 through 259 beats it. Thus the parallel stopping times agree. A direct collision scan through 259 independently found just this first maximum height. The collision concerns a lost order read, not coupling of the independent towers.
