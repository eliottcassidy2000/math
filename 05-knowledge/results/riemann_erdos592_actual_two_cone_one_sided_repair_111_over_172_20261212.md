# Darby two-cone repair at 111/172 by one-sided thinning

2026-12-12. We improve the [109/172 Wasserstein repair](https://github.com/eliottcassidy2000/math/blob/543c0acc21c8d4165e3ce3a611a412dc34b16b83/05-knowledge/results/littlewood_erdos592_role_swap_star_wasserstein_repair_109_over_172_20261212.md) for the [actual induced two-cone Darby union](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md). Instead of insisting both proposals retain each overlap edge with probability 28/43 on their own, spend a small amount of the allowed loss directly on those edges.

**Result.** For every size of the named shared star, there is a triangle-free random subgraph of that union retaining every edge with probability at least **111/172 ≈ 64.53%**. This is not a bound for all of Darby. The number is also optimal in the limiting *frozen ordinary kernels, patch-proposal-and-intersection* model below, not asserted optimal for a finite union under unrestricted choices.

## Construction on the actual sink-fan chart

Write e=28/43=112/172 and m=15/43=60/172. Keep the outer cone canonical. The shared omissions have de Finetti rate a with law
```
a       0    1/4   1/3   1/2   2/3   3/4   1
172 μ   60   16    36    12    24    8     16
```
Couple the inner omission rate b to it by raising a from 0 to 1/3 on mass 3/172, leaving it unchanged otherwise. Thus b≥a and E b=m+1/172. For each shared edge, use a common independent uniform variable to make the omissions at rates a and b; the inner retained edges are a subset of the outer retained edges. Complete the two patches conditional on their rate and their own shared word. Intersect their retained shared edges and keep the rest unchanged. Shared retention is 111/172.

The inner actual chart has the shared spokes (i,s) for all i<s, with s its penultimate label. On the ordinary labels other than s, keep canonical three/four-tag kernels. Assign the K=4 regime's required mass 64/172 to the levels b=0 or 1/4: those have 57+16 available units. In the ordinary predecessor link (j,i)→(i,s), allow a shared spoke omission conditional on i's tag, filling smallest tags first. The available chance given that shared omission is the complement of ordinary incoming omission probability; its levels are again {1/K,…,1}. The maximizing polygon G_K thus agrees with the [pinned-row polygon](https://github.com/eliottcassidy2000/math/commit/1b03dbf662bc8ddc1543ffaeffca196c2c329315), even though the fan is a sink. Our regime allocation ensures G_K(b)=G₃(b) at every chosen atom. Since G₃(1/3)−G₃(0)=1/3, the move raises the mixed-link retention from 55/86 to 55/86+1/172=111/172.

There is one **nonshared** special spoke (s,s+1). It cannot be ignored. Omit it on all b=0 seeds (57/172) and on a further 3/172 of b=1/4 seeds, using a separate coin conditional on the seed. Its retention is e. Each link (i,s)→(s,s+1) can be kept whenever either special spoke is omitted, with probability m+E b−E[b·1_(omit outgoing spoke)]=481/688, above the target 444/688. No links leave a base vertex ending at the final label. All remaining inner links and spokes are ordinary, with retention e. In Euclid's induced union every triangle is in one patch. Each patch forbids retaining all three edges of a triangle, and deleting any disputed shared edge cannot create one. Extra edges outside the named union are not assigned any retention by this construction.

## Optimality in the specified limiting model

Freeze both ordinary cones at their canonical laws (thus freezing the outer overlap-rate law), but allow any special inner row and any coupling of the proposal bits. For an infinite star the average fraction of edges lost from the outer proposal during intersection is at least U=E(b−a)₊: pointwise, a set of omissions of density b has at least (b−a)₊ omissions not already present in a set of density a. Conditional laws of large numbers give the empirical rates; the statement does not require arranging the conditional couplings monotonically. With uniform coverage r for the repaired law this forces r≤e−U. Closure of the desired upper bound under limits also follows by applying the same inequality to empirical rates and taking expectations.

In the inner patch, every predecessor mixed link has proposal retention at most m+E G₃(b). Restoring edges by deletion is impossible. Since G₄≤G₃ on all rates and G₃ is nondecreasing and 1-Lipschitz, m+E G₃(b)≤55/86+U, even if the regimes vary with rate and are correlated across patches. Therefore r≤min(e−U,55/86+U)≤111/172. The construction attains equality, including the extra final spoke on the actual finite host, and does not require the shared mean to stay at m. This upper argument concerns the limiting model only: a finite star can be coupled more cheaply, and an unrestricted repair need not freeze both interiors.

## Receipt

The replay checks every marginal class, including the terminal links; the old mean-preserving assumption fails the explicit mean check. It uses only integer arithmetic. Run with Node; successful completion has no output.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const J=[0,3,4,6,8,9,12],a=[60,16,36,12,24,8,16],b=[57,16,39,12,24,8,16];
const sm=(v,f)=>v.reduce((p,w,i)=>p+w*f(J[i],i),0);
const g=(k,p)=>Array.from({length:k},(_,j)=>Math.max(0,Math.min(12/k,p-j*12/k))*(12-j*12/k)).reduce((r,u)=>r+u,0);
ok(sm(a,()=>1)===172&&sm(b,()=>1)===172,"mass");
ok(sm(a,p=>p)===720&&sm(b,p=>p)===732,"the mean must change");
ok(b[0]+b[1]>=64&&J.every(p=>g(3,p)>=g(4,p)),"regime assignment");
ok(sm(a,p=>g(3,p))===7200&&sm(b,p=>g(3,p))===7344,"preceding links");
ok(60*144+7344===111*144,"incoming retention");
ok(172*12-sm(b,p=>p)===111*12,"shared retention");
ok((60+61)*4-3===481&&481>111*4,"trailing links");
ok(a[0]-b[0]===3&&b[2]-a[2]===3,"one-sided transport");
```
