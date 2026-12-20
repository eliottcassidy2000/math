# Exact adaptive probability-query capacities for quintic palettes

[The quintic one-query formula](https://github.com/eliottcassidy2000/math/commit/9b46569a9c536c39ffdc0032663791ec98ba3305) counts zero, one or two exceptional classes whose partition codes repeat every part five times. Extending the [quartic adaptive budget](https://github.com/eliottcassidy2000/math/blob/cdf8632ec5bab81f2dd58969c369507b9bdc102c/research/cauchy-quartic-palette-full-probability-adaptive-budget.md) requires tracking whether a branch has zero, one, or two exceptional candidates; two exceptional candidates may *share* an early response. For p=11, the sharp generator caps with one through six adaptive queries are **1030, 230, 110, 80, 60, 50**. The model reads an exact probability, not a finite sample estimate.

## The capacity update

Let s=(p²+1−f)/5 be the number of ordinary classes, and f the number of exceptional classes, as in [the quintic census](https://github.com/eliottcassidy2000/math/commit/6d42126b873ca37d06a776cfda8f922e79f9e2f1f64). For t remaining queries, define C_t(e), e=0,1,2 as needed, to be the maximum number of ordinary candidates identifiable together with exactly e exceptional candidates. Restrict capacities to s. At t=0 the entries are 1,0,infeasible. With g named generators the partition weight budget per query is B=floor(g/10).

For each distribution of the e exceptional candidates among actual physical partition codes, group candidates sharing a code. A group of multiplicity k with physical weight a costs k a and modifies the encoded response of weight 5a. A group at the empty code changes the baseline child's capacity to C_(t−1)(k); otherwise the baseline holds C_(t−1)(0) ordinary candidates free. For each nonzero response partition of weight w there are normally C_(t−1)(0) slots of cost w. An exceptional group in that response replaces its slot capacity by C_(t−1)(k). If a child cannot resolve its exceptional group even with no ordinary candidates, reject this allocation. Use the remaining budget to buy the cheapest ordinary slots and maximize the total over allocations. This is exact by induction: the children are independent decision problems, and the same response/channel can hold no more candidates than its capacity. Conversely, companion blocks realize the allocated partitions and the child trees realize their capacities.

When e=2, there are just two kinds of allocations: both candidates at one code (possibly empty), or two distinct codes (at most one empty). Only their weights matter, apart from checking that two different partitions exist when the weights tie. The total cost and all modifications depend on those weights, not on the names of the partitions. The supply of distinct irreducibles is not a hidden bound: one may cap B at the one-query optimum. For p>=31 this is at most (s+2)·ceil(2 sqrt(s+2)) < p(p²−1)/5, since partitions with at most two parts already give the stated weight cutoff. For odd primes below 31 the one-query partition formula gives the same supply inequality by direct evaluation. Thus every used partition length is below the least polynomial supply per class.

The following exact integer recurrence gives the p=11 answer (s=24, f=2). A query cap is first feasible when the corresponding depth's C_t(2) reaches 24. The script preserves the infeasible bin instead of treating it as a zero-capacity ordinary bin.
```js
function quintic(M,E,B){
 const part=Array(B+1).fill(0n);part[0]=1n;for(let i=1;i<=B;i++)for(let j=i;j<=B;j++)part[j]+=part[j-i];
 let C=[1,0,-1],ans=[];
 for(let t=1;t<=M+E&&C[E]<M;t++){
  const D=[-1,-1,-1];
  function test(groups,e){let budget=B,zero=C[0],adj=Array(B+1).fill(0);
   for(const [a,m] of groups){budget-=a*m;if(budget<0||C[m]<0)return;if(a===0)zero=C[m];else if(5*a<=B)adj[5*a]+=C[m]-C[0];}
   let v=zero;for(let w=1;w<=budget&&v<M;w++){let k=part[w]*BigInt(C[0])+BigInt(adj[w]);let q=Math.min(k>BigInt(M)?M:Number(k),Math.floor(budget/w),M-v);v+=q;budget-=w*q;}
   D[e]=Math.max(D[e],Math.min(v,M));
  }
  test([],0);
  if(E>0)for(let a=0;a<=B;a++)test([[a,1]],1);
  if(E>1)for(let a=0;a<=B;a++){
    if(2*a<=B)test([[a,2]],2);
    for(let b=a;b+a<=B;b++)if(a!==b||part[a]>=2n)test([[a,1],[b,1]],2);
  }
  C=D;ans.push([t,...C.slice(0,E+1)]);
 }
 return ans;
}
for(let t=1;t<=6;t++){
 let b=1;while(quintic(24,2,b).at(-1)[0]>t)b++;
 console.log([t,10*b]);
}
```

## Fixed number of queries, growing prime

With no exceptions, this is the same partition-slot capacity recurrence used in [the fixed-query quartic asymptotic](https://github.com/eliottcassidy2000/math/blob/cdf8632ec5bab81f2dd58969c369507b9bdc102c/research/cauchy-quartic-palette-full-probability-adaptive-budget.md). For fixed t≥2, its uncapped capacity at weight B is asymptotic to (π²/6)B/(log iterated t times of B)^2. The exceptions cannot improve ordinary capacity, and can always be settled at the *last* query without changing the leading term. One way to see the latter: at the first query give each still-exceptional candidate a distinct fixed small code (say weights one and two), assign only ordinary slots outside those exceptional outcomes, and use the remaining t−1 ordinary-only capacities there. Removing those two positive outcomes does not affect the leading slot purchase at fixed t≥2, because the sacrificed capacity is O(C_(t−1)(0)), which is lower order relative to the new purchase. The weight surcharge is bounded. Inverting at s∼p²/5 yields the sharp generator cap

    (12/π²) p² (log iterated t times of p)²,     fixed t≥2.

At t=1 the same coefficient 12/π² multiplies p²(log p)², from the closed one-query formula; the reason the leading coefficient agrees is log s∼2 log p. These asymptotics use the [Hardy–Ramanujan partition count](https://ramanujan.sirinudi.org/Volumes/published/ram36.html) and say nothing about query budgets growing with p.

Archive lenses: [the 13-wheel joint shadow](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) makes a named exceptional slice change only one capacity; [Toda's Jordan seam](https://github.com/eliottcassidy2000/math/commit/b12a84fc2d29d06a776cfda8f922e79f9e2f1f64) keeps the whole rank profile; [Chan–Pak's short-cycle fibers](https://github.com/eliottcassidy2000/math/commit/d04e2df7303383763f10870c42d265967b770203) distinguish a retained label from the interface carrying it. These are finite palette tests, not prime adjacency.
