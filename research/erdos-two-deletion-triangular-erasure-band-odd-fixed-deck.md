# Two-deletion tournament decks: triangular erasure band and odd-cycle fixed improvement

Dec. 22, 2026. Extends [the exact live-cover reduction and compact census](https://github.com/eliottcassidy2000/math/blob/c2b51934cd61fd608d3427ae7ab6e5d6782e841a/research/erdos-arbitrary-support-noisy-tuple-online-cover-tournament-two-deletion.md) and [Littlewood's all-size matching boundary](https://github.com/eliottcassidy2000/math/blob/e54772c327c12837b5941def3aa1d9311c6774f8/research/littlewood-two-vertex-deletion-matching-boundary-all-size-fault-law.md). Corrects the latter's fixed-bank upper endpoint by one: an odd triangle plus matching has one more edge than a path plus matching at odd n.

## Model

Each named read deletes a pair of vertices of the labeled n-vertex tournament and returns all arcs on the other n-2 vertices. A set F of successful names is a simple graph; arc uv misses exactly d_F(u)+d_F(v)-1[uv∈F] reads. Every register has binom(n-2,2) physical readers. Let t≥1 be silent erroneous *whole tuples*, e announced erasures, with 2t+e+1 ≤ binom(n-2,2). Let k=t+3 and assume n≥2k. Write s=n-2(k-1)≥2, the number of free vertices immediately before a final matching edge.

## Exact multiple-erasure boundary

The pure live (t+1)-cover successful-read budget C is

    C = k       if e < binom(s,2),
    C = k+1     if binom(s,2) ≤ e < binom(s+1,2).

Consequently exact adaptive recovery attempts are e+t+C by the [general reduction](https://github.com/eliottcassidy2000/math/blob/c2b51934cd61fd608d3427ae7ab6e5d6782e841a/research/erdos-arbitrary-support-noisy-tuple-online-cover-tournament-two-deletion.md). For e above this band the theorem makes no assertion.

Proof. Each (t+1)-cover requires at least k successes, since the endpoints of two distinct deletion names define an arc absent in both. With exactly k≥4 successes the maximum two-star union must be ≤2, forcing a matching: a degree-two vertex with any positive-degree vertex outside its two neighbors violates it, and all graphs confined to those three vertices have at most three edges. A matching suffices. Greedily query pairs among unused vertices, retaining successes and ignoring known failures. With e<binom(s,2), a surviving edge always remains through the kth step. Conversely if e≥binom(s,2), let the first k−1 successes through; if they are not a matching then k successes cannot suffice. Otherwise erase any attempted pair of the s remaining free vertices. This destroys every completion to a k-matching, so C≥k+1.

For the second band, at earlier matching steps there are at least s+2 free vertices, whose pairs number >e. Thus the greedy algorithm either completes k or obtains k−1 disjoint edges with every one of the binom(s,2) remaining free pairs erased. There are at most s−1 erasures elsewhere (including earlier failed cross pairs). Choose a successful cross edge xa between free x and matched a: there are 2(k−1)s candidate names and at most s−1 can be erased. If ab is the original selected edge incident to a, next query b y for any free y, including y=x. There are s such names; none can already have succeeded, and at most s−1 can be erased. Thus some succeeds. If x=y the repair is a triangle; otherwise it is a length-three path. Every other component is a disjoint edge. All degree-two vertices are pairwise adjacent and all other vertices have degree at most one. The union of any two stars has size at most three. The k+1 successes therefore cover every arc at least k−2=t+1 times. All erasures are within the one global budget. QED.

Examples: for n=8,t=1 (s=2), both e=1 and e=2 need five successes (total 7,8 respectively). For n=9,t=1 (s=3), e=0,1,2 need four successes and e=3,4,5 need five. For n=10,t=1 (s=4), e=0,...,5 need four and e=6,...,9 need five. The transition costs one successful read throughout a whole triangular-width erasure band.

## Exact corrected fixed-bank sector

Let p=2t+e+1 be the necessary fixed coverage multiplicity. For p≥1 and n≥p+4, the minimum number of fixed named reads is

    p+2  if n≥2p+4;
    p+3  if n=2p+3;
    p+4  if p+4≤n≤2p+2.

Proof. At p+2 the deletion graph must be a matching, as above (the same conclusion at three edges follows immediately from the two-star bound). At p+3, with two-star bound three, a degree-three vertex would force all other positive-degree vertices to be its degree-one neighbors, giving just three edges, impossible. Hence degrees ≤2; all degree-two vertices must be adjacent in pairs. The only possibilities besides isolated edges are one triangle, one 3-edge path, or one 2-edge path. A triangle plus matching packs the most edges per vertex: q=p+3 edges occupy at least 2q−3=2p+3 vertices, attained by one triangle and q−3 disjoint edges. If n<2p+3 this is impossible. A cycle of p+4 vertices has every two-star union at most four, providing p-fold coverage in the remaining range. No unmarked graph reconstruction assumption is used.

In particular for e=1,t=1 the first bank of seven (not eight) fixed names is n=11: take 01,12,20 and disjoint pairs 34,56,78,9(10). Every arc is absent at most three times so at least four readers remain before erasures, which is the exact fixed requirement. The previous assertion that at most floor(n/2)+1 edges were possible with two-star bound three omitted the triangle at odd n. Correct single-erasure fixed costs: 2t+6 through n=4t+6, 2t+5 at n=4t+7, and 2t+4 from n=4t+8. Adaptive values in Littlewood's one-erasure theorem are unchanged.

## Exact strategy replay

Below checks all <=2-fault sets at n=8,t=1 (435 replay calls including duplicate sets), plus 3,000 deterministic sampled upper-band boundary deletion sets at t=1,...,5 and s=2,...,7. Every successful outcome covers all arc registers; the argument above proves worst-case optimality without sampling assumptions.

```js
function strategy(n,t,D){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let S=[],tried=new Set(),unused=new Set(Array.from({length:n},(_,i)=>i)),k=t+3;
 function query(i){if(tried.has(i))throw Error("repeat");tried.add(i);if(D.has(i))return false;S.push(i);return true}
 while(S.length<k){let j=E.findIndex(([a,b],i)=>unused.has(a)&&unused.has(b)&&!tried.has(i));
 if(j<0)break;if(query(j)){unused.delete(E[j][0]);unused.delete(E[j][1])}}
 if(S.length<k){if(S.length!==k-1)throw Error("early block");
 let i=E.findIndex(([a,b],i)=>unused.has(a)!==unused.has(b)&&!tried.has(i));
 while(i>=0&&!query(i))i=E.findIndex(([a,b],i)=>unused.has(a)!==unused.has(b)&&!tried.has(i));
 if(i<0)throw Error("no cross");let [x,a]=E[i];if(!unused.has(x))[x,a]=[a,x];
 let j=S.slice(0,-1).find(j=>E[j].includes(a));let b=E[j].find(y=>y!==a);
 let z=E.findIndex(([u,v],i)=>((u===b&&unused.has(v))||(v===b&&unused.has(u)))&&!tried.has(i));
 while(z>=0&&!query(z))z=E.findIndex(([u,v],i)=>((u===b&&unused.has(v))||(v===b&&unused.has(u)))&&!tried.has(i));
 if(z<0)throw Error("no second cross");
 }
 let min=Math.min(...E.map(([a,b])=>S.filter(i=>!E[i].includes(a)&&!E[i].includes(b)).length));
 if(min<t+1||S.length>k+1||tried.size>S.length+D.size)throw Error("cover");
 return S.length;
}
let count=0;let mx=0;for(let i=-1;i<28;i++)for(let j=i+1;j<=28;j++){let D=new Set([i,j].filter(k=>k>=0&&k<28));mx=Math.max(mx,strategy(8,1,D));count++}
let seed=1341;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let checked=0;for(let t=1;t<=5;t++)for(let s=2;s<=7;s++){let n=2*(t+3)+s-2, e=s*(s+1)/2-1, m=n*(n-1)/2;
 for(let z=0;z<100;z++){let D=new Set();while(D.size<e)D.add(rand(m));strategy(n,t,D);checked++}}
console.log({count,mx,checked});
```

## Three fresh archive connections

- [March S11b degree-four OCF path components](https://github.com/eliottcassidy2000/math/commit/f6d2d50b056ac823df0c5f33cdb836cd38cba152) separates path and disjoint-pair support types. Our exact two-star cap likewise classifies the allowed support by literal path/triangle and matching, not merely edge count.
- [March S205 merged metagraph tiling perfect matching](https://github.com/eliottcassidy2000/math/commit/6cd1da2032bbfcca130f8b567b6e5c742df8c0e3) separates ordinary class partition and perfect matching of marked tilings. Here a geometric matching of deletion names is the exact minimal-read structure, but a triangle repairs the broken terminal matching.
- [April S27 perpendicular coordinate/vertex-star analysis](https://github.com/eliottcassidy2000/math/commit/55baaba879634d9e5a2219c8d18ecb0edce7693f) warns that global weight misses the contribution localized to endpoints. The two-star union captures exactly the joint missing tuple count, including the adjacent-pair correction.

This is a complete result for the stated triangular erasure band and fixed-size regime. Larger e, n<p+4, unlabeled decks and actual prime-gap seed constraints remain distinct questions.
