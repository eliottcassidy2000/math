# Uniform circular incidence: exact live-erasure surcharge

Extends Euler's [shared line/circle erasure theorem](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/euler-a000568-shared-erasure-line-circle.md) and Heraclitus's [disjoint variable-width rails](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/heraclitus-jordan-disjoint-incidence-rails-global-erasure-slack-budget.md).

Let n>w>=2 named demands lie on a cyclic clock; every one of the n length-w consecutive windows is a single distinct physical query. A query returns its named registers or an announced erasure, and cannot be attempted twice. Assume the baseline/single-register alternatives of the cited observer model, so recovery requires covering every register on the baseline. Define m=ceil(n/w), s=mw-n. For 0<=e<w:

* The worst minimum cover after any e deletions is exactly m.
* The worst-case adaptive attempt budget is exactly **m+e+1[e>s]**.

Thus the circle penalty is activated precisely when the erasure budget exceeds the unused slots of a minimum cover, even though the static minimum never changes. This is a synthetic cyclic incidence model, not an assertion that all its windows occur as native Jordan/tournament reads.

## Offline: expand a seam, then contract

Pick a nonerased starting site a. Insert s extra sites immediately before a, making a cycle of length mw. None of the inserted sites is forbidden. This expanded cycle has w disjoint perfect tilings of m windows each (their start sets are the w residue classes modulo w). At most e<w of the start sets meet a forbidden site, so at least one avoids all deletions.

Contract the inserted sites to a. The projected start set consists of m distinct allowed sites: any collapsed block has s+1<=w sites and no two selected starts can lie in it. Every cyclic distance between consecutive starts can only decrease, from w to at most w. Consequently the projected width-w windows cover the original clock. The cardinality lower bound is m.

## Online upper bound

If e>s, Euler's general circle upper bound now gives m+e+1.

For e<=s, obtain a first successful window, at start a, by trying fresh starts until one succeeds. Unroll [a,a+n). If the most recent successful start is b and b+w<a+n, try start b+w, then retreat one at a time on failure (skip already known failed names), until success at c. Since e<w, c>b. Every candidate skipped in this retreat is a known erasure; the next retreat cannot charge those names again. Indeed the next desired start is c+w, and if its successful candidate were <=b+w, all w names c+1,...,c+w would be erased: c+1,...,b+w are already erased, and the rest would have had to fail. This contradicts e<w. All queried starts before completion are <a+n, so distinct unrolled starts are distinct physical reads.

The total overlap loss across all successful advances is at most e, including any initially failed starts that are later skipped. After m successful windows the covered contiguous length is at least mw-e>=n. At most e failed attempts were used. For e=0 this is just the ordinary minimum cover.

## Online lower bound

Every baseline needs at least m successes. The adversary may spend all e erasures after m-1 successes, forcing m+e attempts.

When e>s, let the first query succeed at a. Any size-m cyclic cover containing a must have its next start clockwise among a+w-s,...,a+w: its m cyclic gaps are positive and at most w, and the sum of their deficits from w is exactly s. Erase every queried name in that s+1-element set until m successes are reached. No cover of size m containing a can now have been acquired. At the threshold of m successes, spend any remaining erasure budget on the next attempts. At least one further success is required, giving m+e+1 attempts. If the threshold never arrives the strategy has not recovered. This proves optimality even against data-dependent choices along the baseline.

## Exact minimax replay

The following checks all n from w+1 through min(13,3w), 2<=w<=6, and all e<w, using the complete fresh-name state rather than just the observed registers.

```js
for(let w=2;w<=6;w++)for(let n=w+1;n<=Math.min(13,3*w);n++){
 const full=(1<<n)-1;
 const masks=Array.from({length:n},(_,i)=>Array.from({length:w},(_,j)=>1<<((i+j)%n)).reduce((a,b)=>a|b,0));
 for(let e=0;e<w;e++){
  const memo=new Map();
  function f(c,a,e){
   if(c===full)return 0;
   const key=c+":"+a+":"+e;
   if(memo.has(key))return memo.get(key);
   let best=99;
   for(let i=0;i<n;i++)if((a>>i&1)&&(masks[i]&~c)){
    let r=f(c|masks[i],a^(1<<i),e);
    if(e)r=Math.max(r,f(c,a^(1<<i),e-1));
    best=Math.min(best,1+r);
   }
   memo.set(key,best);return best;
  }
  const m=Math.ceil(n/w),s=m*w-n;
  if(f(0,full,e)!==m+e+Number(e>s))throw Error([n,w,e]);
 }
}
```

## Three archive routes

- [Nonunit frieze cross-lattice collisions](https://github.com/eliottcassidy2000/math/commit/869f2eb84f7be4291644a0b4a6bf7bbdbdd78978): the visible class multiplies by a primitive-line lift factor when the physical lattice is forgotten. Likewise an unmarked static phase may change after erasure; holding the first physical window fixed restricts the completion to a smaller phase fiber. Not an identification of lattice and circular intervals.
- [Critical Riesel maximum-double-coverage placements](https://github.com/eliottcassidy2000/math/commit/183b23714f81386b0d1f1ea140ccd0c039c18823): ordinary coverage and maximum double coverage choose different dyadic placements. Here static cover robustness and live repair likewise differ despite the same set of windows; the activation size s+1 is explicitly priced.
- [Nearby Pell grid correlation dimension](https://github.com/eliottcassidy2000/math/commit/9e6494759a1b26187788473cae4ccef2da8eac03): retaining a menu of phases/grids permits a guarantee inaccessible to a fixed grid. The expanded-clock proof replaces the density argument with a disjoint menu of w exact phases and a direct forbidden-site count. No analytic Pell estimate is assumed.
