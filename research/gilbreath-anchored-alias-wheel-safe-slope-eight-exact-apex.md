# The post-23 jump can be 14, with an exact affine second apex

The [six-unit first departure](https://github.com/eliottcassidy2000/math/blob/ec27694ced4bea999e0f82ba6e2860cdfafaa63d/research/ramanujan_gilbreath_anchored_alias_first_skipped_gap_six.md) keeps the true primes through 13, then uses 19,23 and a large gap C+6 to make the late edit's first differences retain sign. That sign requirement is not necessary for the four-moment edit. Set C=8, the smallest positive even slope for this wheel-safe quadratic family. The jump after 23 becomes **14** instead of 92,414. The tail grows by eight per gap thereafter except in the four-moment edit. For A a multiple of lcm(2,M,1155), A>192, and dyadic depth n≥32 with n>A/2+33/4, the apices are **1 and A−135**. In particular A=9,240 gives **1 and 9,105** at depth 8,192 and every larger dyadic depth.

## The wheel and the moment edit

The tape begins (1,2,2,4,2,6,4,14,22,30,…), giving labels after 23 of 4j²+10j+23. It avoids zero mod 3,5,7,11. A slope 2 hits zero mod 11 at j=7, slope 4 hits zero mod 3 at j=1, and slope 6 hits zero mod 5 at j=1; these are the only smaller positive even slopes. Add A(1,−4,6,−4,1) on the final five gap positions. This preserves moments 0 through 3 and the pointwise gap residues mod M. The first negative edit, at n−3, stays positive exactly when 8n−66>4A, and the later negative edit is less restrictive.

**The synthetic suffix starting at 19 is itself admissible at every prime**, even after editing. It is odd and a unit on the named wheel. At any other odd prime p≥13, the quadratic tail has at most (p+1)/2 residues. The extra label 19 adds at most one residue; the moment edit changes at most four cumulative labels, since its total gap sum is zero. These five exceptions cannot fill the at least (p−1)/2 missing classes. This is suffix admissibility, not a claim about the full anchored tuple at small primes. In particular it is stronger than a constant-gap tail which eventually fills all residues at primes outside its modulus, but it does not bound the maximum gap independently of depth.

## Keep two short phase registers and join them exactly

Track the benchmarks from row two, counting the gap tape as row zero. The first seven cells of row two are (1,2,0,2,2,8,2); the unedited interior is zero. Updating this fixed left strip, with zero to its right, enters period 8 after four steps. On the edited right, read the final five cells of row two **in reverse order**. They are (5A−16,16,5A+16,4A−16,A). This uses the true absolute first differences: two sign changes at small C are why the old signed linear comparison cannot be plugged in.

In this right-moving frame the rule is still coordinatewise absolute difference with zero beyond the five-cell strip. The affine coefficient register enters an 8-cycle after seven steps. Every sign decision needed for the cycle holds for A>192. The two finite strips are independent until row n−11, when the length is 12 and they first abut. At this row the elapsed time since row two is n−13≡3 mod 8, so the strip states join as
```
(1,2,0,2,0,2,2 | A,A−16,32,48,128).
```
Eleven remaining folds give A−135, symbolically for A>192. For the baseline the right strip is zero, so the cooled left boundary keeps apex 1. This proves the dyadic statement without assuming a large ramp or estimating a comparison error. The replay below includes a full quadratic-time literal check at n=8192 and a two-strip replay at n=65536.

## Archive routes

[Rule 90 cooling](https://github.com/eliottcassidy2000/math/blob/0ff511455718070268ae04dabb96451a784c85cf/research/gilbreath-cooled-prefix-dyadic-period-and-rule90-time.md) supplies the finite-strip phase viewpoint. The [named seam dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/334667a4129076e198ceaa2043a9a281e0f4e5f0/abstract-concepts/finite-transfer-cost-separability-and-seam-matching.md) says not to pair independent endings without their phase. The [fixed-wheel constant-gap construction](https://github.com/eliottcassidy2000/math/blob/6b39d917f063d69464baaec47ed8ba91afca1645/research/gilbreath_fixed_wheel_anchored_moment_alias_bounded_all_gaps_20261215.md) illustrates the tradeoff between global gap size and missing residues. Here the quadratic shape retains missing residue classes across all primes in the synthetic suffix. The proof still skips 17 and does not supply actual consecutiveness after 13.

```js
const wheel=[3,5,7,11];
const safe=C=>wheel.every(p=>Array.from({length:p},(_,j)=>j).every(j=>(23+6*j+C*j*(j+1)/2)%p));
if(!safe(8)||[2,4,6].some(safe))throw Error("minimum slope");
const assert=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const abs=([a,b])=>a<0||!a&&b<0?[-a,-b]:[a,b];
let cutoff=0;
const step=(x,y)=>{
 const a=x[0]-y[0],b=x[1]-y[1];
 if(a)cutoff=Math.max(cutoff,Math.floor(Math.abs(b/a)));
 return abs([a,b]);
};
const seq=(x,n,fn)=>{const rows=[x];for(let i=0;i<n;i++)rows.push(fn(rows.at(-1)));return rows;};
const lp=seq([1,2,0,2,2,8,2],12,x=>x.map((v,i)=>Math.abs(v-(x[i+1]??0))));
assert(lp[4],lp[12]); assert(lp[11],[1,2,0,2,0,2,2]);
const rp=seq([[5,-16],[0,16],[5,16],[4,-16],[1,0]],15,x=>x.map((v,i)=>step(v,x[i+1]??[0,0])));
assert(rp[7],rp[15]); assert(rp[11],[[0,128],[0,48],[0,32],[1,-16],[1,0]]);
let seam=[...lp[11].map(v=>[0,v]),...rp[11].slice().reverse()];
while(seam.length>1)seam=seam.slice(1).map((v,i)=>step(v,seam[i]));
assert(seam,[[1,-135]]);assert(cutoff,192);
function replay(n,A,full=false){
 const b=[1,2,2,4,2,6,4],e=[1,-4,6,-4,1],ret=[];
 for(const mode of [0,1]){
  let x=Array.from({length:n+1},(_,i)=>(i<b.length?b[i]:8*(i-6)+6)+(mode&&i>=n-4?A*e[i-(n-4)]:0));
  let residues=wheel.map(p=>2%p);
  for(let i=0;i<x.length;i++){
   if(x[i]<=0)throw Error("nonpositive gap");
   residues=residues.map((u,k)=>(u+x[i])%wheel[k]);
   if(i>=4&&residues.some(u=>!u))throw Error("wheel");
  }
  for(let L=n+1;L>1;L--){
   const f=i=>x[i]=Math.abs(x[i+1]-x[i]);
   if(full||L>=n){for(let i=0;i<L-1;i++)f(i);}
   else {
    const a=Math.min(7,L-1);
    for(let i=0;i<a;i++)f(i);
    for(let i=Math.max(a,L-6);i<L-1;i++)f(i);
   }
  }
  ret.push(x[0]);
 }
 return ret;
}
assert(replay(8192,9240,true),[1,9105]);
assert(replay(65536,9240),[1,9105]);
assert(replay(65536,55440),[1,55305]);

```
