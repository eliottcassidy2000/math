# Last-row defect density for two extra primes on 7#

The [complete lock classification](https://github.com/eliottcassidy2000/math/blob/9a97275dea9965ea7d1e7ec366fea1359336695a/research/gilbreath-7-wheel-two-extra-primes-complete-lock-classification.md) gives the last nonbinary depth. Counting its actual sites gives a different ordering: **q=37 gives a longer-lived but sparser defect** than its nearby q=31 and q=41 banks. The calculation counts cells in the periodic tail; retaining the sieving primes changes finitely many cells at fixed depth and hence does not change the densities.

## Exact law after the smaller prime is inserted

Use q and a larger r above the sufficient threshold in the complete classification. The periodic base is the 210q wheel; the first survivor of a depth-(L−1) witness fixes a phase on this wheel. Enumerate which one of its next L+1 sites is deleted, and retain the nonbinary outcomes. For each retained (phase, deleted index) the physical positions are distinct mod r, including the first site, by the classification's odd-multiple spacing bound. Hence there is exactly one starting residue mod 210qr for this event; it triggers nothing extra within the witness window. These cylinders are disjoint. The tail has 48(q−1)(r−1) survivors per period, so divide the count below by that denominator.

| q | Last bad fold | Cells of value 4 | Cells of value 6 |
|---:|---:|---:|---:|
|11|26|2|0|
|13|25|2|0|
|17|33|6|0|
|19|25|2|0|
|23|30|2|0|
|29|27|4|0|
|31|23|12|2|
|37|25|2|0|
|41|23|12|2|
|43|23|12|4|
|47|23|12|4|
|53|23|10|4|
|59|23|12|4|
|61|23|12|4|

In particular the exceptional q=37 leaves only **two 4s** in the entire periodic row just before lock. The two globally latest pairs (17,37) and (17,53) likewise each have **two 4s** at fold 34, per full wheel period, by direct folding rather than the one-deletion approximation.

## Large q and r: adjacent deletions only

For q≥61 and r>q the old 7# wheel suffices. At fold 23 a cell uses 24 gaps, hence 25 surviving sites. With at most two deletions, retain the first survivor and audit the next 26 old sites. A nonbinary cell must use both deletions because a single deletion locks earlier. The only eight bad rows of (old phase, deletion indices, output) are
`(23,24,25,4), (24,23,24,4), (25,22,23,6), (26,21,22,4), (43,4,5,4), (44,3,4,6), (45,2,3,4), (46,1,2,4)`.
All pairs are adjacent. Each row gives two CRT assignments, one for each ordering of q and r. The complete last bad row contains 12 cells of value 4 and 4 of value 6 per period, hence density **1/[3(q−1)(r−1)]**. Compare the [four-extra-prime density law](https://github.com/eliottcassidy2000/math/blob/e5cad90e478ed6aa273f65826822a7cf785edd4e/research/ramanujan-gilbreath-four-defect-density-law-at-fold39.md), where it is the four-way assignment, not the remaining lifetime of each pattern, that determines the leading density. This transfer counts bad windows in the [wheel model](https://arxiv.org/html/2607.04166v3#S2), not at the actual prime wall.

## Replay

```js
const result = (()=>{
function gaps(P){let g=[2];for(const p of P.slice(1)){let s=1,v=0;const h=[];for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0}}g=h;}return g;}
function apex(g,L,i,del){
 let a=[],s=0;for(let j=1;a.length<L+1;j++){s+=g[(i+j-1)%g.length];if(!del.includes(j)){a.push(s);s=0;}}
 for(let j=L;j>0;j--)for(let k=0;k<j;k++)a[k]=Math.abs(a[k]-a[k+1]);
 return a[0];
}
const b=gaps([2,3,5,7]), comps=[];
for(let i=0;i<48;i++)for(let j=1;j<=26;j++)for(let k=j+1;k<=26;k++){let a=apex(b,23,i,[j,k]);if(a>2)comps.push([i,j,k,a]);}
const qs=[11,13,17,19,23,29,31,37,41,43,47,53,59,61],T=[27,26,34,26,31,28,24,26,24,24,24,24,24,24];
const tab=qs.map((q,i)=>{
 let L=T[i]-1,g=gaps([2,3,5,7,q]), H={}, cnt=0;
 for(let s=0;s<g.length;s++)for(let d=1;d<=L+2;d++){let a=apex(g,L,s,[d]);if(a>2){cnt++;H[a]=(H[a]??0)+1;}}
 return [q,L,cnt,H];
});
function last(q,r){
 let g=gaps([2,3,5,7,q,r]); let L=0,h,is=[];
 for(;;L++){
  h={};for(let i=0;i<g.length;i++)if(g[i]>2)h[g[i]]=(h[g[i]]??0)+1;
  if(!Object.keys(h).length)break;is=h;
  g=g.map((x,j)=>Math.abs(x-g[(j+1)%g.length]));
 }
 return [q,r,L,is];
}
return {comps,tab,special:[[17,37],[17,53],[37,41],[37,53],[37,67],[71,73]].map(([q,r])=>last(q,r))};
})();
const cnt=[2,2,6,2,2,4,14,2,14,16,16,14,16,16];
if(result.tab.some((x,i)=>x[2]!==cnt[i]))throw Error("single deletion counts");
if(result.comps.length!==8||result.comps.some(([,a,b])=>b!==a+1)||result.comps.filter(x=>x[3]===6).length!==2)throw Error("double deletion");
if(JSON.stringify(result.special.slice(0,2))!==JSON.stringify([[17,37,35,{4:2}],[17,53,35,{4:2}]]))throw Error("latest folds");
```
