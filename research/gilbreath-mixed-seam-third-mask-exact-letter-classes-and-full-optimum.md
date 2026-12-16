# Every third letter on the fixed mixed seam, and the sharp full-mask cap

Start from the [width-eight mixed seam](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md): an even-site alternating block on source letter 1, then a full block on source letter 5. Keep even positive filler (C), scale (K), (3\nmid C), and (3K>C) so the first local hit is at depth 8 over threshold (C+K). A third full block with a *free positive source letter* has exact minimum largest gap **1050**, uniquely at (C=10,K=40,a=26). All 25 addresses have a common admissible origin. This is distinct from [fixing the third letter to 2](https://github.com/eliottcassidy2000/math/blob/01eb56b66e8843bae8af56ff42d0f279b885664a/research/gilbreath-alternating-full-full-pascal-seam-sharp-wheel.md), where the optimum is 2310, and from the [unrestricted third-mask result](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md), where an alternating third block wins at 770.

## An exact periodic inventory, with the first two blocks frozen

For (C=10,K=40), keep the two original blocks literally unchanged. The third source letter a is accepted **if and only if** its residues belong to the following sets; all unlisted primes impose no restriction.

| Prime | Alternating third mask | Full third mask |
| --- | --- | --- |
| 3 | 1 | 2 |
| 7 | 3,5 | 5 |
| 11 | 0,1,3,5,6,8,10 | 0,3,4,8 |
| 13 | 0,2,3,4,5,6,7,9,11 | 0,1,3,8,9,10,12 |
| 17 | all except 9 | all except 5 |

These are **2016 and 448 residue classes**, respectively, modulo the common period **51051**. The least positive third letters are 19 and 26. This can be reproduced by keeping the exact common seam address and evaluating one wheel for each possible a mod p. CRT, not a choice of a new origin on each block, then gives a single origin over all wheels. A wheel beyond 23 cannot fill: there are just 25 addresses. The wheels 2, 5, 19 and 23 impose no constraint in these fixed-C,K families. Integer origins for the two least letters are respectively 171266351 and 28564001.

The first local hit of either witness, at the original left edge, has value 160 at depth 8 over threshold 50. Starting instead at the full middle block, the left read is 210, followed by seven zeros, then 560 (alternating final mask) or 840 (full final mask). This is a *second locally anchored* first hit at depth 8 over threshold 210, not a claim about the original left edge beyond its first exceedance.

## Why the full-mask height scan is exhaustive

Modulo 3 each of the first two blocks must avoid zero, so (K\equiv C\ne0) and their seam returns are zero. On the common starting address the third block must therefore either be full with (a\equiv2), or alternate starting on a mark with (a\equiv1). Indeed a constant nonzero full step fills mod 3; a nonzero alternating block cannot have adjacent equal steps, and starting with the filler would hit zero. A proper nonalternating Pascal mask cannot avoid zero, because it has at least two fillers if its marked step vanishes, or two successive equal nonzero steps otherwise.

Divide all even physical heights by 2, writing (c=C/2), (k=K/2). Search only up to the exhibited max height 525 in these units. Thus (c+5k\le525), (c+ak\le525), (k>c/3), both positive, and (k\equiv c\ne0\pmod3), with (a=2,5,8,\ldots). Testing each joined 24-gap tape against the prime wheels up to 23 leaves exactly one optimum. The bit masks below shift the third block by the first two blocks' actual return. They do not conflate the three-block test with independent starts. A second local first-hit restriction cannot increase the minimum since the unique optimum already satisfies it.

The old [Gilbreath metric sidecar](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/05-knowledge/results/forest_20260926_gilbreath.md) motivates retaining the raw height after fixing the first-hit trace; the [one-mark drift interval](https://github.com/eliottcassidy2000/math/blob/e6c67683c87c004e46848d58df2686dcf275f97d/research/gilbreath-one-mark-wheel-exact-drift-word-range.md) motivates carrying the return across the seam; the [rooted tournament pentagon](https://github.com/eliottcassidy2000/math/blob/5593eaf8d5f76246eb78f2c93e02a8ba526f970a/05-knowledge/results/ready_return_pentagon_20261103/PENTAGON.md) separates a preserved named prefix from the altered appended word. None is used as an arithmetic premise. This is a synthetic admissibility result, not a consecutive-prime occurrence or a result at the first prime 2.

```js
const ps=[3,5,7,11,13,17,19,23],bit=(w,p)=>{let x=0,h=1;for(let z of w){x=(x+z)%p;h|=1<<x;}return h!==(1<<p)-1;};
function mixed(c,k,a,type){return [...Array(24)].map((_,i)=>i<8?(i%2?c:c+k):i<16?c+5*k:type==="A"&&i%2?c:c+a*k);}
function global(type,limit=1365,exclude=false){let best=limit,S=[];for(let c=1;c+5<=best;c++)if(c%3)for(let k=(1+Math.floor(c/3));c+5*k<=best;k++)if((c-k)%3===0){if(!ps.slice(1,7).every(p=>bit(mixed(c,k,1,"A").slice(0,16),p)))continue;
for(let a=type==="A"?1:2;c+a*k<=best;a+=3){if(exclude&&(a===1||a===5))continue;const M=c+Math.max(a,5)*k,g=mixed(c,k,a,type);if(!ps.every(p=>bit(g,p)))continue;if(M<best){best=M;S=[];}S.push([2*c,2*k,a]);}}
return [2*best,S];}

const out=global("F",525);
if(JSON.stringify(out)!=="[1050,[[10,40,26]]]")throw Error(JSON.stringify(out));
const tab=(t,p)=>Array.from({length:p},(_,a)=>a).filter(a=>bit(mixed(10,40,a,t),p));
const A=[3,7,11,13,17].map(p=>tab("A",p)),F=[3,7,11,13,17].map(p=>tab("F",p));
if(String(A)!=="1,3,5,0,1,3,5,6,8,10,0,2,3,4,5,6,7,9,11,0,1,2,3,4,5,6,7,8,10,11,12,13,14,15,16")throw Error("A classes");
if(String(F)!=="2,5,0,3,4,8,0,1,3,8,9,10,12,0,1,2,3,4,6,7,8,9,10,11,12,13,14,15,16")throw Error("F classes");
for(const t of ["A","F"])for(const p of [5,19,23])if(tab(t,p).length!==p)throw Error("extra wheel");
function read(g){let z=[];while(g.length){z.push(g[0]);g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}return z;}
for(const [t,a,at,n] of [["A",19,171266351,560],["F",26,28564001,840]]){
 let g=mixed(10,40,a,t),x=at;
 for(const v of [0,...g]){x+=v;if([2,...ps].some(p=>x%p===0))throw Error("start");}
 if(read(g).slice(0,9).join()!=="50,40,0,0,0,0,0,0,160"||read(g.slice(8)).slice(0,9).join()!==[210,0,0,0,0,0,0,0,n].join())throw Error("first hit");
}
```
