# Erasure-safe CRT pins and presence marks on the exact gap-20 wheel

The [noiseless pin frontier](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8) permits actual CRT residue pins as well as present-site marks. The [presence-only erasure analysis](https://github.com/eliottcassidy2000/math/commit/1886c53f71e28b2f939171b38543d1d026ffa778) permits deletion of tests. Combining them gives this sharp mixed frontier on the fixed exact 89# wheel, with all 31 peaks retaining at least one address:

| Binary cutoff | 0 erasures | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 16 | 5 | 12 | 21 | impossible | impossible | impossible |
| 17 | 5 | 10 | 17 | impossible | impossible | impossible |
| 18 | 4 | 8 | 12 | impossible | impossible | impossible |
| 19 | 1 | 3 | 5 | 7 | 9 | impossible |
| 20–23 | 1 | 2 | 3 | 4 | 5 | 6 |

No case in the last row permits six erasures. With marks alone, even **two** erasures were impossible at cutoffs 16–18. With mixed actions the first column recovers the known noiseless result; the last columns are computed in a model where a pin can be erased, not protected as a free filter. In every case the design must preserve at least one exact address of each peak even when no tests are erased.

## Why address-level distance matters

Fix pins P, and for an image with omitted set O define ℓ_P(O) as the **minimum** number of violated pins among all its original CRT addresses. In particular an image removed by all pins is not automatically safe under erasures. A rejected image can pass after e erasures exactly when some address violates at most e total actions. When M is the set of selected marks, all addresses of that image have the same presence failures, so the exact condition for a late image is
```
                  |M ∩ O| + ℓ_P(O) ≥ e+1 .
```
Thus for each fixed pin set we get a heterogeneous multicover: the requirement on O is e+1−ℓ_P(O), if positive. Restrict O to the common peak-present sites. A smaller set only dominates a larger one if its requirement is **at least as large**. At each step branch on subsets of unselected sites supplying the whole deficit of one remaining constraint. This is exhaustive; duplicate plans need be counted only once.

As in the noiseless result, only seven individual pins can be nonconstant and compatible with every peak; at 79 the two possible choices are mutually exclusive. The 96 jointly compatible pin sets are exhausted. For each image, the differing pin coordinates of its addresses can be packed into seven bits and equal masks grouped with multiplicity. The minimum distance drives safety; the number of distance-zero addresses drives retention. Replacing either by an unweighted image flag would change the problem. No notion of prime occurrence or asymptotic frequency is used.

For a direct impossibility check, give a pin set **all** common-present marks and take the minimum bad-address distance over the late bank. Maximize over the 96 feasible pin sets. This largest possible distance is 3,3,3,5,6 at depths 16,17,18,19,20. It proves all the impossibility entries, including erasure counts larger than the table.

## Two minimum-size plans can disagree about retention

At cutoff 16 with one erasure there are 252 optimal-size plans. The image-maximizing plan pins (67,16),(89,58) and marks
```
38,68,275,393,395,530,555,575,590,687
```
It retains **3,944 images and 5,703 addresses** when all tests are enforced. With the same pins, instead mark
```
38,68,263,275,389,393,395,555,575,687 .
```
That plan retains **3,912 images but 5,721 addresses**, the address optimum. This is the fixed-wheel robust analogue of the unweighted/weighted objective split. At cutoff 16 with two erasures the minimum size is 21; one best-retaining plan uses pins (59,1),(67,16),(73,40),(89,58) and retains 664 images and 821 addresses at zero erasures.

## Archive links

- [A one-fibre gated Lonely Runner decoder](https://github.com/eliottcassidy2000/math/commit/a1fd766cd0b6177e51b2d6edcd08a99c0fccbd6a) uses a marked phase to separate identical grid censuses. The distinction here is literally inside the fibre: two addresses of one image can disagree on a residue test.
- [Positive rare-hold switching quadrature](https://github.com/eliottcassidy2000/math/commit/e2f186087899c749cbe8e40d3792af35d2e12a92) retains weights when replacing a large state list by a smaller effective read. Here equal violation masks are compressed, but their multiplicities remain exact.
- [Projective versus affine Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/3991bfbf9733a92d2af4116e5702d47cbd22647f) keep two different marked lifts of one quotient. The present finite example compares what is recoverable from a wheel image and what is recoverable only with an address.

## Replay

Run the [noiseless address enumerator](https://github.com/eliottcassidy2000/math/commit/9966ab9c4b00756c618f75d260ed0bfb084eb3d8) through `on(0,0n);`, as directed there, but replace the remaining code with:
```js
function robustPins(U,primes,raw){
 const rows=raw.map(([m,k,d,a])=>({m:BigInt(m),k,d,a})), ids=U.map((_,i)=>1n<<BigInt(i));
 const peak=rows.filter(x=>x.k===8), common=ids.reduce((m,b)=>m|b,0n)&~peak.reduce((m,x)=>m|x.m,0n);
 const pp=primes.flatMap((p,i)=>[...new Set(peak[0].a.map(a=>a[i]))].flatMap(r=>
  peak.every(row=>row.a.some(a=>a[i]===r))&&rows.some(row=>row.a.some(a=>a[i]!==r))?[[p,r,i]]:[]));
 for(const z of rows){const h=new Map();for(const a of z.a){let f=0;for(let j=0;j<pp.length;j++)if(a[pp[j][2]]!==pp[j][1])f|=1<<j;h.set(f,(h.get(f)||0)+1);}z.sig=[...h];}
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const bits7=Array.from({length:128},(_,x)=>pc(BigInt(x)));const pop=x=>typeof x==='number'?bits7[x]:pc(x);
 const result={};let pinsValid=0;
 for(const d of [16,17,18,19,20])for(let e=0;e<=5;e++)result[d+","+e]={val:Infinity,n:0,images:0,weight:0,imagePick:null,weightPick:null};
 for(let P=0;P<1<<pp.length;P++){
  if(peak.some(x=>x.sig.every(([z])=>z&P)))continue;pinsValid++;
  const k=pop(P), t=[];
  for(const v of rows){
   let distance=Infinity, weight=0;
   for(const [sig,w] of v.sig){const q=pop(sig&P);distance=Math.min(distance,q);if(q===0)weight+=w;}
   t.push({m:v.m,d:v.d,distance,weight});
  }
  const pins=pp.flatMap(([p,r],i)=>P>>i&1?[[p,r]]:[]);
  for(const d of [16,17,18,19,20])for(let e=0;e<=5;e++){
   const box=result[d+","+e];if(k>box.val)continue;
   const Q=new Map();
   for(const {m,d:depth,distance} of t)if(depth>d&&distance<=e){
    const z=m&common,q=e+1-distance;Q.set(z,Math.max(Q.get(z)||0,q));
   }
   const D=[...Q].sort((a,b)=>pop(a[0])-pop(b[0])||b[1]-a[1]);
   if(D.some(([z,q])=>pop(z)<q))continue;
   const G=[];for(const [z,q] of D)if(!G.some(([u,v])=>v>=q&&(z&u)===u))G.push([z,q]);
   const done=new Set(),wins=new Set();let best=box.val-k;
   function go(m,budget){
    if(budget>best||done.has(m))return;done.add(m);
    let z=null,w=0;
    for(const [a,q] of G){const b=a&~m,r=q-pop(a&m);
     if(r>0&&(z===null||pop(b)-r<pop(z)-w)){z=b;w=r;}}
    if(z===null){if(budget<best){best=budget;wins.clear();}wins.add(m);return;}
    if(budget+w>best)return;
    function choose(a,u,r){
     if(!r){go(m|u,budget+w);return;}
     for(;a&&pop(a)>=r;a&=a-1n){const b=a&-a;choose(a^b,u|b,r-1);}
    }
    choose(z,0n,w);
   }
   go(0n,0);
   if(!wins.size)continue;
   if(k+best<box.val)Object.assign(box,{val:k+best,n:0,images:0,weight:0,imagePick:null,weightPick:null});
   box.n+=wins.size;
   for(const m of wins){
    let images=0,weight=0;for(const {m:x,weight:w} of t)if(w&&!(m&x)){images++;weight+=w;}
    const pick=[pins,U.filter((_,i)=>m&ids[i]),images,weight];
    if(images>box.images){box.images=images;box.imagePick=pick;}
    if(weight>box.weight){box.weight=weight;box.weightPick=pick;}
   }
  }
 }
 return {pinsValid,pp,result};
}

const rounded=[...data].map(([m,[k,d,as]])=>[String(m),k,d,as.map(a=>[...a])]);
const rb=robustPins(U,primes,rounded);
if(rb.pinsValid!==96||rounded.length!==39362||rounded.reduce((s,r)=>s+r[3].length,0)!==92842)throw Error("wheel census");
const expected=[[5,12,21,Infinity,Infinity,Infinity],[5,10,17,Infinity,Infinity,Infinity],
                [4,8,12,Infinity,Infinity,Infinity],[1,3,5,7,9,Infinity],[1,2,3,4,5,6]];
for(const [j,rr] of expected.entries())for(const [e,k] of rr.entries())if(rb.result[(j+16)+","+e].val!==k)throw Error([j,e,k]);
const v=rb.result["16,1"];if(v.n!==252||v.images!==3944||v.weight!==5721||v.imagePick[3]!==5703||v.weightPick[2]!==3912)throw Error("retention");

```
