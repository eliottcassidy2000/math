# The four legal reset histories have an exact joint CRT site law

For the [repeatable five-way register](https://github.com/eliottcassidy2000/math/blob/05ca401fd27120ab1e950d7941a70bcd8b0c928f/research/hadamard-gilbreath-five-way-repeatable-any-finite-wheel.md), allow any of the [four histories retaining all five branches](https://github.com/eliottcassidy2000/math/blob/4c7f6ff9ceea95ebb673a12a44d43ae841438eef/research/euler-wheel1155-five-way-history-common-lift-classification.md) when selecting the template at a physical site, but fix the history on that site before varying the five branches. This distinction is necessary since the histories can have different observation labels. Up to the wheel through 23, the original 2154 history alone finds every possible site. At the next prime, **29**, using all histories gives **237 sites per period**, instead of 192 with 2154 alone. The sites partition into 120 supporting all four histories, 72 supporting only 2154, and 15 supporting each of the other three individually. There are no intermediate two- or three-history sites.

The union of *all four* marked histories with all five future branches is itself a 24-site admissible set. The respective numbers of fully shared opportunities per period, for wheels through 19,23,29,31,37, are 3,15,120,1080,15120. The numbers allowing at least one history are 4,24,237,2595,42165. All compatible sites can be used in the same repeatable carrier by fixing a legal history at each site; they are spaced apart by at least 1155 in half-span and contain the same marked five-way branch length and endpoint. This realizes 5 raised to the site count, with the sharp wheel-crossing gap cap of the linked theorem.

## Exact CRT overlap calculation

Align all four union sets at their common primitive start 1066 rather than at their varying history start. For each new prime p and each possible core residue, record a four-bit mask of which histories are allowed there. When adding a prime, **AND** the new mask with the surviving mask and multiply CRT counts. Summing the nonzero coefficients counts distinct physical sites, without double-counting histories that can coexist. This works at arbitrary finite wheels and does not require enumerating huge reduced-residue lists.

```js
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const H=[[1046,"1324"],[1042,"3324"],[1042,"2424"],[1042,"2154"]];
const U=H.map(([r,h])=>new Set(W.flatMap(w=>{let s=r-1066;return [s,...[...h+w].map(g=>s+=2*+g)];})));
const F=new Set(U.flatMap(x=>[...x]));
if(F.size!==24||[3,5,7,11,13,17,19,23].some(p=>new Set([...F].map(x=>(x%p+p)%p)).size===p))throw Error("common union");
let d=Array(16).fill(0n);d[15]=1n;const out=[];
for(let p of [13,17,19,23,29,31,37]){
 const a=Array(16).fill(0n);
 for(let r=0;r<p;r++){
  let k=0;for(let i=0;i<4;i++)if([...U[i]].every(s=>(r+s)%p!==0))k|=1<<i;
  a[k]++;
 }
 const b=Array(16).fill(0n);
 for(let i=1;i<16;i++)for(let j=1;j<16;j++)if(i&j)b[i&j]+=d[i]*a[j];
 d=b;out.push([d.reduce((x,y)=>x+y,0n).toString(),d[15].toString()]);
 if(p===29&&[d[1],d[2],d[4],d[8],d[15]].join()!=="15,15,15,72,120")throw Error("overlap");
}
if(out.join()!=="1,1,1,1,4,3,24,15,237,120,2595,1080,42165,15120")throw Error("counts");
```
This is a finite wheel and common-span reconstruction result, not a claim of simultaneous consecutive-prime realizability.
