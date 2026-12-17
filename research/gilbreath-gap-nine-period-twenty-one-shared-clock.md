# A period-21 bit works with a shared prime-wheel phase

There are two genuinely different eventual clock branches in the width-13 gap-9 model. For separate starts every eventual period is divisible by 15 by the [three-family obstruction](https://github.com/eliottcassidy2000/math/blob/2a39d9ac2209185acf5efe9e1b11888e7c52df93/research/gilbreath-gap-nine-one-universal-bit-two-exceptions.md). For a **shared start phase** at every prime, period 21 also works, and it needs exactly three exceptions, **4,12,16**.

One such bit is 1 at the actual values 4 and 12, 0 at 16, and away from them it is 1 on residues {2,7,8,16,19} mod 21. This is a different clock, not a bigger period for the old bit.

For the upper bound use the [36 marked templates](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). Evaluate the free ninth symbol on mod 3 and 7 with the common-start condition, then test the seven pinned values literally. After both ninth gaps are pinned, the only surviving same-color pair is 8 and 12; it has equal failure depth by inverse-fold analysis of the common final gap. The following is the exact check, appended after the linked template script with its final return removed.

```js
const P9=[2,4,6,8,10,12,16], W9=[3,5,7,11,13,17,19,23];
const bit9=x=>x===4||x===12||(x!==16&&[2,7,8,16,19].includes(x%21));
function allowed9(a,b,V,ps){return ps.every(p=>ad(a,b,V.length,p,a.map(k=>V[k]===null?-1:V[k]%p),true));}
function depth9(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
for(const [a,b,V0] of keep.values()){
 const v=V0.slice(),i=a[8],j=b[8];
 if(v[i]===null&&v[j]===null)throw Error("two free ninth gaps");
 const u=v[i]===null?i:v[j]===null?j:-1, fixed=v[i]??v[j];
 if(!P9.includes(fixed))throw Error("unlisted pin");
 if(u>=0){
   for(let r=0;r<21;r++){
     v[u]=r;
     if(allowed9(a,b,v,[3,7])&&bit9(r+42)===bit9(fixed))throw Error("free ninth gap fails");
   }
   v[u]=null;
 }
 for(const x of u<0?[0]:P9.filter(x=>!V0.includes(x))){
   if(u>=0)v[u]=x;
   if(bit9(v[i])!==bit9(v[j])||!allowed9(a,b,v,W9))continue;
   if([v[i],v[j]].sort((a,b)=>a-b).join(",")!=="8,12")throw Error("pin collision");
   const f=v.indexOf(null);
   if(f<0){
     if(depth9(a.map(i=>v[i]))!==depth9(b.map(i=>v[i])))throw Error("fixed tail collision");
     continue;
   }
   if(f!==v.lastIndexOf(null)||a.indexOf(f)!==12||b.indexOf(f)!==12)throw Error("not common tail");
   const p=a.slice(0,12).map(k=>v[k]),q=b.slice(0,12).map(k=>v[k]);
   if(depth9(p)!==13||depth9(q)!==13)throw Error("unsafe prefix");
   const aa=new Set(ex(p)),bb=new Set(ex(q));
   for(const z of new Set([...aa,...bb])){
     if(aa.has(z)===bb.has(z)||v.includes(z))continue;
     v[f]=z;
     if(allowed9(a,b,v,W9))throw Error("free tail collision");
     v[f]=null;
   }
 }
}

```

For necessity, the true edges (4,67) and (16,121) each have congruent endpoints mod 21, and the true path 12–6–8–75 has odd length and congruent endpoints. In all three cases the endpoint larger than 16 can be increased by any multiple of 21·3·5·7·11·13·17·19·23 in its marked witness. Replacing each occurrence in both words preserves the record and the shared prime wheels. The replay checks stability of both first failures on the entire positive affine ray, by checking signs of the affine differences. A finite exception list cannot change the background bit at these large endpoints. This forces precisely the three small exceptions claimed.

Combined with the [period obstructions](https://github.com/eliottcassidy2000/math/blob/2a39d9ac2209185acf5efe9e1b11888e7c52df93/research/gilbreath-gap-nine-one-universal-bit-two-exceptions.md), the allowable background periods in the common-start model are **exactly the multiples of 15 or 21**; in the separate-start model they are exactly the multiples of 15. Here “background period” means any period of the rule away from finitely many exceptions, not necessarily its least period. These are wheel-model statements only.

```js
const W={"6,8":[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6],"6,12":[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12],"8,75":[[1,2,4,8,16,2,4,8,75,16,2,4,8],[1,2,4,8,75,16,2,4,8,16,2,4,8],6,4],"4,67":[[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4],6,4],"16,121":[[1,2,4,8,16,2,4,8,121,2,4,8,16],[1,2,4,8,121,2,4,8,16,2,4,8,16],6,4]};
const primes=[3,5,7,11,13,17,19,23];
const record=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()].join("|");
const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
function depthRay(w,x){
 let r=w.map(v=>[v,+((x!==null)&&x===v)]);
 for(let d=0;r.length;d++){
  if(r[0][0]!==1||r[0][1]!==0){if(r[0][0]===1)throw Error("unstable first failure");return d;}
  r=r.slice(1).map(([a,b],i)=>{const [u,v]=r[i];let c=a-u,k=b-v;
   if(c*k<0)throw Error("possible sign switch");
   return c<0||k<0?[-c,-k]:[c,k];});
 }
 return 13;
}
for(const [s,[a,b,d,e]] of Object.entries(W)){
 const [u,v]=s.split(",").map(Number),x=v>16?v:null;
 if(x!==null&&u%21!==x%21&&x!==75)throw Error("residue");
 if(record(a)!==record(b)||d===e||[a[8],b[8]].sort((u,v)=>u-v).join()!==s||depthRay(a,x)!==d||depthRay(b,x)!==e)throw Error("witness");
 const H=new Set([...off(a),...off(b)]);
 if(H.size>28||!primes.every(p=>new Set([...H].map(h=>h%p)).size<p))throw Error("wheel");
}
```
