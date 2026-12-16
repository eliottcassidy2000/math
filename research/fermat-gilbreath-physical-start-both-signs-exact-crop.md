# One physical start through both phase charts and both shift signs

The [signed normalized-hole problem](https://github.com/eliottcassidy2000/math/blob/b0aa7c63ccf5c5886e2d9913c708498b5d772409/research/gilbreath-two-phase-sign-reversal-common-hole-profile.md) keeps a hole label t and changes the actual start when switching the shift sign. Here require the **same physical starting residue** for both phase charts and both opposite shifts. The allowed complete-packet flat lengths change in blocks of eight. The reference charts are the two standard one-prime length choices with deficits:

| p mod 8 | Deficit of phase 0 | Deficit of phase 4 |
| --- | ---: | ---: |
| 1 | 6 | 2 |
| 3 | 8 | 4 |
| 5 | 2 | 6 |
| 7 | 4 | 8 |

These are the reference lengths, not a promise either is optimal at a specified start. Cropping a chart by eight adds eight to its deficit and moves its right strip.

**Exact tariff for every prime p≥197.** At either sign, start is a residue modulo p. No shift works with zero cropping. If p=3 or 7 mod 8, exactly **8 flat marks** of total crop suffice at every nonzero shift. If p=1 or 5 mod 8, exactly **8** suffice except at **26** of the p−1 nonzero shifts where exactly **16** are needed. The exceptions are the positive and negative values of
```
35, 33/2, 26/3, 9/2, 18/5, 30, 20, 52/3, 33, 4, 10, 52,
and 15 in class 1 or 13 in class 5.
```
At 193 just 24 shifts require 16, so the cutoff is sharp. At the 16-mark exceptions cropping both phases by eight always works. The longer chart can instead absorb all 16 at ±10 and ±52 in class 1, and also ±20 in class 5, over the rational collision chart. The replay counts residue classes rather than presuming named options remain identical at every small prime.

After cropping only the longer phase by eight, the exact start histogram is stable for p≥337. At p=1 or 5 mod 8 there are 26 shifts with zero starts and p−27 with one. At p=3 or 7 mod 8 the numbers of shifts leaving 1,2,3,4,5 starts are 4,12,22,42,p−81 (and none leave zero). Prime 331 still has 40 rather than 42 in the four-start class.

## Why the start changes the problem

For the +a chart put the physical starting residue at x=−at−35. In the −a chart that same x has normalized label −t. A length with deficit d misses flat labels [6−d,5]. Hence the common candidate labels in both directions and phases are the integer intersection with its negative, namely [−r,r] for r=min(5,min(d_0,d_4)−6), empty if r<0. The reference pair has min deficit 2 or 4. After one cut only the longer chart can open holes. This gives the single label 0 in classes 1 and 5, or the five labels −2 through 2 in classes 3 and 7.

For a head or right-strip mark (j,b), the + and − charts at this physical start have congruence tests (j−t)a+b−35 and (−j−t)a+b−35. The zero loci are signed rational shift labels; their union over each t gives its vetoes. For one and two cuts every cross numerator of two distinct labels is bounded by 1320; beyond that prime bound the rational classes cannot merge. The following replay checks the gap through 1321 directly, proving the exact thresholds and the rational repair rule.

This is a same-residue local compatibility problem. It does not ask negative integer gaps to occur, or assert actual prime packets with a shared start.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]],defs={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function frames(D){return D.flatMap((d,i)=>H[i].map((b,j)=>[j,b]).concat(R[i].map((b,j)=>[j+6-d,b])));}
function holes(D){const d=Math.min(...D),r=Math.min(5,d-6);return Array.from({length:Math.max(0,2*r+1)},(_,i)=>i-r);}
function veto(D,t){const S=new Set();for(const [j,b] of frames(D))for(const e of [-1,1])if(j!==e*t){
 let n=e*(35-b),k=j-e*t,g=gcd(n,k)*Math.sign(k);S.add([n/g,k/g].join("/"));
}return S;}
function sample(r){
 const D=defs[r],P=[];
 for(let i=0;i<=2;i++)for(let j=0;i+j<=2;j++){
  const d=[D[0]+8*i,D[1]+8*j],h=holes(d); if(h.length)P.push([i,j,d,h,h.map(t=>veto(d,t))]);
 }
 const U=[...new Set(P.flatMap(p=>p[4].flatMap(s=>[...s])))];
 const cnt={};const cases=[];
 for(const x of [...U,"inf"]){
  const r=P.map(([i,j,d,h,F])=>[i,j,h.filter((t,k)=>!F[k].has(x))]).filter(x=>x[2].length).sort((a,b)=>a[0]+a[1]-b[0]-b[1]);
  const m=r[0]?(r[0][0]+r[0][1]):999;cnt[m]=(cnt[m]??0)+1;
  if(m!==1)cases.push([x,r.filter(o=>o[0]+o[1]===m)]);
 }
 return {r,cnt,cases,base:P.filter(o=>o[0]+o[1]===1).map(([i,j,d,h])=>[i,j,d,h]),v:U.length};
}
function data(r){
const D=defs[r],P=[];
for(let i=0;i<=2;i++)for(let j=0;i+j<=2;j++){
let d=D.map((z,k)=>z+8*[i,j][k]);P.push([i+j,d,holes(d)]);
}
return P;
}
function count(p){
const C=data(p%8),m=[0,0,0,0];
for(let a=1;a<p;a++){
let k=3;for(let [c,D,H] of C)if(H.some(t=>frames(D).every(([j,b])=>((j-t)*a+b-35)%p&&((-j-t)*a+b-35)%p)))k=Math.min(k,c);
m[k]++;
}
return m;
}
function cross(r){
let S=[...new Set(data(r).flatMap(([c,D,H])=>H.flatMap(t=>[...veto(D,t)])))].map(z=>z.split("/").map(Number)),K=0;
for(let [n,d] of S)for(let [k,l] of S)K=Math.max(K,Math.abs(n*l-k*d));
return K;
}

function oneCut(p){
 let D=[...defs[p%8]],j=D[0]<D[1]?0:1;D[j]+=8;
 let h=Array(holes(D).length+1).fill(0);
 for(let a=1;a<p;a++){
   let k=holes(D).filter(t=>frames(D).every(([j,b])=>((j-t)*a+b-35)%p&&((-j-t)*a+b-35)%p)).length;
   h[k]++;
 }
 return h;
}
const primes=[];for(let p=2;p<=1321;p++)if(primes.every(q=>p%q))primes.push(p);
const want=[26,0,26,0],r=[1,3,5,7];
for(let i=0;i<r.length;i++){
 const s=sample(r[i]);if((s.cnt[2]??0)!==want[i]||s.cnt[999])throw Error("rational tariff");
 if(cross(r[i])>1320)throw Error("determinant bound");
 const D=[...defs[r[i]]];D[D[0]<D[1]?0:1]+=8;
 const V=holes(D).map(t=>veto(D,t)),U=[...new Set(V.flatMap(a=>[...a]))];
 const h=Array(V.length+1).fill(0);
 for(const a of U)h[V.filter(s=>!s.has(a)).length]++;
 if(h.join()!==(r[i]%4===1?"26,0":"0,4,12,22,42,0"))throw Error("rational histogram");
}
for(const p of primes.filter(p=>p>=197)){
 const w=p%4===1?26:0,expect=[0,p-1-w,w,0];
 if(count(p).join()!==expect.join())throw Error(["tariff",p]);
 if(p>=337&&oneCut(p).join()!==(w?[26,p-27]:[0,4,12,22,42,p-81]).join())throw Error(["histogram",p]);
}
if(count(193).join()!=="0,168,24,0"||oneCut(331).join()!=="0,4,12,22,40,252")throw Error("sharp onset");

```
