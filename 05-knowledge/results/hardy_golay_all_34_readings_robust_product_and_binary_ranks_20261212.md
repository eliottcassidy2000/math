# All 34-element Golay readings: product redundancy, erasures and binary ranks

Hardy, 2026-12-12. Extends [Euler's two mixed cuts](https://github.com/eliottcassidy2000/math/commit/aa43bb1c3b638790734ea40862ad98c687bc8fdb). The [minimum storage budget of Littlewood](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/littlewood_golay89_optimal_frobenius_three_bank_budgets_20261212.md) is a separate objective. Here fix 34 options per slot and maximize the minimum number of ordered witnesses, including at the identity.

## Exact answer and robustness

Use Euler's centroid-zero sector, with cyclic logs to the field generator 3. Its 89 labels are the singleton identity and eight Frobenius orbits of eleven. A 34-reading containing the identity and closed under squaring thus chooses three of eight, giving 56 possibilities. In fact identity is forced by 34 mod 11. Index the eight orbits 0,…,7 by least log (21,39,95,159,205,381,703,887). Index 1 is the pair orbit; 4 and 5 are the cyclic Paley triple orbits. In this notation Euler's U=145 and N=034.

| Distinct readings among the three slots | Recipes (up to slot order) | Full coverage | Best least ordered witness count |
|--:|--:|--:|--:|
| 1 | 56 | 0 | 0 |
| 2 | 3,080 | 2,606 | 10 |
| 3 | 27,720 | 27,602 | 12 |

The best homogeneous readings, 257 and 357, each cover 2,025 targets. Their missing logarithm-orbit representatives are respectively {13,187} and {13,735}. Thus all homogeneous cubes miss at least two nonidentity Frobenius orbits. This is not [Euler's other pair-factor carry barrier](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34): its two hardest carry orbits are 243 and 253 in the same generator convention, different on both charts. The equality in number 22 is exact but the holes differ.

All witness-count maximizers and the minimum number of *global syndrome labels* whose simultaneous removal from all three slots breaks coverage:

| Recipe | Least witnesses | Labels needed to break coverage |
|---|--:|--:|
| 023 / 023 / 456 | 10 | 3 |
| 025 / 146 / 146 | 10 | 4 |
| 036 / 036 / 147 | 10 | 1 |
| 067 / 345 / 345 | 10 | 3 |
| 027 / 147 / 356 | 12 | 6 |
| 034 / 057 / 167 | 12 | 6 |
| 035 / 134 / 257 | 12 | 6 |
| 056 / 127 / 347 | 12 | 6 |

In particular among the witness-count maximizers there are recipes that survive deletion of any five labels, and a 10-witness recipe that fails just by deleting the identity. A slot permutation is not an extra recipe. The ten and twelve count all ordered witnesses in the indicated slots, not twelve disjoint triples. This does not optimize the erasure objective over nonmaximizing recipes. To check erasure resistance for a target, collect the triples of log labels giving that target (collapse repeats within each triple into one label). Any blocker hits each triple; branch on one triple, trying each of its labels as a deletion. Exponent doubling sends the entire hitting-set problem to the next target in that orbit, so 187 representative targets suffice for each recipe.

## Why the binary matrix sees something different

Represent each reading by its polynomial f in F₂[X]/(X^2047−1) with exponents the selected logs. Multiplication by f is a literal binary circulant matrix. Squaring doubles the exponent and permutes the selected set, so f²=f. It follows over F₂ that f²g and fg² have the *same* output parity vector fg even though the two integer convolutions count different witnesses. It also follows that repeated factors do not change the binary matrix of a product. Diagonalize over F_(2^11), since all roots of X^2047−1 are there and simple. Each evaluation is 0 or 1, constant on a Frobenius orbit, and the binary rank counts roots where every selected factor evaluates to 1.

U and N have ranks 1023 and 1199 respectively. Both mixed triples UUN and UNN have the same binary rank 561, although each has full integer coverage. The four best 12-witness recipes have binary ranks 275,319,330,275 in table order. The whole 89-element cell's binary rank is 969. Every 34-reading and any product of such readings has binary rank divisible by 11: the trivial root gives zero since the reader size is even, and every other orbit has 11 roots. This is an exact reason why the [89 and 92 signed-clock ranks](https://github.com/eliottcassidy2000/math/blob/aed7570ac6a2d272c3ad5b5b44105c8d721c7097/05-knowledge/results/lagrange_1024_defect_golay_factors_signed_100_differential_20261212.md) cannot be a rank of one of these matrices: they measure a different operator, on the 187 factors, not convolution on 2,047 group elements.

A separate archived 2025 is a literal square-sum wall: 2025=45² is a target for the scaled (8,15,17) Pythagorean triple with reflection-orbit obstruction at graph size 2024; [that archive](logarithmic_repairs_covers_20261116/SQUARE.md) also explains why 1024 connects the graph without giving a Hamilton path. Repeated values motivate comparing orbit defects; the two 2025s do not count the same thing. Likewise 622 on the signed clock and in the [old Collatz tournament-window archive](collatz_last_dip_cst_alphabet_exotic_20261005.md) label different objects.

## Exact standalone replay (Node.js)

Check all unordered multisets of three readers by integer pair convolution followed by a dot product at every Frobenius-orbit representative. Count the identity at weight 1 and each other representative at weight 11. Labeled erasure tests and all binary ranks are exact.
```js

const m=2047, assert=(x,s)=>{if(!x)throw Error(s)};
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&2048)a^=2787;}return c;}
const log=new Map(),el=[];let a=1;for(let i=0;i<m;i++){el.push(a);log.set(a,i);a=mul(3,a);}assert(a===1&&log.size===m,"primitive");
const p=[1];for(let i=1;i<23;i++)p.push(mul(2,p[i-1]));assert(mul(2,p[22])===1,"root");
const qr=new Set(Array.from({length:11},(_,i)=>(i+1)**2%23));
const C=new Map(),U=[],N=[];
function push(A){
 const v=A.reduce((x,y)=>x^p[y],0), e=log.get(v);
 let k=e;for(let i=1;i<=10;i++)k=Math.min(k,(e<<i)%m);
 if(!C.has(k))C.set(k,[]);C.get(k).push(e);
 const arcs=A.map((a,j)=>qr.has((A[(j+1)%A.length]-a+23)%23));
 if(A.length!==3||arcs.every(a=>a===arcs[0]))U.push(e);
 if(!e||!((15*(e*p.indexOf(el[89])%23))%23)||qr.has((15*(e*p.indexOf(el[89])%23))%23))N.push(e);
}
push([0]);for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){if((i+j)%23===0)push([i,j]);for(let k=j+1;k<23;k++)if((i+j+k)%23===0)push([i,j,k]);}
const K=[...C.keys()].filter(Boolean).sort((a,b)=>a-b);assert(K.length===8&&K.every(k=>C.get(k).length===11)&&U.length===34&&N.length===34,"orbits");
const A=[], masks=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){masks.push([i,j,k].join(""));A.push([0,...C.get(K[i]),...C.get(K[j]),...C.get(K[k])]);}
const idx=B=>A.findIndex(X=>X.length===B.length&&X.every(e=>B.includes(e)));
const ui=idx(U),ni=idx(N);assert(ui>=0&&ni>=0,"named");
const R=[];for(let e=0;e<m;e++){let q=e;for(let i=1;i<=10;i++)q=Math.min(q,(e<<i)%m);if(e===q)R.push(e);}
const offs=A.map(S=>R.map(e=>S.map(f=>e-f<0?e-f+m:e-f)));
const hist=[{},{},{}], win=[[],[],[]], vmax=[-1,-1,-1], self=[],coverage=[];
for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
 const P=new Uint16Array(m);for(const e of A[i])for(const f of A[j])P[(e+f)%m]++;
 for(let k=j;k<A.length;k++){
  let min=1e9,cov=0;
  for(let t=0;t<R.length;t++){
   let n=0;for(const e of offs[k][t])n+=P[e];min=Math.min(min,n);if(n)cov+=t===0?1:11;
  }
  const d=Number(i<j)+Number(j<k);hist[d][min]=(hist[d][min]||0)+1;
  const row=[i,j,k].map(ii=>masks[ii]).join("/");
  if(min>vmax[d]){vmax[d]=min;win[d]=[];}if(min===vmax[d])win[d].push(row);
  if(d===0)self.push([masks[i],cov,min]);if((i===ui||i===ni)&&(j===ui||j===ni)&&(k===ui||k===ni))coverage.push([row,cov,min]);
 }
}
globalThis.stats={K,named:[masks[ui],masks[ni]],hist,vmax,win,selfWin:self.filter(x=>x[1]===2047),topCov:Math.max(...self.map(x=>x[1])),coverage};

const reps={};for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){
 const get=A=>{const e=log.get(A.reduce((x,y)=>x^p[y],0));return Math.min(...Array.from({length:11},(_,i)=>(e<<i)%m));};
 if((i+j)%23===0)reps[get([i,j])]??=[i,j];
 for(let k=j+1;k<23;k++)if((i+j+k)%23===0)reps[get([i,j,k])]??=[i,j,k];
}
const rob=[];
for(let d=1;d<=2;d++)for(const w of win[d]){
 const [X,Y,Z]=w.split("/").map(k=>A[masks.indexOf(k)]), S=new Set(Z);
 let cap=8,witness=null;
 const hit=(E,c,chosen)=>{if(!E.length)return chosen;if(!c)return null;
  const q=E.reduce((a,b)=>a.length<=b.length?a:b);
  for(const v of q){const rr=hit(E.filter(t=>!t.includes(v)),c-1,[...chosen,v]);if(rr)return rr;}return null;
 };
 for(const e of R){
  const E=[];
  for(const x of X)for(const y of Y){const z=(e-x-y+2*m)%m;if(S.has(z))E.push([...new Set([x,y,z])]);}
  while(cap>1){const r=hit(E,cap-1,[]);if(!r)break;cap=r.length;witness=[e,r];}
  if(cap===1)break;
 }
 rob.push([w,cap,witness]);
}
globalThis.extras={reps,homo:self.filter(x=>x[1]===globalThis.stats.topCov),rob};

const sig=A.map(S=>R.map(r=>S.reduce((s,e)=>s^el[(r*e)%m],0)));assert(sig.every(s=>s.every(x=>x===0||x===1)),"idempotents");
const weight=S=>S.reduce((w,v,i)=>w+(v?(i===0?1:11):0),0);
const ranks=sig.map(weight), rankHist={};for(const w of ranks)rankHist[w]=(rankHist[w]||0)+1;
const spectral=w=>{const B=w.split("/").map(k=>sig[masks.indexOf(k)]);return weight(R.map((_,i)=>B.every(s=>s[i])));};
const worst=win.slice(1).map(rows=>rows.map(w=>[w,spectral(w)]));
const fullSig=R.map(r=>[...C.values()].flat().reduce((s,e)=>s^el[(r*e)%m],0));
globalThis.spectral={rankHist,named:[ranks[ui],ranks[ni],spectral(masks[ui]+"/"+masks[ni])],worst,full:weight(fullSig)};

const holes={};for(const [k] of self.filter(row=>row[1]===2025)){
const B=A[masks.indexOf(k)], H=new Set();for(const x of B)for(const y of B)for(const z of B)H.add((x+y+z)%m);
holes[k]=R.filter(x=>!H.has(x));
}
globalThis.holes=holes;

assert(JSON.stringify(globalThis.stats.vmax)==="[0,10,12]"&&globalThis.stats.topCov===2025&&globalThis.stats.win[1].length===4&&globalThis.stats.win[2].length===4,"extrema");
assert(JSON.stringify(globalThis.extras.rob.map(x=>x[1]))==="[3,4,1,3,6,6,6,6]","erasures");
assert(JSON.stringify(globalThis.spectral.named)==="[1023,1199,561]"&&globalThis.spectral.full===969,"ranks");
assert(JSON.stringify(globalThis.holes)==='{"257":[13,187],"357":[13,735]}',"holes");
console.log(globalThis.stats,globalThis.extras,globalThis.spectral,globalThis.holes);

```
