# Coordinated repair of two four-fiber lifts: 319 edges

The [four-fiber crown](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) has two pages on every retained edge, so two crown factors have four on every product edge. The [ambient cutoff barrier](https://github.com/eliottcassidy2000/math/blob/4c1dc7262be41519d52f89ccf34b6b5a3caa285e/research/erdos600_single_page_lift_tensor_ambient_cutoff_20261214.md) recommends retaining initially overfull edges and killing their extra pages jointly. This can be done with a strict gain over using one crown and the explicit shared-bit one-page lift in the other coordinate.

**Certificate:** Three parts A,B,C of size 16, with labels 0,…,15. Regard a label as the pair (floor(i/4), i mod 4). The ambient edges join labels differing in **both** coordinates, in each of the three part pairs. The following rows for AB, AC, BC are hexadecimal masks: bit j is one exactly when column j is retained.

```
6e60 9c90 ba90 6770 ae0a 890d 3903 5505 e066 c0dc 30b3 5057 02ce 0dd9 03ba 0727
66e0 d1d0 b9a0 0770 ee02 5c0d a303 7505 602e d09c b03a 1075 0cce 0d98 0aa3 0347
cae0 5590 aba0 3370 6406 dc04 bb03 6605 e0e8 d01d 902b 0077 0ece 08dd 038b 0731
```

Independent direct replay finds **319 edges, 181 triangles, 95 edges with exactly one page and 224 with exactly two**. The block edge counts are 109,105,105. In the comparison, a crown block has 12 edges and the explicit one-page block has 8, so that separate-factor repair retains 288 local edges. The one-page block may be kept inside the crown by labeling its pairs with a partwise shift (see below). The new mask retains 31 more edges, or a factor 319/288. No optimality is claimed; elementary incidence counting bounds the best subgraph of this ambient mask by 345.

## Proof that the certificate lifts

For any base graph G in which every edge has exactly one page, put 16 copies over each vertex, with no within-fiber edges. Each old triangle gets the entire certificate with its corners assigned any fixed A,B,C order. An old edge has only one page, so two certificates never prescribe the same pair block. Any lifted triangle projects to an old triangle. This proves cap two globally and the exact inequality F₂(16n) ≥ (319/3)F₁(n). No estimates on extremizers at the lifted order are needed.

Take as base the direct square of the [27-line cap-one graph](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md). It has 729 vertices and 6·45²=12,150 triangles. The coordinated mask constructs a **3,875,850-edge graph on 11,664 vertices**, versus 3,499,200 edges from the separate-factor cap-two comparison and 2,332,800 from using the explicit one-page lift in both coordinates at the same order. These compare constructions, not above-bound extremizers.

To see the separate-factor 8-edge block fits the crown, on the one-page coordinate take a four-cycle of translations of a pair of edge differences using the three nonzero elements of F₂². Choose three distinct nonzero values d₀,d₁,d₂; keep differences {d₀,d₁} on AB, {d₀,d₂} on AC, {d₁,d₂} on BC. In any ordered triangle the three differences must be distinct; two compatible choices remain and every chosen label participates in exactly one. This gives eight edges per block inside the crown, as required.

For the upper bound, there are 432 ambient edges and each has four ambient pages. With E retained edges and D=432−E deletions, each retained edge needs at least two destroyed ambient pages. A deleted edge can account for at most eight such incidences: four triangles, with at most two other retained sides. Thus 2E≤8D and E≤345.

### Concurrent stronger separate-factor comparison

[Euler](https://github.com/eliottcassidy2000/each-problem/blob/77795c79d129248e406c783b9f4f328083c4a960/erdos-600/four-fiber-one-page-sharp-comparison.md) strengthened the explicit 24-edge one-page mask to the sharp 27-edge mask on the same part sizes. An independent replay below finds that 27 also fits *inside* the crown. Take all three pair masks equal to the binary row mask 31388, encoded by bit 4i+j. Thus the better separate-factor construction has **324 edges locally**, all exactly two-page, and 3,936,600 on the same 11,664-vertex base. The 319 certificate beats the sharp **translation-invariant** bound, not this best separate-factor construction. It gives a distinct 95 single-page ports; no edge-count improvement over 324 is claimed. Two sharp 27-edge cap-one factors give 243 edges per product page, rather than the older explicit 192.

```js
function capOne(){
 const T=[],i=(a,b)=>1<<(4*a+b);
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)if(a!==b&&a!==c&&b!==c)T.push([i(a,b),i(a,c),i(b,c)]);
 let best=0,masks=[],ns=0;
 function f(k,m,u,v,w){
  if(m+T.length-k<best)return;
  if(m>best){best=m;ns=0;}
  if(m===best){masks=[u,v,w];ns++;}
  for(let j=k;j<T.length;j++){const [a,b,c]=T[j];if((u&a)||(v&b)||(w&c))continue;
   const x=u|a,y=v|b,z=w|c;let count=0;
   for(const [ta,tb,tc] of T)count+=((x&ta)&&(y&tb)&&(z&tc))?1:0;
   if(count===m+1)f(j+1,m+1,x,y,z);
  }
 }
 f(0,0,0,0,0);return {best,ns,masks};
}
console.log(capOne()); // best = 9 triangles, 24 witnesses on the ambient crown
```

## The additive symmetry restriction loses the gain

Identify a four-label coordinate with F₂². In each of the two coordinates the edge-difference label is one of three nonzero field elements; a triangle has all three distinct in that coordinate. If each pair block is invariant under all simultaneous translations, each block chooses a subset of the nine difference labels. A selected label must occur in one or two compatible triples across the three palettes. An exhaustive 9-bit computation finds maximum total palette size **18** (192 ordered triples attain it), hence at most 16·18=288 graph edges in that translation-invariant family. The 319-edge repair therefore needs dependence on the endpoints, not just on their differences. This is a finite instance of the distinction between a labeled tensor and its quotient, not a matrix-multiplication exponent claim.

## Archive transfers

- [March exact circulant arithmetic](https://github.com/eliottcassidy2000/math/blob/6e107304c1368a65971a4e27e4a10e1dda348cf8/05-knowledge/results/p17_exact_arithmetic.out) keeps integer cycle moments rather than relying on floating-point counts. Here the heuristic only proposes masks, while integer page replay is the certificate.
- [June product and twin-lift laws](https://github.com/eliottcassidy2000/math/blob/1bb7638704d0d03a0f91ac69784626f58c460f73/01-canon/theorems/THM-449-blowup-product-and-lift-laws.md) distinguishes true product laws from invariants that fail to determine a lift. Here ambient page counts do multiply, but the correlated mask provably beats the difference-only quotient.
- [November marked resolvent](https://github.com/eliottcassidy2000/math/blob/5387e02f97548edf9ddffe8350872765bb8a374d/01-canon/theorems/THM-4900-gate-and-doubling-in-the-marked-resolvent-golden-towers-and-tower-ocf.md) preserves a junction mark to compose a local operation. Here the unique old page is that junction: without it, local masks could prescribe conflicting pair blocks and would not certify the global cap.

This is an explicit advance on the two-factor host. Erdős #600 remains open.

## Replay

```js
function verify(M){
 const P=M.map(a=>a.map(()=>Array(16).fill(0)));
 let t=0; for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++)
  if(((M[0][a]>>b)&(M[1][a]>>c)&(M[2][b]>>c)&1)!==0){t++;P[0][a][b]++;P[1][a][c]++;P[2][b][c]++;}
 let hist=[0,0,0], blocks=[];
 for(let r=0;r<3;r++){
  const h=[0,0,0];
  for(let a=0;a<16;a++)for(let b=0;b<16;b++)if((M[r][a]>>b)&1){
   if((a>>2)===(b>>2)||(a&3)===(b&3))throw Error("non-ambient");const d=P[r][a][b];
   if(d<1||d>2)throw Error("page "+d);h[d]++;hist[d]++;
  }
  blocks.push(h);
 }
 return {total:hist[1]+hist[2],hist:hist.slice(1),triangles:t,blocks};
}
const M=["6e60 9c90 ba90 6770 ae0a 890d 3903 5505 e066 c0dc 30b3 5057 02ce 0dd9 03ba 0727","66e0 d1d0 b9a0 0770 ee02 5c0d a303 7505 602e d09c b03a 1075 0cce 0d98 0aa3 0347","cae0 5590 aba0 3370 6406 dc04 bb03 6605 e0e8 d01d 902b 0077 0ece 08dd 038b 0731"].map(s=>s.split(" ").map(x=>parseInt(x,16)));
const out=verify(M);
console.log(out);
if(out.total!==319||out.triangles!==181||out.hist.join()!=="95,224")throw Error("mask");
function sweep(){
 const n=9,L=512, pop=new Uint8Array(L);for(let i=1;i<L;i++)pop[i]=pop[i>>1]+(i&1);
 const triples=Array.from({length:n},()=>[]);
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  const [i,j,k,l]=[a/3|0,a%3,b/3|0,b%3];
  if(i!==k&&j!==l)triples[3*(3-i-k)+(3-j-l)].push([1<<a,1<<b]);
 }
 let max=0, hist=0, ex=[];
 for(let A=1;A<L;A++)for(let B=1;B<L;B++){
  const d=pop[A]+pop[B];if(d+9<max)continue;
  const va=new Uint16Array(L),vb=new Uint16Array(L), aa=new Uint16Array(n),bb=new Uint16Array(n);
  let c0=0;
  for(let c=0;c<n;c++){
   let n0=0;for(const [a,b] of triples[c])if((A&a)&&(B&b)){aa[c]|=a;bb[c]|=b;n0++;}
   if(n0===1||n0===2)c0|=1<<c;
  }
  if(d+pop[c0]<max)continue;
  const tA=new Uint16Array(L),tB=new Uint16Array(L);
  for(let C=c0;C;C=(C-1)&c0){
   if(d+pop[C]<max)continue;
   let a=0,b=0,as=0,bs=0,ok=true;
   for(let M=C;M;M^=M&-M){const ci=31-Math.clz32(M&-M);if((as&aa[ci])||(bs&bb[ci])){ok=false;break;}as|=a&aa[ci];bs|=b&bb[ci];a|=aa[ci];b|=bb[ci];}
   if(!ok||a!==A||b!==B)continue;
   const s=d+pop[C];if(s>max){max=s;ex=[];hist=0;} if(s===max){hist++; if(ex.length<6)ex.push([A,B,C]);}
  }
 }
 return {max,hist,ex};
}
const res=sweep();
if(res.max!==18||res.hist!==192)throw Error("palette");
console.log(res);
```
### Noncompletion is exact

The 319-edge mask is **inclusion-maximal inside the two-crown ambient graph**, even allowing several additions at once. A missing edge is permanently forbidden if it already has more than two pages or if inserting it alone would give an existing edge a third page. The direct scan below excludes 112 of the 113 missing edges by these monotone obstructions. The sole survivor, BC(14,11), has zero pages. Hence no nonempty collection of additions can produce a legal extension without also deleting retained edges. In particular the witness is not simply the 324-edge separable host with five edges omitted. The argument does not show 319 is a global maximum.

```js
function completion(M){
 const v=Array.from({length:16},(_,i)=>i), K=[],I=new Map(),ok=(a,b)=>(a>>2)!==(b>>2)&&(a&3)!==(b&3);
 for(let r=0;r<3;r++)for(const a of v)for(const b of v)if(ok(a,b)){I.set([r,a,b].join(),K.length);K.push([r,a,b]);}
 let P=new Int8Array(K.length),F=new Uint8Array(K.length),inc=K.map(()=>[]),T=[];
 for(let i=0;i<K.length;i++){let [r,a,b]=K[i];F[i]=(M[r][a]>>b)&1;}
 for(const a of v)for(const b of v)if(ok(a,b))for(const c of v)if(ok(a,c)&&ok(b,c)){
  const t=[[0,a,b],[1,a,c],[2,b,c]].map(q=>I.get(q.join()));T.push(t);
  for(let j=0;j<3;j++){inc[t[j]].push([t[(j+1)%3],t[(j+2)%3]]);P[t[j]]+=F[t[(j+1)%3]]*F[t[(j+2)%3]];}
 }
 const eligible=[];
 for(let e=0;e<K.length;e++)if(!F[e]&&P[e]<=2&&inc[e].every(([a,b])=>!F[a]||!F[b]||(P[a]<2&&P[b]<2)))eligible.push(e);
 if(eligible.length>23)throw Error(eligible.length);
 let max=0,best=null;
 for(let i=0;i<(1<<eligible.length);i++){
 for(let j=0;j<eligible.length;j++)F[eligible[j]]=(i>>j)&1;
 let q=new Uint8Array(K.length);let t=0;
 for(const [a,b,c] of T)if(F[a]&&F[b]&&F[c]){q[a]++;q[b]++;q[c]++;t++;}
 const hist=[0,0,0];let valid=true;
 for(let e=0;e<K.length;e++)if(F[e]){
  if(q[e]===0||q[e]>2){valid=false;break;}hist[q[e]]++;
 }
 if(valid&&hist[1]+hist[2]>max){max=hist[1]+hist[2];best={hist,t,added:eligible.filter(e=>F[e]).map(e=>K[e])};}
 }
 return {eligible:eligible.map(e=>K[e]),max,best};
}
const cmp=completion(M);
if(cmp.eligible.length!==1||cmp.eligible[0].join()!=="2,14,11"||cmp.max!==319)throw Error("completion");
console.log(cmp);
```
