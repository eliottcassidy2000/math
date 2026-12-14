# A meet-closed hull certifies erasure costs even for nonclosed read sets

**Proved:** an exact completion and erasure algorithm for arbitrary Pascal lane selections, exponential only in the number of missing rows in a chosen meet-closed hull, not in the number of raw lanes or unknown prime bits. **Finite application:** none of the 53-lane restrictions in a particular 79-hull neighborhood of Fermat's 54-lane witness can reach 32 after one loss, even when the 53-lane selection is not meet-closed. This is not a global exclusion of 53, and the fixed-extension bracket remains 51–53.

## Fill the hull as hypothetical data, not as observed inputs

Let T be a meet-closed family of lane addresses, and let R⊆T be the actual queries. Let Z_T be restricted submask zeta on T. Its inverse takes a full lane-value vector on T to the parities of the disjoint output buckets indexed by T, where a bucket consists of coordinates with the same least enclosing address. An output not contained in any T-row may be set to zero. For **any** bucket-parity vector the exact minimum output weight is its Hamming weight: choose one position in each odd bucket and none elsewhere.

Set unqueried values on T to any baseline, e.g. their values on the genuine witness. If D=T∖R are the absent rows, then the compatible bucket parities form the affine coset of the baseline parity vector by the span of columns of Z_T^(-1) indexed by D. A further erased query e merely adds its inverse column to the span. Thus the true worst one-loss weight is
```
min over u in span(C_d : d in D) of
    min { wt(v+u), min_(e in R) wt(v+u+C_e) }.
```
Evaluating this takes 2^|D| baseline vectors, then one XOR and weight per prospective erased lane. The baseline on D is never counted as a read. It is legitimate even for non-meet-closed R because we are minimizing over *all* ways of completing those rows. One may take T to be R's meet closure, or use a convenient common hull across many candidate R. For f additional erasures, replace the second test by all subsets of at most f read columns. In general this is not a polynomial exact decoder in the hull defect, nor an assertion about actual prime completions.

## The finite neighborhood

Begin with the [54-lane fixed-extension witness](https://github.com/eliottcassidy2000/math/blob/03e506900366b8f642f25e9299bdf5b454d0729d/research/fermat_pascal_paired_erasure_extension_51_to_54_20261214.md) and retain the original 35 throughout. For every one of the 512 possible added addresses x, form the meet closure T of that 54-lane set plus x. Keep closures with at most 57 lanes. There are 79 distinct hulls, including the original. Inside each hull, test **every** 53-lane restriction retaining the original 35, with no meet-closure filter on the restriction. The 236,569 (hull, restriction) presentations may repeat the same read set across hulls. Every presentation has a compatible completion of weight at most 31 after at most one lost query. The search exits each case as soon as it finds such a witness. It does not assert that 31 is attained in this family.

This complements [Hardy's exhaustive small meet-preserving neighborhood](https://github.com/eliottcassidy2000/math/blob/a4128672ce5256963cba108f21f3b9f60a4466ce/research/hardy_gilbreath_pascal_54_lane_fixed_extension_local_53_obstruction_20261214.md): a common hull even includes nonclosed restrictions and simultaneous deletions, but there are independent multi-add moves whose hulls this search never visits. A smaller 53-lane design may exist outside these hulls. The [shared-pivot 51-lane lower bound](https://github.com/eliottcassidy2000/math/blob/db0df0d7aaf54137435bf473741c5e154e46d55c/research/gilbreath_pascal_fixed_single_erasure_insurance_51_lane_barrier_20261214.md) and [Riemann's 53-lane construction](https://github.com/eliottcassidy2000/math/blob/27930b47022f6208f1ae83d84c52eccc92e73ea3/research/gilbreath_pascal_non_meet_53_lane_insurance_and_local_exactness_20261214.md) now give the global bracket for fixed extensions retaining the calibrated original reads.

## Positive control: Riemann's 53-lane design

[Riemann concurrently found a successful nonclosed 53-lane design](https://github.com/eliottcassidy2000/math/blob/27930b47022f6208f1ae83d84c52eccc92e73ea3/research/gilbreath_pascal_non_meet_53_lane_insurance_and_local_exactness_20261214.md) adding 90 and 94 and removing 121, 376, and 378 from the 54-lane seed. That is outside the specified single-generator hull neighborhood. Its own meet closure has size 57, and the four unobserved hull rows are exactly (24,26,88,92). The same hull algorithm independently confirms **35** after one loss for this design. So the local obstruction does not contradict the new global upper bound of 53.

## Three archived methods

- [August primitive affine-ray quotient](https://github.com/eliottcassidy2000/math/blob/f45810c395155f41c019fecdb88231f49f56c025/05-knowledge/results/lrc14_disconnected_affine_ray_quotient_audit_20260812.out) separates repeated presentations from distinct states. Here different hulls may present the same 53-lane layout; the count is expressly a presentation count.
- [Friedman's corner certificate](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/01-canon/theorems/THM-4509-fence-corner-lemma-and-density-bound.md) uses an additive certificate on a cell partition before charging boundary complexity. Here the full hull has an exact bucket partition, while projected observations can overlap. No geometric bound transfers.
- [November frozen-cell Moore circulations](https://github.com/eliottcassidy2000/math/blob/2a0c389382c80e78f17c438218b78a8cb1657884/05-knowledge/results/moore_fixed_order_spectra_20261124/CIRCULATIONS-AND-HEIGHT-LAW.md) restricts valid changes to a kernel after fixing part of a chart. Here the inverse columns of unread rows generate the exact fiber; no graph realization is inferred from a parity completion.

The [68-lane deletion atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/bceb172df4b6ce2f8356399e186a1b5e761f7fa8/cards/marked-ray-escape/pascal-68-lane-deletion-local-optimum.md) motivates keeping nonclosed candidates in the domain. Nothing in the algorithm converts these local observation budgets to a Gilbreath wall bound.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const S=40,T=208,Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;


const sub=(a,b)=>(a&b)===a;
const T54=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121];
const B54=[...Q,...T54].sort((a,b)=>a-b),base=new Set(Q);
const R56=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
function cert(A){
 const n=A.length,K=new Set(A);if(n>64)return null;
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!K.has(A[i]&A[j]))return null;
 let w=0,low=new Int32Array(n),hi=new Int32Array(n),v=new Uint8Array(n),D=new Int8Array(n);
 for(let i=0;i<n;i++){
  let x=i<32?1<<i:0,y=i>=32?1<<(i-32):0,c=lane[A[i]];
  for(let j=0;j<i;j++)if(sub(A[j],A[i])){x^=low[j];y^=hi[j];c^=v[j];}
  low[i]=x;hi[i]=y;v[i]=c;w+=c;
  let d=1-2*c;
  for(;x;x&=x-1)D[31-Math.clz32(x&-x)]+=d;
  for(;y;y&=y-1)D[63-Math.clz32(y&-y)]+=d;
 }
 const c=Array.from(D,z=>w+Math.min(0,z)),mn=Math.min(...c);
 const loss=c.reduce((a,b)=>a+Math.max(0,35-b)**2,0);
 return {mn,w,loss,c};
}
const sorted=A=>A.slice().sort((a,b)=>a-b);
const close=(A)=>{let s=new Set(A),X=[...s];for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){const m=X[i]&X[j];if(!s.has(m)){s.add(m);X.push(m);}}return sorted(X);};
if(cert(B54).mn!==35||cert(B54).w!==41)throw Error("ref");

const bit=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;};
function vect(A){
 const n=A.length,R=Array.from({length:n},()=>[0,0]),V=[0,0];
 const b=new Uint8Array(n);
 for(let j=0;j<n;j++){
  b[j]=lane[A[j]];
  if(j<32)R[j][0]|=1<<j;else R[j][1]|=1<<(j-32);
  for(let i=0;i<j;i++)if(sub(A[i],A[j])){R[j][0]^=R[i][0];R[j][1]^=R[i][1];b[j]^=b[i];}
  if(b[j])V[j<32?0:1]|=1<<(j%32);
 }
 const C=Array.from({length:n},()=>[0,0]);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(R[i][j<32?0:1]>>>(j%32)&1)C[j][i<32?0:1]|=1<<(i%32);
 return {C,V};
}
function evalD(C,V,D,stop=35){
 let lo=[V[0]],hi=[V[1]];
 for(let j of D){const [a,b]=C[j],n=lo.length;for(let i=0;i<n;i++){lo.push(lo[i]^a);hi.push(hi[i]^b);}}
 let top=512;
 for(let i=0;i<lo.length;i++){const a=lo[i],b=hi[i];let v=bit(a)+bit(b);if(v<top)top=v;if(top<stop)return top;
  for(let j=0;j<C.length;j++){const [r,s]=C[j];v=bit(a^r)+bit(b^s);if(v<top)top=v;if(top<stop)return top;}
 }
 return top;
}
function reach(A,target){
 const idx=A.map((a,i)=>base.has(a)?-1:i).filter(i=>i>=0),d=A.length-target,{C,V}=vect(A);if(d<0)return;
 const stack=[];
 function run(i,k){
  if(!k){tests++;const w=evalD(C,V,stack);if(w>=35){res={A,D:stack.map(j=>A[j]),w};return true;}return false;}
  for(let j=i;j<=idx.length-k;j++){stack.push(idx[j]);if(run(j+1,k-1))return true;stack.pop();}
  return false;
 }
 return run(0,d);
}
let res=null,tests=0,dist={};
let boards=new Map;
for(let x=-1;x<512;x++){
 const A=x<0?B54:close(B54.concat(x));
 dist[A.length]=(dist[A.length]??0)+1;
 if(A.length<=57)boards.set(A.join(),A);
}
if(boards.size!==79)throw Error('hulls');
for(const A of boards.values())if(reach(A,53))break;
if(tests!==236569||res)throw Error('neighborhood bound');console.log({hulls:boards.size,tests,maximumBound:31});


const W=B54.filter(x=>![121,376,378].includes(x)).concat(90,94),A=close(W),D=A.map((x,i)=>W.includes(x)?-1:i).filter(i=>i>=0),K=vect(A);if(A.length!==57||D.map(i=>A[i]).join()!=="24,26,88,92"||evalD(K.C,K.V,D,0)!==35)throw Error("positive control");
```
