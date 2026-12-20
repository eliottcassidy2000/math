# Certifying the row-110 seed with changes that die by row 16

On the first 262,144 prime half-gaps after 3, through prime 3,681,151, two reproducible independent two-value banks give exactly the same entire row from **depth 16** onward.

| Bank | Named positions at which the exact raw value is omitted |
|---|---:|
| Standard four-wide color band and parity (1 and 2 exact) | 22,487 |
| Custom named positive same-parity pair, offsets at most 6 | 40,370 |

Every combination of choices in a bank is included. These are two different observation menus: the second has custom two-value labels, not just the standard colors. In both cases the positions and the palettes were designed offline from the real tape; this is a verification result, not a claim that the bank can be designed without access to that tape or that all raw magnitudes can be replaced.

**Variable-lifetime separation.** Each selected edit at raw position j has a certified death time d_j: toggling it in the lowest-representative tape leaves every row-d_j cell unchanged. Require |i−j| > min(d_i,d_j) for any two selected edits. To verify an arbitrary completion, restore edits to their lower values in increasing order of death time. A row-d_j cone containing the current edit cannot touch an unrestored edit: their separation is greater than d_j. Earlier restored sites match the verifier's lower tape. Thus this restoration leaves that entire row unchanged; by determinism all later rows are unchanged. Restoring all edits proves coalescence by the largest d_j. This argument spends the smaller deadline, not the larger one, and does not count overlapping dormant cones as collisions.

**Finite replay.** For a candidate site and alternative, propagate only its local influence cone up to depth 16. Greedily retain by increasing death time (tie: smaller index); forbid the radius of the selected site only for later choices. The verifier checks each selected local identity from the lower endpoints and exact outside marks. All possible leading-wall cells at depths 0–15 are unaffected (the first permitted edit has index at least 16). The common row 110 has odd-index lane binary, even cap 2, and exactly two entries of height 2. The common whole row first becomes binary at **112**, and every earlier leading wall check passes. This supplies the seed for [the row-110 quota reduction](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md), without starting by assuming a binary lane.

The [deeper dying-patch certificate](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md) omits more standard-color sites when allowed to wait to depth 110; the useful distinctions here are the much earlier common row and the larger optional custom-pair bank. The [depth-six near-neighbor approach](https://github.com/eliottcassidy2000/math/blob/c934d3fa5875e20ffa3a9172137d5ef51dd90f8c/research/erdos-gilbreath-row110-early-coalescence-13909-coarse-gaps.md) provides a shorter-time comparison. The natural next test is the tradeoff curve between standard four-wide omissions and chosen coalescence depth, including multi-gap patches. No claim about new gaps beyond the prefix.

```js
const N=262144,S=new Uint8Array(3700000),P=[];
for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}
if(P.at(-1)!==3681151)throw Error(P.at(-1));
const G=Int16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);

const D=16,R=[G];for(let d=1;d<=D;d++){const z=new Int16Array(N-d),y=R[d-1];for(let i=0;i<z.length;i++)z[i]=Math.abs(y[i+1]-y[i]);R.push(z);}
const first=new Int16Array(N),cfirst=new Int16Array(N),alt=new Int16Array(N),calt=new Int16Array(N);
const a=new Int16Array(2*D+1),b=new Int16Array(2*D+1);
for(let j=D;j<N-D;j++){
 const x=G[j],l=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1), other=x<3?0:x===l?l+2:l;
 const trial=[other,x-2,x+2,x-4,x+4,x-6,x+6];
 for(let i=0;i<trial.length;i++){
  const y=trial[i];if(y<1||y===x||i>0&&y===other)continue;
  let d=0;for(let k=0;k<=2*D;k++)a[k]=G[j-D+k];a[D]=y;
  for(d=1;d<=D;d++){
   let same=true;
   for(let k=D-d;k<=D;k++){
    const v=(d&1)?a:b, w=(d&1)?b:a;
    const old=R[d-1]; const L=k===D-d?old[j-D+k]:v[k], H=k===D?old[j-D+k+1]:v[k+1];
    w[k]=Math.abs(H-L);if(w[k]!==R[d][j-D+k])same=false;
   }
   if(same)break;
  }
  if(d>D)continue;
  if(i===0){cfirst[j]=d;calt[j]=y;}
  if(!first[j]||d<first[j]){first[j]=d;alt[j]=y;}
  if(first[j]===1)break;
 }
}
function sel(depth,alt){
 const L=[],used=new Uint8Array(N),h=Array(D).fill(0);
 for(let d=1;d<=D;d++)for(let j=D;j<N-D;j++)if(depth[j]===d&&!used[j]){
  L.push([j,alt[j],d]);h[d-1]++;used.fill(1,j-d,j+d+1);
 }
 return {L,h,n:L.length};
}
const un=sel(first,alt),co=sel(cfirst,calt);
function verify(lo, marks, baseline){
 const seen=new Uint8Array(N);
 for(const [j,hi,d] of marks){
  if(j<D||j>=N-D||d<1||d>D||hi<=lo[j]||((hi^lo[j])&1)||seen[j])throw Error("mask");
  seen.fill(1,j-d,j+d+1);
  const a0=lo.slice(j-d,j+d+1),b0=a0.slice();b0[d]=hi;
  for(let t=1;t<=d;t++)for(let i=0;i<a0.length-t;i++){
   a0[i]=Math.abs(a0[i+1]-a0[i]);b0[i]=Math.abs(b0[i+1]-b0[i]);
  }
  for(let i=0;i<=d;i++)if(a0[i]!==b0[i])throw Error(["local",j,d]);
 }
 let a=lo.slice(),b=baseline.slice(),ok=[];
 for(let t=0;t<=128;t++){
  if(a[0]>1||b[0]>1)throw Error(["leading wall",t]);
  if(t>=D)for(let i=0;i<N-t;i++)if(a[i]!==b[i])throw Error(["coalescence",t,i]);
  if(t===110){let count=0;for(let i=0;i<N-t;i++){if(a[i]>2||(i%2===1&&a[i]>1))throw Error(["seed",i]);count+=+(a[i]===2);}if(count!==2)throw Error("seed count");}
  if(a.subarray(0,N-t).every(x=>x<=1))ok.push(t);
  for(let i=0;i<N-t-1;i++){a[i]=Math.abs(a[i+1]-a[i]);b[i]=Math.abs(b[i+1]-b[i]);}
 }
 if(ok[0]!==112)throw Error(ok[0]);
}
for(const B of [un,co]){
 const lo=G.slice(),M=B.L.map(([j,y,d])=>{lo[j]=Math.min(G[j],y);return [j,Math.max(G[j],y),d];});
 verify(lo,M,G);
}
if(un.L.length!==40370||co.L.length!==22487)throw Error("census");

```
