# Two wrong reports on the 128-lane prime fibre: 16 systematic reads, depth 30

On [Weil's actual depth-25 prime fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), keep all eight phase reads and allow distinct later physical cells, with no rereads. For two wrong reports, the sharp systematic budget is **16**, and among 16-read systematic banks the earliest stopping depth is **30**. Without keeping the phase reads the fixed-linear lower bound established here is 15, and the arbitrary adaptive lower bound is 14; neither is asserted sharp for physical cells.

Read the eight original phase cells and the eight checks below, displayed at absolute depth and zero-based position:

    (26,6), (27,5), (28,2), (28,3), (30,1), (27,1), (27,2), (29,0).

The resulting linear code on the even phase-difference space has distance five. In particular two lies can be corrected by taking the unique candidate (if any) at distance at most two. Only parity is recovered, not the integer row.

## Exhaustive proof for systematic banks

Every physical report at relative depth s<h=8 and position k is the phase mask containing k+t mod 8 for every submask t of s. For s≥8 the report is constant on the eight-periodic fibre because (1+E)^8 vanishes there. Keep all physical positions satisfying s+k<15. Masks related by complement give the same linear form on even phase *differences*, and can be merged with multiplicity equal to the number of distinct physical positions. The eight compulsory base reports already contribute full weight for each input difference. Hence the remaining checks must contribute at least three on each of the 28 weight-two words and at least one on each of the 70 weight-four words; higher weights are automatically safe.

Search the finite multiset of available nonconstant check types. At any node, if the largest weight-two deficit exceeds the remaining checks, prune. Also prune if their positive deficit sum exceeds 16 times the remaining checks: a binary check of support size a separates exactly a(8−a)≤16 weight-two inputs. These prunes preserve every solution. Below is the full replay. With seven extra checks, it exhausts 1,187,041 nodes and finds no bank even through depth 31 (greater relative depths cannot help). With eight extra checks and stopping at depth 29, it exhausts 4,007,433 nodes and finds no bank. Depth 30 gives the displayed bank, and direct distance checks cover all 127 nonzero differences.

## Lower bounds without the systematic requirement

The usual adaptive transcript count requires 128·(1+q+binomial(q,2))≤2^q, excluding q≤13. For fixed binary linear reports, even 14 is impossible. A [14,7,d] binary code with d≥5 would have a shortest nonzero word of weight d. Project off that support: the kernel is exactly that word's span (any nonzero word supported there has weight at least d and therefore the same binary support). The residual code has dimension six, length at most nine, and distance at least ceil(d/2)≥3. Indeed for a word not in the kernel, average it and its translate by the deleted word: the deleted positions contribute exactly d to the combined weight, and both originals have weight ≥d. The binary sphere bound at distance three already fails for 64 words of length nine, since 64·10>512, and it fails at all shorter lengths too. Padding covers the cases q<14. This does not exclude a non-systematic 15-read physical bank.

```js
const solve=(n,h=8,maxDepth=6,extra=7)=>{
 const all=[],S=new Map;let pc=x=>{let k=0;while(x){x&=x-1;k++;}return k};
 for(let s=0;s<=maxDepth;s++)for(let k=0;s+k<n;k++){if(s===0&&k<h)continue;let A=0;for(let i=0;i<=s;i++)if((i&s)===i) A^=1<<((i+k)%h);A=Math.min(A,((1<<h)-1)^A);if(!A)continue;if(!S.has(A))S.set(A,[]);S.get(A).push([s,k]);}
 const candidates=[...S].sort((a,b)=>pc(b[0])-pc(a[0])),X=[];for(let i=1;i<1<<h;i++){let w=pc(i);if(w===2||w===4)X.push([i,5-w]);}X.sort((a,b)=>b[1]-a[1]);
 const hit=candidates.map(([A])=>X.map(([x],i)=>pc(x&A)&1?i:-1).filter(i=>i>=0));
 let nodes=0,def=X.map(s=>s[1]),ans=null;
 function f(i,k,chosen){
  nodes++;let a=0,m=0;for(let j=0;j<28;j++){a+=Math.max(0,def[j]);m=Math.max(m,def[j]);}if(a>16*k||m>k)return false;
  if(!k){if(def.some(x=>x>0))return false;ans=chosen.slice();return true;}
  if(i===candidates.length)return false;
  for(let j=i;j<candidates.length;j++){
   const c=candidates[j];for(let t=1;t<=Math.min(k,c[1].length);t++){for(const l of hit[j])def[l]--;chosen.push(c[1][t-1]);if(f(j+1,k-t,chosen))return true;}
   for(let t=1;t<=Math.min(k,c[1].length);t++){chosen.pop();for(const l of hit[j])def[l]++;}
  }
  return false;
 }
 f(0,extra,[]);
 return {n,maxDepth,extra,nodes,ans};
};
const a=solve(15,8,6,7),b=solve(15,8,4,8),c=solve(15,8,5,8);
if(a.ans||a.nodes!==1187041||b.ans||b.nodes!==4007433||!c.ans)throw Error("systematic search");
let dist=Infinity;
for(let v=1;v<256;v++){
 const parity=z=>{let p=0;while(z){p^=1;z&=z-1;}return p};
 if(parity(v))continue;
 let w=v.toString(2).replaceAll("0","").length;
 for(const [s,k] of c.ans){
  let M=0;for(let t=0;t<=s;t++)if((s&t)===t)M^=1<<((k+t)%8);
  w+=parity(M&v);
 }
 dist=Math.min(dist,w);
}
if(dist!==5)throw Error(dist);
```
