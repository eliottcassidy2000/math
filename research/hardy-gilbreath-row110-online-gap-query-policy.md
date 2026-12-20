# An online raw-gap query policy for the exact row-110 seed

The large supplied-mask certificates, including [Euclid's 54,920-gap bank](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md), distinguish a verifier's reads from the exact tape used to design the mask. Here the **policy that chooses the mask** sees only the coarse colors and the exact queries it actually makes.

On the first 262,144 prime half-gaps after 3, the exact queries total **200,024**. The coarse colors fix another **49,779** small heights, and **12,341** heights remain genuinely unqueried even during acquisition. Every one of their independent binary choices gives the identical entire row from depth 24 on, maintains the earlier left wall, and gives the odd-slot binary lane and even-slot cap 2 on row 110. The exact common row is fully binary by 112. No optimality claim.

## Query rule and proof

A color 1 or 2 gives the height exactly. Otherwise a four-wide band beginning at 3,7,11,… and parity specify two values. Take their lower member as provisional. Scan left to right. When visiting an unresolved site i, try t=1 through 24: expose the site i+t if it exists and is not already known, and compare both center values on the local window [i−t,i+t] (clipped at the endpoints). Stop if the difference dies at depth t and both alternatives pass any touched earlier wall entry. If no attempt succeeds, query i itself.

All sites to the left are now exact or deliberately kept at the lower representative of an earlier certified band; all required sites to the right are explicitly queried (or already determined by their colors). Once i is omitted with lifetime t, the next candidate is beyond i+t. Active cones of earlier and later omissions cannot enter the same update before the earlier one dies, by the [variable separation lemma](https://github.com/eliottcassidy2000/math/blob/1ff6e1ceee4b6a05f2f65dd8d37dad2e915cdf61/research/hardy-gilbreath-row110-variable-cone-erasure.md). The acquisition does not query the eventually omitted sites, and a separate canonical-reference check below confirms all omissions without giving their true values to the checker.

The initial sieve is a replay data source. The algorithm's oracle reads are only those made through `read`; no code in `acquire` otherwise uses a raw magnitude except to form the color. This is a bounded seed certificate, not an argument for unbounded renewal.

```js
const N=262144,S=new Uint8Array(4000001),P=[];
for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1}
if(P.length!==N+2)throw Error("sieve");
const g=Uint16Array.from(P.slice(2),(p,i)=>(p-P[i+1])/2);

function acquire(T){
 const lower=x=>x<3?x:x-(((x-3)&2)?2:0);
 const base=Int16Array.from(g,lower),known=Uint8Array.from(g,x=>+(x<3)),erased=[];
 let reads=0,attempt=0;
 function read(j){if(j<N&&!known[j]){known[j]=1;base[j]=g[j];reads++;}}
 function test(i,t){
  const lo=Math.max(0,i-t),hi=Math.min(N-1,i+t);
  let l=base.slice(lo,hi+1),r=l.slice();r[i-lo]+=2;
  for(let k=0;k<=t;k++){
   if(lo===0&&Math.max(l[0],r[0])>1)return -1;
   if(k===t)return l.every((x,j)=>x===r[j])?1:0;
   l=l.slice(1).map((x,j)=>Math.abs(x-l[j]));r=r.slice(1).map((x,j)=>Math.abs(x-r[j]));
  }
 }
 for(let i=0;i<N;i++)if(!known[i]){
  attempt++;let d=0;
  for(let t=1;t<=T;t++){read(i+t);const v=test(i,t);if(v){if(v===1)d=t;break;}}
  if(d){known[i]=1;erased.push([i,d]);}else read(i);
 }
 return {T,reads,attempt,erased};
}
const acquisition=acquire(24),bank=acquisition.erased;
if(acquisition.reads!==200024||bank.length!==12341)throw Error("acquisition");
const fromColor=(x)=>x<3?x:x-(((x-3)&2)?2:0);
const deadlines=new Uint8Array(N);for(const [i,t] of bank)deadlines[i]=t;
for(const [i,t] of bank)for(let j=i+1;j<=i+t&&j<N;j++)if(deadlines[j]>=j-i)throw Error("overlap");
const proposed=deadlines;
let read=0,attempt=0,omitted=0;
const take=i=>{read++;return g[i]};
const base=Int16Array.from(g,(x,i)=>x<3?x:proposed[i]?fromColor(x):take(i));
function check(i){ const H=deadlines[i];
 const lo=Math.max(0,i-H),hi=Math.min(N-1,i+H);
 let l=Array.from(base.slice(lo,hi+1)),r=l.slice();r[i-lo]+=2;
 for(let t=0;t<=H;t++){
  if(lo===0 && Math.max(l[0],r[0])>1)return false;
  if(t===H){if(i+H>=N){const keep=Math.max(0,Math.min(i,N-1-H)-lo+1);l=l.slice(0,keep);r=r.slice(0,keep);}return l.every((x,j)=>x===r[j]);}
  l=l.slice(1).map((x,j)=>Math.abs(x-l[j]));
  r=r.slice(1).map((x,j)=>Math.abs(x-r[j]));
 }
}
for(let i=0;i<N;i++)if(proposed[i]){
 attempt++;if(check(i))omitted++;else throw Error(['unverified',i]);
}
let l=base,h=new Int16Array(N),lane=null;
for(let depth=0;depth<=128;depth++){
 if(l[0]>1)throw Error(["wall",depth,l[0]]);
 if(depth===110){
  lane=[0,0];for(let i=0;i<N-depth;i++)lane[i&1]=Math.max(lane[i&1],l[i]);
 }
 if(depth===112||depth===128){
  for(let i=0;i<N-depth;i++)if(l[i]>1)throw Error("deadline");
  if(depth===128) break;
 }
 for(let i=0;i<N-depth-1;i++)h[i]=Math.abs(l[i]-l[i+1]);[l,h]=[h,l];
}
const nColorOnly=g.filter(x=>x<3).length;
console.log({N,prime:P.at(-1),attempt,omitted,read,nColorOnly,lane});

```
