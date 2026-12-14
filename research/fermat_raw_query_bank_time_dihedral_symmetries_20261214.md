# Raw Fermat query symmetry: exact first-slot orbit reduction

For the settled two-prime phase observer, take local indices i=(n−8) mod 1260 and j=(n−8) mod 64, with i=j mod 4. Consider time-dihedral transformations acting on each local index as a rotation or reflection. A transformation is a query symmetry if it respects compatibility and permutes all raw query partitions, allowing a swap of answer labels. **The exact group within this time-dihedral model is C₁₀₅ × C₁₆**, acting by shifts of twelve at 2521 and of four at 274177 independently. There are **24+17,136=17,160 nonconstant first-slot orbit representatives**, rather than 276,696. The reduction applies to a search with *all* raw slots available, not an arbitrary punctured 31-slot inventory. It does not settle the 19-read question.

This is a companion to the [factorized lie ledger](https://github.com/eliottcassidy2000/math/commit/294f8a399d9fd25a4ad7f4dff8a51a83a017f1cf) and the [19-question product relaxation](https://github.com/eliottcassidy2000/math/blob/3550f81198995facd9707376db3958a098706627/research/fermat_phase_19_product_relaxation_and_raw_slot_obstruction_20261214.md). The [original near-square phase analysis](https://github.com/eliottcassidy2000/math/commit/4e7dcbeef27473d653aa21c3dbd45dedf2fb5b94) supplies the multiplicative orders and the distinction between raw bit slots and complete masks.

## Local groups and the shared residue

A raw reading is the square-including-zero bit of ((a+1)+Ck)²−(a²+1), where a=2^(2^(n−1)) and C=2^(2n+3).

- At 2521, a is unchanged by a shift of 12: the exponent is settled mod 4 and 2¹²=1 mod 315. The shift is therefore implemented on raw slot k by multiplying it by 4¹², whose order is 105. The replay normalizes every local column by XOR with its first bit (so complements are identical). For each smaller candidate cyclic generator 1,2,3,4,6, the shifted column for slot 1 is absent. The same slot is absent for every reflection i↦t−i, t=0,...,11. Since shifts by 12 are already symmetries, these are exhaustive tests for local cyclic and reflection symmetries. They do not rule out arbitrary non-dihedral permutations.
- At 274177, a=1. Write q(X)=X²+4X+2, with X=Ck. Every shift of index is implemented by multiplying k by the corresponding power of four. For a reflection j↦t−j, pass to k'=2/(C₀²4^t k) when k≠0, where C₀=2¹⁹. This uses q(2/X)=2q(X)/X² and the fact that 2 is a square; it also preserves zeros. Slot zero is constant and stays fixed. Thus all local time-dihedral maps are symmetries there.

In the joint model, the small prime can only use shifts of twelve, so it fixes the shared residue mod four. A large-prime reflection cannot fix all four residues; its only allowed rotations are shifts of four. Independent allowed shifts combine to a CRT shift, giving the stated product group. Each factor can be used without changing any queries at the other prime. In a decision tree where the opponent has made up to one wrong reply, an answer-label flip simply swaps the two children, so the symmetry reduction is valid for the lie budget as well. One can in particular normalize the first query at either prime while no query has yet been asked there, even if the other prime has already been queried.

Both local raw column families are injective even after identification with complements, as the replay checks. No nonconstant slot at either prime is a test only of the shared residue: such a slot would be fixed under the allowed local rotation, but multiplication by 4¹² or 256 fixes no nonzero field element and the normalized columns are injective. A query at one prime could agree (up to answer flip) with a query at the other only if both depend solely on that residue. Hence the nonconstant global inventory really has 2520+274176 distinct partitions. Every small-prime orbit has length 105 and every large-prime orbit length 16. The two constant slots can be discarded in a worst-case search: their known truthful branch gives no information.

As a smaller application of the large-prime reflection, the two length-16 orbits that attain the earlier quotient-only error minimum ten, represented by 11887 and 33676, are exchanged by j↦3−j. This reflection permutes the 16 consecutive blocks of four and reverses each block. It is a local metric symmetry, *not* a joint raw-query symmetry.

## Exact replay

```js
function pp(a,n,p){let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function analyze(){
 const p=2521,L=1260,sq=new Uint8Array(p);
 for(let u=0;u<p;u++)sq[u*u%p]=1;
 const M=Array.from({length:p},()=>new Uint8Array(L));
 for(let i=0;i<L;i++){
  let n=8+i,a=pp(2,pp(2,n-1,1260),p),C=pp(2,2*n+3,p),F=(a*a+1)%p;
  for(let k=0,x=(a+1)%p;k<p;k++){M[k][i]=sq[(x*x-F+p)%p];x+=C;if(x>=p)x-=p;}
 }
 const sig=(m,t=0,sgn=1)=>{
  let raw="",c=m[t];for(let i=0,j=t;i<L;i++){raw+=m[j]===c?"0":"1";j+=sgn;if(j<0)j+=L;else if(j>=L)j-=L;}
  return raw;
 };
 const A=new Set(M.map(m=>sig(m)));
 const shifts=[1,2,3,4,6].map(t=>[t,M.findIndex(m=>!A.has(sig(m,t,1)))]);
 const refs=Array.from({length:12},(_,t)=>[t,M.findIndex(m=>!A.has(sig(m,t,-1)))]);
 return {size:A.size,shifts,refs};
}
function largeSignatures(){
 const p=274177,sq=new Uint8Array(p),lo=new Uint32Array(p),hi=new Uint32Array(p);
 for(let x=0;x<p;x++)sq[x*x%p]=1;
 for(let i=0,C=2**19%p;i<64;i++,C=4*C%p){
   for(let k=0,y=2;k<p;k++){if(sq[(y*y-2+p)%p])(i<32?lo:hi)[k]|=1<<(i&31);y+=C;if(y>=p)y-=p;}
 }
 const S=new Map();let invDist=0;
 for(let k=0;k<p;k++){
  let l=lo[k],h=hi[k],s=l&1;
  if(s){l=~l>>>0;h=~h>>>0;}
  let sig=l+","+h;S.set(sig,(S.get(sig)||0)+1);
 }
 const mult={};for(const a of S.values())mult[a]=(mult[a]||0)+1;
 return {distinct:S.size,mult};
}
const a=analyze(),b=largeSignatures();
if(a.size!==2521||a.shifts.some(([t,k])=>k!==1)||a.refs.some(([t,k])=>k!==1)||
 b.distinct!==274177||b.mult[1]!==274177)throw Error("column census");
const p=274177;
let x=pp(2,128-43,p)*pp(11887,p-2,p)%p, orbit=[];
for(let j=0;j<16;j++){orbit.push(x);x=x*256%p;}
if(Math.min(...orbit)!==33676)throw Error("reflection witness");
console.log(a,b);
```

## Addendum: the full unmarked observer has no other row symmetries

The time-dihedral qualifier is unnecessary for the **row action**, even if the two primes' slots are not labeled separately and answer flips are allowed. Use Hamming distance of whole response rows, which is invariant under every slot permutation and answer flip. Any two rows with the same large-prime phase differ in at most 2521 positions. Different large-prime phases differ in at least **136,722** positions just on their large-prime slots (replay below). Thus distance at most 2521 intrinsically partitions the global rows into their 64 large-prime classes. A nonconstant column is a large-prime column exactly when it is constant on each such class: the only alternative would be a small-prime column depending on the residue alone, which was excluded above. Hence every row symmetry preserves both banks, and induces a permutation of each local phase set. Ignore the interchangeable constant columns.

The large row-distance relation 137,152 is exactly the 64-cycle, as in [Erdős's local reconstruction](https://github.com/eliottcassidy2000/math/blob/d7c713fcfe8bfd8f3b9ee7d95b350c17b11dfc62/research/fermat_phase_large_probe_dihedral_slot_orbits_erdos_20261214.md). Here is the complementary small-bank rigidity proof. The 1260 small-prime rows have exactly twelve distance histograms, distinguishing their residues mod 12. Write a small index as r+12a with a mod 105. In class 0, distance 1212 selects a cycle with steps ±16, coprime to 105. Compose with a known shift by twelve to fix a=0. The only remaining possibilities on class 0 are identity or a↦−a.

From each class-0 row, distance 1220 to class 1 picks one row, at offset 70 in the a coordinate. Thus the possible reflection would act as b↦140−b on class 1. That is impossible: the Hamming distances from class-0 index a=0 to class-1 indices b=0 and b=35 are 1242 and 1260. So class 0 is fixed pointwise. Every class 1 through 10 has a named unique-distance matching from class 0; one from class 1 reaches class 11. These propagate pointwise fixation everywhere. Now the small-bank action fixes mod 4, so the large cycle may rotate only by multiples of four and cannot reflect. This proves that the entire row automorphism group of the unmarked response table is exactly C₁₀₅ × C₁₆, even without assuming time-dihedral maps.

```js
function pp(a,n,p){let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
function smallD(){
 const p=2521,L=1260,sq=new Uint8Array(p);for(let a=0;a<p;a++)sq[a*a%p]=1;
 const W=Array.from({length:L},(_,i)=>{const n=8+i,a=pp(2,pp(2,n-1,1260),p),C=pp(2,2*n+3,p),F=(a*a+1)%p,R=new Uint32Array(79);
 for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x-F+p)%p])R[k>>5]|=1<<(k&31);x+=C;if(x>=p)x-=p;}return R;});
 function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
 return W.slice(0,12).map(ww=>W.map(v=>v.reduce((s,b,k)=>s+pop(b^ww[k]),0)));
}
function largeRowDistances(){
 const p=274177,sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const row=k=>{const W=new Uint32Array(Math.ceil(p/32));let x=2;for(let i=0;i<p;i++){if(sq[(x*x-2+p)%p])W[i>>5]|=1<<(i&31);x+=k;if(x>=p)x-=p;}return W;};
 function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
 const base=row(1),ds=[];for(let j=0,k=1;j<64;j++,k=k*4%p)ds.push(row(k).reduce((s,a,i)=>s+pop(a^base[i]),0));return ds;
}
const H=smallD(),DL=largeRowDistances();
function fail(x){if(!x)throw Error("metric rigidity");}
fail(Math.min(...DL.slice(1))===136722 && String(DL.flatMap((x,i)=>x===137152?[i]:[]))==="1,63");
const hist=row=>JSON.stringify(row.reduce((m,x)=>{m[x]=(m[x]||0)+1;return m;},{}));
fail(new Set(H.map(hist)).size===12 && H.every((r,a)=>r.every((d,b)=>(d===0)===(a===b))));
const slices=(a,b)=>H[a].filter((_,j)=>j%12===b);
const find=(a,b,h)=>slices(a,b).flatMap((d,i)=>d===h?[i]:[]);
fail(String(find(0,0,1212))==="16,89");
const dist=[1220,1211,1213,1214,1219,1222,1213,1213,1213,1215];
fail(dist.every((x,j)=>find(0,j+1,x).length===1) && String(find(0,1,1220))==="70");
fail(slices(0,1)[0]===1242 && slices(0,1)[35]===1260 && String(find(1,11,1221))==="93");
```
