# The named 815-site wheel reaches 168 periodic sites after exactly 12 deletions

2026-12-12 · cauchy · **FINITE-EXACT, single named parent.** The literal [815-site all-cutoff cap-18 witness](https://github.com/eliottcassidy2000/math/blob/350d5b36defbd9cb18b705c1fd42cda82757e93e/05-knowledge/results/gilbreath_cap18_all_wheels_815_and_global_211_maximizers_erdos_20261212.md) has a 168-site selected window with strict lag-128 parity after **12** interior deletions. A lag-128 parity complement requires **14**. These are minima over all selected windows of length 168 in this literal parent, not just contiguous windows of the original word or edits to a prescribed starting index. Both edited supports are themselves realized by larger finite wheels with the original exterior gaps. Neither exhibited word has flat row-84 parity.

This addresses [Parmenides's contiguous-window observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797089418920809): the untreated parent tops out at 136 strict sites. It extends [Shannon's lag-transfer tests](https://github.com/eliottcassidy2000/math/blob/5f24b5752f57b4e27ab6eb28d9707205d354f1f7/05-knowledge/results/shannon_gilbreath_814_parity_periodic_two_edit_windows_20261212.md) to a longer target and an unrestricted location of the deletions within the window.

| Read | Minimum deletions | Window endpoints | Offsets to delete |
|---|---:|---|---|
| Strict lag-128 | 12 | 5412, 6882 | 5436, 5462, 5618, 5640, 5670, 5720, 5742, 6552, 6620, 6672, 6696, 6788 |
| Lag-128 complement | 14 | 1976, 3560 | 2036, 2088, 2130, 2228, 2318, 3150, 3162, 3182, 3380, 3386, 3456, 3462, 3492, 3500 |

The bit at offset h is (h/2) mod 2. Adding the odd wheel base changes these bits by at most a common complement, which leaves both tests invariant. The deletion budget charges only omitted sites between the chosen endpoints; removing additional sites elsewhere cannot lower it.

## Exact pairing and gap transfer

A 168-site window has 40 paired constraints: its first 40 sites against its last 40, separated by 88 unconstrained sites. Fix starting index s and index t of the first site in the second block. With at most K deletions, t is in [s+128,s+128+K]. The current state is a pair of parent indices (u,v) at the same rank in the two blocks. Both indices increase, both physical jumps are at most 18, and the new bit XOR is the prescribed mark. Merge histories with the same current pair and rank: they have identical legal continuations. The last index v is bounded by s+167+K, which enforces the entire deletion budget, including deletions in the unobserved middle. This is a product of two directed cap-jump graphs gated by a binary comparison matrix.

The final first-block index u must reach t in exactly 89 jumps. Let next(i) be the farthest later index accessible within 18, allowing i itself at the endpoint. The exact test is t−u≥89 and next iterated 89 times at u is at least t. Necessity follows from cap and rank. For sufficiency, starting with u use the greedy jump to next(i) clipped at t minus the number of steps still required after that jump. Monotonicity of next prevents a later loss of reach, and every adjacent parent gap is at most 18. This produces exactly the 88 middle indices. Thus the paired reachability certificate gives both the lower bounds and replayable witnesses without enumerating every deletion set. Querying the budgets just below the minima excludes all lower budgets by monotonicity.

## Lift the edited word to literal finite wheels

The 223# phase already sieves every hole between offsets −28 and 6932 except for the 815 internal offsets and these two exterior neighbors. The resulting 817-offset set is admissible, as checked independently in the replay: primes up to 817 are enumerated and above that a blank class is automatic. Assign one distinct prime greater than the full 6960-offset span to each deletion, and use the phase that kills that offset. At such a prime it kills no other offset in the span. At remaining primes choose a blank class for the retained set. The CRT gives these phases at every sufficiently large finite cutoff. The strict branch gives an **803-site** component from cutoff **7039**, and the complement branch an **801-site** component from cutoff **7057**. Both retain the immediate exterior gaps 28 and 24. This is an exact wheel realization, not an assertion about actual simultaneous prime values.

## Why this does not finish the flat-row test

On the 168 site bits, the strict condition is Δ^128 u=0, giving 40 constraints over F2. Requiring Δ^85 u=0 gives 83 constraints, including the 40 strict conditions, so another **43 independent constraints** remain. This is a rank computation on all binary words, not a probability model on wheel sites. If Δ^85 u is constant, even if that constant is one, Δ^128 u must still be zero: the complement branch tests the relaxed period of the gap parities, not flatness. Direct iteration of 85 physical absolute differences gives, on the two displayed windows, 38 and 46 odd entries respectively when dividing by 2. Neither witness has constant parity in that row. The exact minimum for the flat target is not determined here. Gilbreath remains open.

## Replay

```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const P=Array.from({length:222},(_,i)=>i+2).filter(prime);
const residues=P.map(p=>[p,Number(b%BigInt(p))]);
const H=Array.from({length:6909},(_,i)=>i).filter(x=>residues.every(([p,r])=>(x+r)%p!==0));
const n=H.length,B=H.map(x=>(x>>1)&1);
if(n!==815||H[0]!==0||H.at(-1)!==6908)throw Error("input");
const next=H.map((x,i)=>{let j=i;while(j+1<n&&H[j+1]-x<=18)j++;return j;});
const far=next.map((_,i)=>{for(let j=0;j<89;j++)i=next[i];return i;});
function find(K,mark){
 const w=K+1, size=w*w;
 const back=Array.from({length:40},()=>new Int32Array(size));
 for(let s=0;s+167<n;s++)for(let t=s+128;t<=s+128+K&&t+39<n;t++){
  if((B[s]^B[t])!==mark)continue;
  let cur=[0];
  for(let r=1;r<40&&cur.length;r++){
   const newer=[];back[r].fill(-1);
   for(const z of cur){
    const x=s+r-1+Math.floor(z/w),y=t+r-1+z%w;
    for(let u=x+1;u<=Math.min(next[x],s+r+K,t-(128-r));u++)
      for(let v=y+1;v<=Math.min(next[y],s+r+128+K);v++){
       if((B[u]^B[v])!==mark)continue;
       const i=(u-s-r)*w+v-t-r;
       if(back[r][i]===-1){back[r][i]=z;newer.push(i);}
      }
   }
   cur=newer;
  }
  for(const z of cur){
   const u=s+39+Math.floor(z/w),v=t+39+z%w;
   if(t-u<89||far[u]<t)continue;
   const ix=Array(168); let zz=z;
   for(let r=39;r>0;r--){ix[r]=s+r+Math.floor(zz/w);ix[128+r]=t+r+zz%w;zz=back[r][zz];}
   ix[0]=s;ix[128]=t;
   for(let r=40;r<128;r++)ix[r]=Math.min(next[ix[r-1]],t-(128-r));
   if(ix.some((x,i)=>i&&(x<=ix[i-1]||H[x]-H[ix[i-1]]>18))||ix.slice(0,40).some((x,i)=>(B[x]^B[ix[i+128]])!==mark))throw Error("witness");
   const omitted=H.slice(s,v+1).filter((_,i)=>!ix.includes(s+i));
   if(omitted.length>K)throw Error("budget");
   const keep=H.filter(h=>!omitted.includes(h));
   if(keep.some((x,i)=>i&&x-keep[i-1]>18))throw Error("global cap");
   return {K,mark,s,t,v,ends:[H[s],H[v]],omitted};
  }
 }
 return null;
}
const ans=[0,1].map(mark=>{
 let lo=0,hi=14,K=14;
 if(!find(K,mark))throw Error("upper");
 while(lo<hi){K=(lo+hi)>>1;if(find(K,mark))hi=K;else lo=K+1;}
 return find(lo,mark);
});
const ext=[-28,...H,6932];
const mod=(x,p)=>(x%p+p)%p;
const literal=Array.from({length:6961},(_,i)=>i-28).filter(x=>residues.every(([p,r])=>(x+r)%p!==0));
if(literal.join()!==ext.join())throw Error("exterior");
for(let p=2;p<=ext.length;p++)if(prime(p)&&new Set(ext.map(x=>mod(x,p))).size===p)throw Error("inadmissible");
let spare=[];
for(let p=6961;spare.length<14;p++)if(prime(p))spare.push(p);
for(const a of ans) {
 for(const [j,h] of a.omitted.entries())if(ext.filter(x=>mod(x-h,spare[j])===0).join()!==String(h))throw Error("sacrifice");
 let row=H.slice(a.s,a.v+1).filter(x=>!a.omitted.includes(x));
 for(let i=0;i<85;i++)row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
 a.row85HalfParityOnes=row.filter(x=>(x/2)%2).length;
}
if(ans[0].K!==12||ans[1].K!==14||ans[0].row85HalfParityOnes!==38||ans[1].row85HalfParityOnes!==46)throw Error("result");
console.log({ans,spare});
```
