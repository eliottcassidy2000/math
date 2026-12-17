# One-erasure-safe guards first come within two reports at prime 149

Keep the four thirteen-mark patterns on the {6,12} gap alphabet. Distinguish two questions: whether the **skipped sites remain guarded** after one odd prime is omitted, and whether the **template label remains identifiable** if one or more prime-residue reports are damaged. The [former has sharp least moduli 113# and 127#](https://github.com/eliottcassidy2000/math/blob/f393b8de9dcdb0c871d675a6fe20b84f8d0adb8b/research/heraclitus_gilbreath_thirteen_site_one_guard_erasure_sharp_crt_modulus.md); for ordinary one-hit guards, the [latter distance first drops to one at prime 53](https://github.com/eliottcassidy2000/math/blob/d8a8fbd7718e2f17439dc1b857325e34f8a4e86a/research/gilbreath-thirteen-site-guard-wheel-distance-six-two-one.md).

**Exact transition.** In the full prime wheel up to z, require all marks to avoid zero and every skipped even site to have two distinct odd guards. The first prime cutoff at which two differently labeled phases have distance **two** is **149**. For every larger cutoff the distance stays two. Thus wherever the robust phase set is nonempty below that threshold, the full report tolerates one wrong residue; from 149 on it tolerates a flagged erasure but can no longer correct one wrong residue. These concern phase vectors, not actual prime starts.

## Why a second changed report is forced

For any two distinct equal-size marked sets select an offset marked on one side and unmarked on the other. Every prime guarding it on the unmarked side must be a differing coordinate; otherwise the mark on the other side would be hit. Thus r-fold guarding gives mutual distance at least r. The outer patterns are already separated from every other label at the five primes 5,7,11,13,17, so only the middle pair can attain two here.

The middle templates differ only by 36 versus 60. Their respective mod-7 residues, 6 and 3, each guard the other one's omitted mark. In a distance-two pair the second differing prime d must consequently use −36 mod d and −60 mod d, respectively, to supply the missing second guards. These must be distinct and marked-admissible. Below 53 this leaves the eleven d values shown in the computation. Above 47 all choices for a large differing prime behave identically; there the two forced residues hit no common hole.

## A common double-cover calculation

There are 35 holes common to both templates. At 7 and d a common hole gets one credited guard if both sides hit it at least once on these two primes, otherwise zero. It cannot get two credited guards because the two residues at 7 are different. Every other prime has one shared residue avoiding the union of both marked lists and gives each of its hits simultaneously to both. Thus a common hole needs two shared hits less its credited ones.

For the shared primes up to 47, maximize the number of credited and shared hits, ignoring hit count above two. The replay uses two masks for holes hit at least once and at least twice. At each stage a subset of another legal hit mask can be dropped (both cost the same prime and only capped coverage matters). One upper bound on additional hits is the sum of remaining maximum mask sizes. Another gives a hole at most one remaining hit if it lies in only one remaining prime's option union, and at most two if it lies in at least two, capped again by its individual deficit. These bounds only prune, never reassign, legal hits.

| Second changed prime d | Minimum primes ≥53 required, including d if large |
|---:|---:|
| 11 | 23 |
| 13 | 21 |
| 17 | 22 |
| 19, 23, 29, 31, 37, 41, 43 | 21 |
| 47 | 20 |
| Any prime ≥53 | 20 |

The tail cost is exact because each prime ≥53 can hit any desired common hole without hitting a mark, but can hit at most one even site. With d small, the case d=47 leaves 20 missing shared hits. With d large, it leaves 19 missing shared hits plus the one reserved differing prime. In both cases the twentieth prime at least 53 is 149. The replay constructs both witnesses. At larger cutoffs append the same marked-admissible residue to both vectors.

More generally the middle pair shows the universal distance lower bound r is **eventually sharp for every r**. Use the obligatory report at 7 and r−1 further distinct primes ≥53 to hit the exchanged mark on each side. Use enough additional common primes to supply r hits to each of the 35 common holes. Thus one can make compositeness guards arbitrarily redundant without forcing a larger eventual label distance than the multiplicity itself. This separates guard redundancy from template diagnosis, as in the [distinct Mondrian read and constraint models](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md).

## Exact replay

```js

const T1=[0,6,12,24,30,42,54,60,66,72,84,90,96],T2=[0,6,12,24,30,36,42,54,66,72,84,90,96],P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47],H=[2,4,8,10,14,16,18,20,22,26,28,32,34,38,40,44,46,48,50,52,56,58,62,64,68,70,74,76,78,80,82,86,88,92,94];
const U=[...new Set(T1.concat(T2))];
const mod=(x,p)=>(x%p+p)%p;
const good=(T,p,r)=>T.every(x=>(x+r)%p);
const mask=(p,r)=>H.reduce((a,x,i)=>(r+x)%p===0?a|(1n<<BigInt(i)):a,0n);
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n};
const dsmall=P.filter(p=>p!==7&&mod(-36,p)!==mod(-60,p)&&good(T1,p,mod(-36,p))&&good(T2,p,mod(-60,p)));
function opts(p,rules=U){
 const A=new Map;for(let r=0;r<p;r++)if(good(rules,p,r))A.set(mask(p,r),r);
 const B=[...A].sort((a,b)=>pop(b[0])-pop(a[0]));
 return B.filter(([x],i)=>!B.slice(0,i).some(([y])=>(x&y)===x));
}

const F=(1n<<35n)-1n;
function solve(d){
 const ra=mod(-36,d),rb=mod(-60,d);
 const prefix=(mask(7,6)|mask(d,ra))&(mask(7,3)|mask(d,rb));
 const A=P.filter(p=>p!==7&&p!==d).map(p=>[p,opts(p)]).filter(([p,a])=>a.length);
 A.sort((x,y)=>(pop(y[1][0][0])-pop(x[1][0][0]))||x[1].length-y[1].length);
 const suffix=[[0n,0n]], sc=[0];
 for(let i=A.length-1;i>=0;i--){
  const o=A[i][1].reduce((a,[b])=>a|b,0n),[n,t]=suffix[0];
  suffix.unshift([n|o,t|(n&o)]);sc.unshift(sc[0]+pop(A[i][1][0][0]));
 }
 let best=-1,W=null,calls=0;
 const seen=A.map(()=>new Set());const w=[];
 function walk(i,O,D,n){
  calls++;
  if(n+sc[i]<=best)return;
  const [o,t]=suffix[i];
  if(n+pop(o&~D)+pop(t&~O)<=best)return;
  if(i===A.length){best=n;W={w:w.slice(),O:String(O),D:String(D)};return;}
  const key=O|(D<<35n),m=seen[i];
  if(m.has(key))return;if(m.size<40000)m.add(key);
  const [p,B]=A[i];
  const V=new Set();
  for(const [x,r] of B){
   const b=x&~D;if(V.has(b))continue;V.add(b);
   w.push([p,r]);walk(i+1,O|b,D|(O&b),n+pop(b));w.pop();
  }
 }
 walk(0,prefix,0n,pop(prefix));
 return {d,ra,rb,tail:70-best+(d>=53),best,calls,W};
}
const R=[...dsmall,53].map(solve);

if(R.map(x=>[x.d,x.tail].join(":")).join()!=="11:23,13:21,17:22,19:21,23:21,29:21,31:21,37:21,41:21,43:21,47:20,53:20")throw Error("tail table");
const large=[];for(let p=53;p<=149;p++)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))large.push(p);
for(const K of R.filter(x=>x.tail===20)){
 const {d,ra,rb,W}=K;
 const A=new Map(W.w),B=new Map(W.w);
 A.set(7,6);B.set(7,3);A.set(d,ra);B.set(d,rb);
 const O=BigInt(W.O),D=BigInt(W.D),tail=large.filter(p=>p!==d);
 let k=0;for(let j=0;j<H.length;j++){
  const b=1n<<BigInt(j),need=D&b?0:O&b?1:2;
  for(let i=0;i<need;i++){
   const p=tail[k++],r=mod(-H[j],p);A.set(p,r);B.set(p,r);
  }
 }
 if(k!==tail.length||A.size!==P.length+large.length||B.size!==A.size)throw Error("witness length");
 for(const [T,C] of [[T1,A],[T2,B]]){
  if(T.some(x=>[...C].some(([p,r])=>(x+r)%p===0)))throw Error("mark");
  if(Array.from({length:47},(_,i)=>2+2*i).filter(x=>!T.includes(x)).some(x=>[...C].filter(([p,r])=>(x+r)%p===0).length<2))throw Error("two guards");
 }
 if([...A].filter(([p,r])=>B.get(p)!==r).map(([p])=>p).sort((a,b)=>a-b).join()!==[7,d].join())throw Error("distance");
}

```
