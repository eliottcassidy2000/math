# Two batches of quartic alias reads: exact erasure budget and a majority scheme for lies

The [eight-owner certificate](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) has 15 phases per owner, with disjoint owner supports. [Fixed and fully sequential budgets](https://github.com/eliottcassidy2000/math/blob/881ac6e91dd0b6187c79650646164c127def995e/research/gilbreath-quartic-alias-intercept-noisy-adaptive-exact-budget.md) are known. Here a batch is chosen before any reports in that batch are seen; only one change of plan is permitted. No phase may be reread.

For erasures alone, the exact two-batch budgets for s=0,…,14 are
```
8, 9, 10, 12, 14, 17, 20, 24, 26, 28, 31, 34, 37, 40, 42.
```
Thus three erasures are the first strict separation: 12 with two batches versus 11 fully adaptive; at fourteen erasures the costs are 42 versus 22. For any number of lies and at most one erasure, two batches already attain the fully adaptive optimum. For larger mixed fault counts we give an upper bound, not an optimal two-batch formula.

## Exact erasure calculation

Let a_i be the number of first-batch reads from the i-th owner witness bank. Any genuine rejection establishes illegality in an erasure-only model. On an all-pass-or-erased transcript, an owner remains possible iff all a_i of its first-batch reads were erased. If the possible set is J and exactly A=∑_(i∈J)a_i erasures were spent, there must be s−A+1 additional reads per i∈J to separate the singleton owner conflict from legality. The supports for these singleton conflicts are disjoint. Extra off-bank first reads cannot help this lower bound: an adversary answers all of them pass. Conversely, taking those second reads is sufficient, because every illegal marking completely rejects at least one owner bank; opposite requests completely reject both of their associated banks. Extra erasures already spent can only make the required second batch smaller. No bank runs out because a_i+s−A+1≤s+1≤15.

Fix a first-batch total S and sort the a_i. For any cardinality j the worst compatible set has the j smallest counts. For fixed S the balanced vector of eight counts (differing by at most one) maximizes every smallest-j prefix sum, by transferring one read from a larger to a smaller entry until balanced. Maximizing these sums can only shrink the worst cost, since infeasible sets have prefix sum above s. If S=8b+r with 0≤r<8, the exact budget is consequently
```
min_(0≤S≤120) [ S + max_(0≤j≤8, jb+max(0,j−8+r)≤s)
                       j(s+1−jb−max(0,j−8+r)) ].
```
This small minimization is exact even when the marking is not minimal. Example: at s=3 one read per owner leaves a worst-case second batch of four reads (two erased banks with two tests each).

## Several lies, two batches

The clean-bank fact needed here is stronger than disjoint **singleton** supports. Exactly 13 of the 15 witness phases of each owner i reject a marking **iff** it contains the owner conflict i or the opposite-request conflict involving i. For a witness with those conflicts, write their two requested-bit positions as v,w and the original owner bit as d. The maximal markings avoiding both conflicts are the full set minus v, and the full set minus both d and w. Checking both for acceptance is therefore necessary and sufficient for a phase to be clean. The replay confirms 13 clean phases per owner. The remaining two phases may reject larger markings in additional ways.

Allow e wrong reports and s erasures with 2e+s+1≤15. Put a=floor(s/2), and first read r=e+1+a clean phases in each bank. Reject if there are more than e reported rejections. Otherwise, at most one entire bank can actually reject: two true banks would give at least 2r−e−s>e visible rejections. As first-batch reads are clean, the true first-batch transcript either is all pass or comes from exactly one whole rejecting bank.

Write U for the total reported rejections in batch one, S₀ for its number of erasures, and u_i,t_i for the corresponding owner-i counts. The cost in wrong reports of explaining that transcript by owner i alone is r−t_i+U−2u_i. Compatibility requires 2u_i+t_i≥U+a+1. Two compatible banks would require S₀≥2a+2, impossible. If there is no compatible bank, accept. Otherwise test only the one candidate, with
```
(e−U) + [e−(r−t_i+U−2u_i)] + (s−S₀) + 1
```
fresh owner-i witnesses. This is one more than the total remaining error allowances under the two competing truths plus all remaining erasures. Thus the two truths cannot have the same second-batch reports. The number is at most e+s−a, and the total number of phases from the one tested bank never exceeds 2e+s+1. These second-batch witnesses need not be clean: a confirmed candidate alone rejects each one, and legality passes them all.

The upper bound is 8(e+1)+e+s+7 floor(s/2). At s=0 or 1 this is exactly the fully sequential lower bound, hence optimal. At e=0 the earlier exact formula is sharper once three or more erasures are permitted. None of these read budgets tests actual primality or the Gilbreath wall.

## Exact bank and budget replay

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");
const masks=[];
for(let b=0;b<2145;b++){
 const L=shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]);
 const ok=f=>L.some(m=>(m&f)===f);
 if(!legal.every(ok))throw Error("legal marking");
 const h=tests.reduce((x,f,i)=>ok(f)?x:x|1<<i,0), owners=h&255;
 if(owners&&(owners&(owners-1)))throw Error("two simultaneous owner conflicts");
 if(owners&& h!==(owners|1<<(8+((31-Math.clz32(owners))%4))))throw Error("paired conflict");
 masks.push(h);
}
const B=[86,88,92,94,146,148,152,154];
if(B.reduce((m,b)=>m|masks[b],0)!==4095||
 D.map((_,i)=>masks.filter(m=>m>>i&1).length).join()!=="15,15,15,15,15,15,15,15")
 throw Error("certificate");


const F=65535,clean=Array.from({length:8},()=>[]);
for(let b=0;b<2145;b++){
 const o=masks[b]&255;if(!o)continue;
 const i=31-Math.clz32(o),v=1<<(8+i),w=1<<(8+(i^4)),d=1<<i;
 const L=shifts.filter(([t])=>P.every((p,j)=>V[j].has(mod(t-b,p)))).map(x=>x[1]);
 if(L.some(x=>(x&(F^v))===(F^v))&&L.some(x=>(x&(F^d^w))===(F^d^w)))clean[i].push(b);
}
if(clean.some(x=>x.length!==13))throw Error("clean");

const expected=[8,9,10,12,14,17,20,24,26,28,31,34,37,40,42];
for(let s=0;s<=14;s++){
 let best=Infinity;
 for(let S=0;S<=120;S++){
   const b=Math.floor(S/8),r=S%8;let extra=0;
   for(let j=0;j<=8;j++){
     const A=j*b+Math.max(0,j-8+r);
     if(A<=s)extra=Math.max(extra,j*(s-A+1));
   }
   best=Math.min(best,S+extra);
 }
 if(best!==expected[s])throw Error([s,best]);
}
```
