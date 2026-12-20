# Cheapest fixed-start periods allowing one unresolved hole after one erasure

The [minimum zero-waiver periods](https://github.com/eliottcassidy2000/math/blob/bf1b79ee642a8a9630963d1a7179b726ad473c65/research/weil-gilbreath-fixed-start-minimum-and-second-guard-periods.md) on six actual consecutive-prime windows can be reduced substantially by allowing at most one skipped odd address to remain uncertified after losing a prime reporter. In all six, the global minimum period has **zero already-unreported holes**: assigning one hole an advance waiver is more expensive. At 591,027,781,433 the product-minimizing bank drops from 39 reporters to 26 and its cutoff falls from 84,432,540,217 to 84,432,540,211. If instead one hole must be waived in advance, the cheapest bank uses 37 and leaves +96 unreported.

## Exact minimization

The price is twice the product of the chosen odd primes, as in the named modular record. Split available primes into shared (hit at least two holes) and private (hit only one), and fix the selected shared subset S. Each hole h now has s(h) shared reports plus its own independent list of private options. The worst loss is the number of holes with zero reports plus the largest singleton-report bucket.

* If there is no initial waiver, every uncovered-by-S hole takes one cheapest private report. These singletons never collide. For each selected shared prime p, the holes whose sole report from S is p must all buy their cheapest private backup **except at most one**. Omit the dearest backup in that bucket. If exactly one hole cannot buy a backup, omit that hole instead; two such holes make this S impossible. Other holes already have two shared reports.
* If there is one initial waiver, its hole must have s=0. Every other hole needs two reports. Try every such waived hole, buying the cheapest private reporters needed on the others. More than one initially missing hole cannot be feasible in either case.

The cases are exhaustive because the identity for the worst loss gives both necessity and sufficiency. Sharing matters only within each named bucket; a pooled count of holes with one report cannot distinguish the cases. The proof combines the [one-erasure exact loss ledger](https://github.com/eliottcassidy2000/math/blob/37a66737df9fbd10eed4e5eae6b93818ac8ee94f/research/weil-gilbreath-actual-guard-cutoff-versus-unresolved-holes.md), the [private-product exchange](https://github.com/eliottcassidy2000/math/blob/bf1b79ee642a8a9630963d1a7179b726ad473c65/research/weil-gilbreath-fixed-start-minimum-and-second-guard-periods.md), and the [named fixed-layer inverse](https://github.com/eliottcassidy2000/math/blob/6f9d5c6d06de18f51416cee5069b2cf95d891cd7/research/hardy-gilbreath-named-wheel-fixed-layer-inverse.md)'s distinction between fixing the number of missing sites and fixing their identities. The inverse concerns a distribution of CRT phases; there is no inverse-distribution or prime-frequency assumption in this optimization.

| Actual start | No initial waiver: reporters | Cutoff | One initial waiver: reporters | Cutoff | Pre-waived offset |
|---:|---:|---:|---:|---:|---:|
| 456792191 | 22 | 152264089 | 32 | 152264093 | +66 |
| 4771759919 | 24 | 39409 | 33 | 1590586663 | +84 |
| 591027781433 | 26 | 84432540211 | 37 | 84432540217 | +96 |
| 1311466727 | 20 | 4093 | 28 | 145718527 | +54 |
| 5658477233 | 17 | 17839 | 24 | 1131695447 | +50 |
| 4034348767 | 16 | 448260979 | 24 | 1344782927 | +54 |

These report counts belong to minimum-product banks and are not separately claimed to minimize count. The cutoff in the no-initial-waiver column matches the independently known smallest feasible one-waiver cutoff in all six windows. The theorem is a finite guard certificate, not a bound on actual prime gaps or runs.

```js
const val=A=>A.reduce((a,p)=>a*BigInt(p),2n);
function bestOne(H,Q,limited=Infinity){
 Q=Q.map(L=>L.filter(p=>p<=limited));
 const P=[...new Set(Q.flat())].sort((a,b)=>a-b),S=P.filter(p=>Q.filter(L=>L.includes(p)).length>1),N=Q.map(L=>L.filter(p=>!S.includes(p)));
 let result=[null,null];
 function record(mode,b){
  const K=Q.map(L=>L.filter(p=>b.includes(p))),U=K.filter(L=>!L.length).length;
  const f=new Map();for(const L of K)if(L.length===1)f.set(L[0],(f.get(L[0])||0)+1);
  if(U+Math.max(0,...f.values())>1||U!==mode)throw Error("check");
  const v=val(b);if(!result[mode]||v<result[mode].v)result[mode]={v,b:b.sort((a,b)=>a-b),uncovered:H.filter((_,i)=>!K[i].length)};
 }
 for(let mask=0;mask<2**S.length;mask++){
  const shared=S.filter((_,j)=>mask>>j&1), I=Q.map(L=>L.filter(p=>shared.includes(p))), b=[...shared], groups=new Map();let ok=true;
  for(let j=0;j<Q.length;j++){
   if(!I[j].length){if(!N[j].length){ok=false;break}b.push(N[j][0]);}
   else if(I[j].length===1){const p=I[j][0];if(!groups.has(p))groups.set(p,[]);groups.get(p).push(N[j][0]??Infinity);}
  }
  if(ok){for(const k of groups.values()){k.sort((a,b)=>a-b);k.pop();if(k.includes(Infinity)){ok=false;break}b.push(...k);}if(ok)record(0,b);}
  const fail=I.flatMap((L,i)=>L.length+N[i].length<2?[i]:[]);
  if(fail.length>1)continue;
  for(let j=0;j<Q.length;j++)if(!I[j].length&&(!fail.length||fail[0]===j)){
   const a=[...shared];for(let i=0;i<Q.length;i++)if(i!==j)a.push(...N[i].slice(0,Math.max(0,2-I[i].length)));
   record(1,a);
  }
 }
 return result.map(o=>o&&({v:String(o.v),bank:o.b,cutoff:Math.max(...o.b),uncovered:o.uncovered}));
}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,summary:bestOne(H,Q),H,Q};
}
const R=A.map(x=>frontier(...x));
const exp=[[22,152264089,32,152264093,66],[24,39409,33,1590586663,84],[26,84432540211,37,84432540217,96],[20,4093,28,145718527,54],[17,17839,24,1131695447,50],[16,448260979,24,1344782927,54]];
for(let i=0;i<R.length;i++){
 const r=R[i], [a,b]=r.summary,J=bestOne(r.H,r.Q,a.cutoff-1);
 if(String([a.bank.length,a.cutoff,b.bank.length,b.cutoff,b.uncovered[0]])!==String(exp[i])||
  J.some(Boolean)||BigInt(a.v)>=BigInt(b.v))throw Error("waiver frontier");
}
console.log(R.map(x=>({n:x.n,summary:x.summary})));
```
