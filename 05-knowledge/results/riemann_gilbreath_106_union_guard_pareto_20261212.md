# The full 106-site Gilbreath union has five exact guard tradeoffs

If all 40 depth-99 shapes occur at the same start in one orientation, their marked sites form the [106-site admissible union](https://github.com/eliottcassidy2000/math/commit/5970ba914de3bfd48c734897575e3496ec1f5919). Extend the [single-word guard optimization](https://github.com/eliottcassidy2000/math/commit/3e6770e1dc8a433fcacc790b54c26d1b74bc1d99) to this union. After fixing the 14 forced odd prime residues, the exact Pareto frontier for covering every unmarked site with distinct prime guards is:

| Additional primes | Total odd primes | Least possible largest prime |
|---:|---:|---:|
| 20 | 34 | 271 |
| 21 | 35 | 211 |
| 22 | 36 | 193 |
| 23 | 37 | 173 |
| 24 | 38 | 167 |

Thus the minimum-count cover needs 271, whereas the absolute minimum cap is 167, obtainable with four more guards. Reflection leaves this table unchanged. These are exact congruence certificates, not an assertion that the 106 marked sites have already been jointly prime. If Dickson holds, the covered progression gives instances in which precisely those sites are prime throughout the span.

## Two types of lower bound

Use half-offsets in [0,473]. A legal guard at prime p forbids primality at one half-offset residue absent from the marks, by requiring n ≡ −2r mod p. Install the unique such residue at every forced odd prime. The exact census leaves 41 uncovered sites, and across all remaining primes only one legal residue class covers at least three: {165,287,348}, from residue 43 mod 61. Any nonsingleton class uses p≤473, because its prime divides a site difference. Consequently at least 20 primes are needed: even if the unique triple is used, the other 38 sites need at least 19 pairs. With exactly 20 primes there is no slack, and half-offset 387 can only be paired under cap 271 with 116, at prime 271. This gives a short explanation of the first Pareto corner.

For fixed budgets, enumerate the two possibilities for the triple. On the remaining sites, assign each site to one covering prime to obtain a labelled matching together with singled-out sites. The search branches on paired partners with their prime labels and postpones assigning singleton primes. At a leaf a bipartite matching to unused legal primes does that assignment exactly. This deferral is valid since choosing a singleton residue that happens to cover other sites is harmless. Capacities from the remaining pairable sites prune the search. Exhausting the preceding prime for each row proves optimality by monotonicity; the witnesses are rechecked against all marks and all free sites.

For an **unlimited** budget at cap 163, use Hall branching instead. Join all uncovered sites to the available legal primes, ignoring which residue a guard ultimately selects. If distinct-prime singleton assignment fails, an alternating search yields a Hall-deficient set. Any completion must assign at least two sites of that set to one chosen legal residue of a prime: otherwise the selected primes would inject the set into its deficient neighbor set. Branch only on residues making such a merge, drop their full covered class, and reserve the prime. If a full matching exists, use it to finish with singletons. This exact search exhausts cap 163; the next prime 167 has the 24-guard certificate. It excludes every further Pareto improvement by allowing more than 24 guards.

## Archive connections

- [Erdős #49 shared prime capacity](https://github.com/eliottcassidy2000/math/commit/118201e89e4ed915ba64df02c6c937bb825ec73d) treats prime labels as finite capacity, rather than interchanging equal-size choices. Here that label is kept even at the leaf matching.
- [Fixed-schedule Nim CRT obstruction](https://github.com/eliottcassidy2000/math/commit/9cbf2ced7b804def3950458969967900c3e8ca5d) distinguishes a crude coverage lower bound from a reconstruction with the literal available schedules. The analogous refinement here is the cap on the prime index, not just the number of guards.
- [Two tetrahedral contacts near a Borsuk apex](https://github.com/eliottcassidy2000/math/commit/fcf8d21373f8d2f565d7bbbe9216fc6556c0290d) separates a fixed geometric core from the remaining cover. Here the fixed 14-residue wheel plays the core role, before the 41-site finite optimization.

## Replay

The half-offset array is the union in the linked 106-site result. The code checks exact upper and lower certificates in the fixed-base model, including the unrestricted-budget lower cap.
```js
const X=[0,5,6,8,12,18,23,27,30,32,35,41,42,50,51,53,57,60,62,68,75,78,86,90,93,95,96,102,105,113,120,126,128,131,135,138,146,153,156,162,168,173,177,182,188,195,197,198,200,201,203,210,216,221,222,230,236,243,251,258,260,261,263,266,270,272,273,281,282,288,291,296,302,308,315,317,320,326,333,341,342,350,357,365,372,380,383,386,392,398,405,413,420,426,431,435,438,440,443,447,450,452,453,461,468,473];
const P=[];for(let p=3;p<=473;p+=2)if(P.every(q=>p%q))P.push(p);
const A=P.map(p=>[p,new Set(X.map(x=>x%p))]);
const F=A.filter(([p,s])=>s.size===p-1).map(([p,s])=>[p,Array.from({length:p},(_,i)=>i).find(i=>!s.has(i))]);
const U=Array.from({length:474},(_,i)=>i).filter(i=>!X.includes(i)&&!F.some(([p,r])=>i%p===r));
const C=A.filter(([p])=>!F.some(([q])=>p===q));
if(F.length!==14||Math.max(...F.map(x=>x[0]))!==47||U.length!==41)throw Error("base");
function guardBound(U,choices,cap,h){
 const V=U.map((_,i)=>1n<<BigInt(i)), all=(1n<<BigInt(U.length))-1n, pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
 const colors=[], edges=U.map(()=>[]), legal=U.map(()=>[]), big=[];
 for(const [p,X] of choices)if(p<=cap){
  const R=new Map(),j=colors.length,b=1n<<BigInt(j);colors.push(p);
  for(let i=0;i<U.length;i++)if(!X.has(U[i]%p)){
   const r=U[i]%p;if(!R.has(r))R.set(r,[]);R.get(r).push(i);legal[i].push(j);
  }
  for(const [r,a] of R){
   if(a.length>=3)big.push([p,r,a.reduce((s,i)=>s|V[i],0n),b]);
   for(const i of a)for(const k of a)if(i!==k)edges[i].push([k,b,p,r]);
  }
 }
 if(big.length>1)throw Error("multiple large options");
 let calls=0;
 function singleton(m,u){
  const pairs=colors.map(()=>-1),tick=new Int16Array(colors.length);let e=0;
  function ins(i){
   for(const j of legal[i])if(!(u&(1n<<BigInt(j)))&&tick[j]!==e){
    tick[j]=e;if(pairs[j]===-1||ins(pairs[j])){pairs[j]=i;return true;}
   }return false;
  }
  for(let i=0;i<U.length;i++)if(m&V[i]){e++;if(!ins(i))return null;}
  return pairs.flatMap((i,j)=>i<0?[]:[[colors[j],U[i]%colors[j]]]);
 }
 const L=[], memo=new Set();
 function search(m,u,S,k){
  if(!m)return pc(S)>k?null:singleton(S,u);
  calls++;
  if(pc(m)+2*pc(S)>2*k+pc(S))return null;
  if(k>=pc(m)+pc(S)){
   const y=singleton(m|S,u);if(y)return y;
  }
  const key=[m,u,S,k].join(";");if(memo.has(key))return null;
  let v=-1,e=null,P=0n;
  for(let i=0;i<U.length;i++)if(m&V[i]){
   const q=edges[i].filter(([j,b])=>(m&V[j])&&!(u&b));
   if(q.length)P|=V[i];
   if(e===null||q.length<e.length){v=i;e=q;}
  }
  if(pc(m)+pc(S)-Math.floor(pc(P)/2)>k){memo.add(key);return null;}
  const n=m^V[v];
  for(const [j,b,p,r] of e){const r0=search(n^V[j],u|b,S,k-1);if(r0)return [[p,r],...r0];}
  if(pc(n)+2*(pc(S)+1)<=2*k){
   const r0=search(n,u,S|V[v],k);if(r0)return r0;
  }
  memo.add(key);return null;
 }
 const result=big.map(([p,r,z,b])=>[p,r,z,b]).concat([[0,0,0n,0n]]);
 for(const [p,r,z,b] of result){
  const a=search(all^z,b,0n,h-Number(!!p));if(a)return {a:p?[[p,r],...a]:a,calls};
 }return {a:null,calls};
}function hallCover(U,choices,cap){
const pcs=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
const V=U.map((_,i)=>1n<<BigInt(i)), Cs=[], jobs=U.map(()=>[]);
for(const [p,S] of choices)if(p<=cap){
 const R=new Map();for(let i=0;i<U.length;i++){
  const r=U[i]%p;if(!S.has(r)){if(!R.has(r))R.set(r,0n);R.set(r,R.get(r)|V[i]);}
 }
 if(!R.size)continue;
 const j=Cs.length;Cs.push([p,1n<<BigInt(j),[...R]]);
 for(const [r,z] of R)for(let i=0;i<U.length;i++)if(z&V[i])jobs[i].push([j,r]);
}
const memo=new Set(),sel=[];let calls=0;
function run(m,u){
 if(!m)return [];
 calls++;const key=m+";"+u;if(memo.has(key))return null;
 const to=Cs.map(()=>-1),loc=new Int16Array(Cs.length);
 let bad=0n,epoch=0;
 function ins(i){
  bad|=V[i];
  for(const [j] of jobs[i])if(!(Cs[j][1]&u)&&loc[j]!==epoch){
   loc[j]=epoch;if(to[j]===-1||ins(to[j])){to[j]=i;return true;}
  }return false;
 }
 for(let i=0;i<U.length;i++)if(m&V[i]){
  epoch++;bad=0n;
  if(!ins(i)){
   const more=[];
   for(let j=0;j<Cs.length;j++)if(!(Cs[j][1]&u))for(const [r,z] of Cs[j][2]){
    const h=z&bad;if(h&&(h&(h-1n)))more.push([j,r,z]);
   }
   more.sort((a,b)=>pcs(b[2]&m)-pcs(a[2]&m));
   for(const [j,r,z] of more){const [p,b]=Cs[j],a=run(m&~z,u|b);if(a)return [[p,r],...a];}
   memo.add(key);return null;
  }
 }
 return to.flatMap((i,j)=>i<0?[]:[[Cs[j][0],U[i]%Cs[j][0]]]);
}
const a=run((1n<<BigInt(U.length))-1n,0n);
return {a,calls};
}
for(const [k,p,prev] of [[20,271,269],[21,211,199],[22,193,191],[23,173,167],[24,167,163]]){
 const a=guardBound(U,C,p,k), b=guardBound(U,C,prev,k);
 if(!a.a||b.a||a.a.length!==k||Math.max(...a.a.map(x=>x[0]))!==p)throw Error([k,p]);
 const T=F.concat(a.a);
 if(new Set(T.map(x=>x[0])).size!==T.length||
    X.some(x=>T.some(([q,r])=>x%q===r))||
    U.some(x=>!a.a.some(([q,r])=>x%q===r)))throw Error("certificate");
}
const a=hallCover(U,C,163);
if(a.a||a.calls!==332079)throw Error("cap lower bound");

```
