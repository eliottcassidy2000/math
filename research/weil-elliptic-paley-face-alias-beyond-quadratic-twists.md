# All four Paley faces can miss the absolute elliptic trace

The [four-anchor Paley obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/d9316b93678cea6783736e9db99d905fc5586146/abstract-concepts/elliptic-paley-four-anchor-face-trace-obstruction.md) was first witnessed by an equal-j twist pair at 79. The twist condition is not essential. At **79** there is already a pair with different j, and at **103** all four face traces can agree even though the quartic traces have different **absolute magnitudes**. The second defect persists in every odd extension, not merely in the base field.

For a normalized ordered anchor list (0,1,a,b), the table gives equal six arcs and equal four monic cubic traces in omission order within each pair. Quartic traces use the smooth model with its two points at infinity. The j-invariant comes from sending b to infinity, giving Legendre parameter a(1−b)/(a−b).

| p | a,b | Six arc signs | Cubic traces | Quartic trace | j |
|---:|---|---|---|---:|---:|
| 79 | 3,12 | +−−+++ | 16,−8,4,−4 | −16 | 73 |
| 79 | 56,41 | +−−+++ | 16,−8,4,−4 | 16 | 3 |
| 103 | 5,30 | +−++++ | 0,−8,0,4 | −20 | 0 |
| 103 | 42,30 | +−++++ | 0,−8,0,4 | 12 | 93 |

The face distributions agree by the [Walsh reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/d9316b93678cea6783736e9db99d905fc5586146/abstract-concepts/elliptic-paley-four-anchor-face-trace-obstruction.md): arcs and field size fix every lower-order correction and the four three-fold products see the cubic traces. The difference of any two full cell counts at matching faces is the difference of the quartic traces divided by 16, up to the sign of the cell. In particular 16 divides every trace gap (universally); in the finite prime census below 250 the only nonzero gap was 32. No universal divisibility by 32 is claimed.

## Beyond a twist sign, in every extension

For base trace a at p, the extension trace T_d is the sum of the d-th powers of the conjugate roots of z²−az+p. Thus T_d≡a^d mod p for d≥1. This also shows that neither root power is rational in the two cases at 103: if it were rational, the two powers would be equal, implying T_d²=4·103^d, contrary to the congruence. Their quadratic fields are distinct, namely Q(sqrt(−3)) and Q(sqrt(−67)). If the two T_d agreed up to a sign, their power pairs would agree up to that same common sign by the trace/norm quadratic, so one nonrational root power would belong to the intersection of the two fields. This is impossible. Hence **the absolute traces differ in every extension degree**. For odd degrees, the restriction of the extension character to F_103 preserves all the anchor arcs, and equality of the cubic traces persists by the same trace recurrence, giving genuine Paley tournament ambiguities. Even degrees give an arithmetic statement only, since the Paley object there is a graph rather than a tournament.

The [Pell–Chebyshev extension recurrence](https://github.com/eliottcassidy2000/math/blob/16713b5533bf6d21ef118c17ac5969d69b5dd10c/01-canon/theorems/THM-3757-pell-chebyshev-three-charge-hyperelliptic-obstruction-tower.md) thus furnishes a two-field obstruction, not merely the signed odd/even lift of the [Paley(79) twist example](https://github.com/eliottcassidy2000/abstract-structures/blob/fd7ed33c3e6d0e0fec7d90e18262b580c5ff299a/abstract-concepts/elliptic-paley-trace-defect-all-odd-extensions.md). [Four-Pfaffian readouts](https://github.com/eliottcassidy2000/math/blob/2ba93dab07b14a9a816914ff86a5a73d298ff29f/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md) cannot help because the internal arcs agree identically. The atlas rule [missing interactions on proper faces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) translates directly: reading one four-anchor cell isolates the missing coefficient exactly. None of these local statements is a BSD or rank claim.

## Exact first-prime checks

Normalize the first two anchors of each tuple to 0 and 1. Two tuples with the same first arc are scaled by the same character sign, so equality of cubic face traces survives and quartic traces are unaltered. Therefore looking at all ordered (a,b) is complete for prime fields. Count pairs of normalized tuples with matching face data and unequal signed traces, in four categories: same j and same absolute trace, same j and different absolute trace, different j and same absolute trace, different j and different absolute trace.

```js
const R=(()=>{
function faces(p){
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 const ch=x=>chi[(x+p)%p],mod=x=>((x%p)+p)%p,inv=Array(p).fill(0);inv[1]=1;for(let u=2;u<p;u++)inv[u]=mod(-Math.floor(p/u)*inv[p%u]);
 const groups=new Map();
 for(let a=2;a<p;a++)for(let b=2;b<p;b++)if(a!==b){
  const E=[ch(a),ch(b),ch(a-1),ch(b-1),ch(b-a)];
  let s0=0,s1=0,s2=0,s3=0,s4=0;
  for(let x=0;x<p;x++){const A=ch(x),B=ch(x-1),C=ch(x-a),D=ch(x-b), P=A*B,Q=C*D;s0+=B*Q;s1+=A*Q;s2+=P*D;s3+=P*C;s4+=P*Q;}
  const z=mod(a*(1-b)*inv[mod(a-b)]), zz=mod(1-z+z*z), den=mod(z*z*mod((1-z)*(1-z))), j=mod(256*mod(zz*mod(zz*zz))*inv[den]);
  const key=E.concat(s0,s1,s2,s3).join(), e={a,b,t:-1-s4,j};
  if(!groups.has(key))groups.set(key,[]);groups.get(key).push(e);
 }
 const hist=[0,0,0,0],first={},deltas=new Set();let aliases=0,maxSpread=0;
 for(const G of groups.values()){
  let has=false;
  for(let u=0;u<G.length;u++)for(let v=u+1;v<G.length;v++){
   const A=G[u],B=G[v];
   if(A.t===B.t)continue;
   let k=(A.j===B.j?0:2)+(Math.abs(A.t)===Math.abs(B.t)?0:1);
   hist[k]++;has=true;first[k]??=[A,B];const x=Math.abs(A.t-B.t);deltas.add(x);maxSpread=Math.max(maxSpread,x);
  }
  if(has)aliases++;
 }
 return {p,aliases,hist,first,deltas:[...deltas].sort((a,b)=>a-b),maxSpread};
}
const primes=Array.from({length:250},(_,i)=>i).filter(n=>n>=3&&n%4===3&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(k=>n%k===0));
return primes.map(faces);
})();
if(R.find(r=>r.hist[2]+r.hist[3])?.p!==79||R.find(r=>r.hist[1]+r.hist[3])?.p!==103||
   String(R.find(r=>r.p===79)?.hist)!=="48,0,48,0"||
   String(R.find(r=>r.p===103)?.hist)!=="168,0,432,96"||
   R.some(r=>r.maxSpread!==0&&String(r.deltas)!=="32"))throw Error("alias census");
console.log(R.filter(r=>r.aliases));
```
