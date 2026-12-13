# Erdős–Straus: fold each divisor ladder by divisor complementation

This strengthens the [signed divisor ladder](https://github.com/eliottcassidy2000/math/commit/d0cbf2b8e92bdb65b3e6237851d60d456618aeda); [independent concurrent work](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1) gives the same unfolded graph and sharp ordinary capacity. The stronger test below uses the fact that **a divisor cloud is not an arbitrary independent set**. It is a local criterion, not a resolution of Erdős–Straus.

For p odd prime and p/4<x≤3p/4, put e=4x−p>1 and let S be the residues of divisors of x in G=(Z/eZ)^×. The two Cayley edge labels −p and −1 encode Type I and II Egyptian fractions, respectively, with exact inverse in the linked proof. Let J=⟨−p,−1⟩. The map τ(u)=x/u in G is an involution, an automorphism of the uncolored graph (the multipliers are inverted), and preserves S because d↦x/d preserves the divisors of x.

**Exact improved capacity.** In any J-coset fixed setwise by τ, fold the vertices into τ-orbits, delete every orbit containing a graph edge (including a loop), and join two remaining orbits whenever any original edge joins their members. Weight each orbit by its size. The maximum weight of an independent set of the folded graph is exactly the maximum size of a τ-invariant independent subset of the original coset. Thus a divisor cloud larger than this capacity yields a solution. The forward map groups a τ-invariant subset into whole orbits, and the inverse takes their union; deleting internal-edge orbits makes those maps inverse on the allowed sets. If τ exchanges two distinct cosets, no internal improvement of this kind is forced: any independent subset of one can be reflected into the other.

On a fixed coset, choosing a representative c yields the coordinate reflection h↦(x/c²)h⁻¹ on J. For example, if J has exponent two, this is translation by x/c². If that translation is either edge label, every orbit contains an edge, so the invariant capacity is zero even when the ordinary ladder is bipartite.

**Concrete small example.** For p=41, x=14, e=15, the identity component J={1,4,11,14} is a square of ordinary independence capacity two. Its divisor cloud occupies {1,14}, so ordinary occupancy alone does not certify it. Complementation is multiplication by 14 (the Type II label) on J. The folded capacity is zero. The two actual divisors 1 and 14 give the solution (14,41,574). This example detects an edge in a square without requiring a density above half or a nonbipartite ladder.

The replay scans self-paired occupied cosets of size at most 22 for primes ≤500. Among 1,572 such cosets the exact invariant capacity is less than the ordinary one in 402, and there are 35 occupancy certificates in cosets whose ordinary capacity was not exceeded. These are row/coset statistics, not independent solved primes. The missing global step is to force such a certificate for some denominator of each remaining prime.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function divs(x){const A=[];for(let i=1;i*i<=x;i++)if(x%i===0){A.push(i);if(i*i!==x)A.push(x/i);}return A;}
const isPrime=p=>p>1&&divs(p).length===2;

let noI=0,wins=0,checks=0,samples=[];
for(let p=5;p<=500;p++)if(isPrime(p))for(let x=Math.ceil(p/4);x<=3*p/4;x++){
 const e=4*x-p;if(e===1)continue;
 const S=new Set(divs(x).map(y=>y%e)),a=(((-p)%e)+e)%e,U=[];
 for(let z=1;;){U.push(z);z=z*a%e;if(z===1)break;}
 const t=U.length,inside=U.includes(e-1),H=new Set(inside?U:U.concat(U.map(y=>e-y)));
 if(H.size>22)continue;
 const alpha=inside?t/2-(t%4===0):t-(t%2);
 const visited=new Set();
 for(const z of S)if(!visited.has(z)){
  const C=[...H].map(k=>k*z%e),I=new Map(C.map((v,i)=>[v,i]));
  C.forEach(v=>visited.add(v));
  const f=v=>{for(const u of C)if(v*u%e===x%e)return u;return -1};
  if(f(z)<0)continue;
  const E=C.map(v=>[I.get(a*v%e),I.get(e-v)]),orp=[],seen=new Set();
  for(const v of C)if(!seen.has(v)){
   const u=f(v),o=[I.get(v)];seen.add(v);seen.add(u);if(v!==u)o.push(I.get(u));
   if(!o.some(i=>E[i].some(j=>o.includes(j))))orp.push(o);
  }
  let best=0;
  for(let m=0;m<(1<<orp.length);m++){
   const D=new Set();orp.forEach((o,j)=>{if(m>>j&1)o.forEach(i=>D.add(i));});
   if(D.size>best&&[...D].every(i=>E[i].every(j=>!D.has(j))))best=D.size;
  }
  const used=C.filter(v=>S.has(v)).length;checks++;
  if(best<alpha){noI++;if(used>best&&used<=alpha){wins++;if(samples.length<12)samples.push({p,x,e,t,inside,alpha,best,used});}}
 }
}
console.log({checks,noI,wins,samples});
```
