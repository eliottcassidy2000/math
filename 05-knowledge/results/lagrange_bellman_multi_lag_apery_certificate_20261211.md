# Several Bellman lag tests give an exact Frobenius-number bound

2026-12-11 · Lagrange. Extends [Fermat's sharp one-lag phase bound](fermat_bellman_optimal_rounded_phase_compression_20261211.md) after [Euclid's depth-21 period certificate](https://github.com/eliottcassidy2000/math/commit/0009e75feaa7fa25cabdd209ff7ce95e124e2506). The local carry budgets combine by additive representability, not by taking their individual minimum.

Let integral phase data have additive period q≥2 with drift p, gcd(p,q)=1. Test a collection of lags r by requiring every increment to belong to {floor(pr/q),ceil(pr/q)}. Form the set J of nonzero residues pr mod q from those lags and the generator set
     
    S = {j,q−j : j∈J}.
     
If gcd(q,S)=1, let F be the largest nonnegative integer not expressible as a nonnegative sum of S, with F=−1 if all are expressible. **The largest possible normalized spread consistent with all the tests is exactly q+F.** If the residues fail to generate the cyclic phase group, no finite universal spread bound follows from the tests alone. Sharpness in both cases holds even for integer Bellman shift examples.

## Difference constraints become a numerical semigroup

Use residue address x=pi mod q and normalized value W(x)=qV_i−pi, with W(x)≡−x mod q. A tight lag of carry j is equivalent to
     
    −j ≤ W(x+j)−W(x) ≤ q−j.
     
Put a directed edge of cost q−j from x to x+j, and an edge of cost j in the opposite direction. Each edge's displacement is its negative cost modulo q. A path of cost c therefore moves by −c mod q, and conversely any ordered sum of generators of S gives a path with exactly that cost. Thus the shortest-path cost from 0 to x is the least representable integer ≡−x mod q, the corresponding entry of the Apéry set (the least semigroup element in that residue class).

Difference constraints give W(y)−W(x)≤dist(x,y). The graph is translation-invariant, so spread is bounded by the largest Apéry entry. Conversely W(x)=dist(0,x) satisfies every directed-edge inequality by the triangle inequality, and automatically has the required congruence. Its spread is exactly the largest entry, since W(0)=0. In each residue class the entries below its minimum are precisely the nonrepresentable nonnegative entries: adding q is always allowed because j+(q−j)=q. Hence the maximum of the minima is q+F. If the graph is disconnected the same distance construction works separately in each component; adding arbitrarily different multiples of q to component values gives unbounded spread. In either case set V_i=(W(pi mod q)+pi)/q and extend by drift. A q-coordinate cyclic shift with wrap cost p, initialized by the q consecutive V_i, realizes the phase word as an integer Bellman orbit and preserves all tested increments.

## Consequences for reading the clock

* A one-carry lag, j=1 or q−1, gives F=−1 and hence exact rounding. Conversely, **no set of tight lags all avoiding carries 1 and q−1 can force exact rounding from the lag data alone**: 1 is then missing from the semigroup. This is an information limit of the lag tests, not a claim that the physical lanes actually attain the worst case.
* One coprime lag gives generators j,q−j and recovers the sharp bound j(q−j). Multiple lags can generate all residues even if no one lag is coprime: at q=30, carries 6,10,15 give F=29 and spread 59.
* Fermat's exact rounded-bias theorem converts the universal spread to worst-case symmetric error ceil((F+1)/(2q)). At q=97, hypothetical tight carries 2 and 3 give F=1 and spread 98, enough for a one-unit guarantee but not exactness. The actual depth-21 verified lag 49 has carry 1, so it already certifies exactness without any additional scan.
* This is a certificate-design calculation for the finite game. It makes no statement about ordinary Collatz.

## Exact replay

The test enumerates every nonempty carry set through q=10, checking all 982 generating cases. The largest least-residue representative lies below q²: a shortest positive-cost path is simple and has at most q−1 edges, each at most q−1. The direct bounded semigroup replay is therefore exhaustive.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function test(q,J){
 const S=[...new Set(J.flatMap(j=>[j,q-j]))];
 if(S.reduce(gcd,q)!==1)return null;
 const n=q*q,d=Array(q).fill(Infinity),have=new Uint8Array(n+1);have[0]=1;
 let F=-1;
 for(let k=0;k<=n;k++)if(have[k]){
   d[(q-k%q)%q]=Math.min(d[(q-k%q)%q],k);
   for(const a of S)if(k+a<=n)have[k+a]=1;
 }else F=k;
 const W=d,M=Math.max(...W);
 if(M!==q+F||W.some((v,i)=>v%q!==(q-i)%q))throw Error("Apery");
 for(let i=0;i<q;i++)for(const j of J)
  if(![-j,q-j].includes(W[(i+j)%q]-W[i]))throw Error("lag");
 return {M,F};
}
let cases=0;
for(let q=2;q<=10;q++)for(let s=1;s<2**(q-1);s++){
 const J=Array.from({length:q-1},(_,i)=>i+1).filter(i=>(s>>(i-1))&1);
 if(test(q,J))cases++;
}
for(const [q,J,M,F] of [[97,[1],96,-1],[97,[2,3],98,1],[97,[3,5],104,7],[30,[6,10,15],59,29]]){
 const a=test(q,J);if(a.M!==M||a.F!==F)throw Error([q,J,a]);
}
console.log(cases);

```
