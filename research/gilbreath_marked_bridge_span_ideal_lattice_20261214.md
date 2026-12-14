# Mark the birth triple: the bridge has a greatest span as well as a least span

**Theorem.** Fix residues at any common modulus M divisible by 3, a named height-five birth triple with its exact half-gaps, optional other exact gap anchors, and proposed endpoint separation. In the model requiring each row-one value to be 1 mod 3, the possible half-spans are exactly one arithmetic interval of step M (possibly empty or unbounded). Its greatest endpoint can rule out a strip that passes the least-span test. In the bounded case its complete span distribution is an **order-ideal polynomial**. These are exact integer lifts before primality or consecutiveness; they are not an infinite wall exclusion.

The starting point is [Heraclitus's least-span lift](https://github.com/eliottcassidy2000/math/blob/57635fd9b7626c372806f002b4cf22308c334a40/research/heraclitus_gilbreath_bridge_least_span_residue_lift_20261214.md). The two extra marks are the pinned birth triple from the [row-two birth and divisibility reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/2b174b8384e9febcc308e4a28b3ed1fd4d97b2e0/abstract-concepts/gilbreath-height-five-marked-birth-and-divisibility-run.md), and the [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction between an integral comparison vector and its stripped scalar data.

## Two exact extremal vectors

Write x_i for the positive half-gaps, with marked residues a_i modulo M. For adjacent x_i,x_(i+1), if their residues agree mod 3 the bridge is already impossible. Otherwise the condition |x_(i+1)−x_i|≡1 mod 3 forces a unique direction, from the smaller to the larger coordinate. An edge u→v becomes x_v≥x_u+δ_uv, where δ_uv is the least positive representative of a_v−a_u modulo M. Half-gaps at the exact anchors must be positive and have their prescribed residues; such an anchor initializes an equal lower and upper bound. For other vertices initialize the lower bound to the least positive representative, and the upper to infinity.

Propagate lower bounds forward in topological order by maximizing x_u+δ_uv at v, and upper bounds backward by minimizing x_v−δ_uv at u. Call the results L,U. Every lift lies between them. Both remain in the marked congruence classes (or infinity for an upper bound). If any L_i>U_i, no lift exists; otherwise L itself is a lift. If U is finite it is also a lift, since the backward bounds are just the edge inequalities written at their smaller endpoints. A coordinate with infinite upper bound has no directed path to a pin, so its descendants include an unpinned sink that can be raised indefinitely. On a path these operations take linear time.

There are no missing half-spans between ΣL and ΣU. If x≤y are two feasible finite vectors, choose a last (topologically latest) vertex where x is still less than y, and raise it by M. Every outgoing neighbor has already reached its y-value, so that edge stays legal because y is legal. Incoming edges only improve, and no fixed vertex is touched. Repeat to get every intermediate sum. If an upper bound is infinite, take y to be L with a large lift at an unpinned sink. For a measured half-span S, the only remaining scalar checks are the endpoints and S≡ΣL mod M. Uniform M matters: with coordinate-specific moduli, this one-step no-holes argument does not follow.

## Count all lifts as order ideals, not just the extremes

Suppose U is finite. Introduce one token (i,k) for each 1≤k≤(U_i−L_i)/M, meaning x_i≥L_i+Mk. Selecting a token requires every lower token in its own coordinate. Put s_uv=(L_v−L_u−δ_uv)/M≥0 for an edge u→v. Token (u,k) also requires (v,k−s_uv) when k>s_uv. This target token exists because U satisfies the edge inequality. These implications are acyclic: along an edge one moves later in the original topological order, and within a site one decreases k. Take the transitive closure with prerequisites below requiring tokens. The feasible lifts correspond bijectively to **ideals** in this finite poset. Each selected token increases S by M, so the distribution is exactly
```
Σ_(I an ideal) q^|I|.
```
A maximal sequence of single-token additions is a linear extension, not itself a lift. This is a concrete route to [Stanley's order-ideal/P-partition machinery](https://math.mit.edu/~rstan/pubs/pubfiles/9.pdf); it does not equate arbitrary linear extensions with Chan–Pak Hamilton paths. It clarifies which attained heights are locked down by an archimedean span and which are still free after local residue comparisons.

For example at M=3 take residues (1,2,0,1,2), fix the fifth gap at 11, and require all four edges to increase (as the residues force). L=(1,2,3,4,11), U=(7,8,9,10,11). The first four quotient coordinates are weakly increasing from 0 to 2; their two layers form a 4-by-2 rectangle. Half-spans 21,24,...,45 have multiplicities (1,1,2,2,3,2,2,1,1). Any companion local constraint beyond these signs and exact gap pins would need additional tokens or a different feasibility test.

## Actual consecutive-prime upper veto

The primes (277,281,283,293,307) are consecutive. They have half-gap word (2,1,5,7). The first triple (2,1,5) is a genuine height-five birth mark, the reverse of (5,1,2). The endpoint half-span is **15**. Use only the prime labels modulo 6, the exact marked birth, and this span. The last half-gap is 1 modulo 3, and the proposed bridge forces it **below** 5. It can only be 1 or 4. The exact admissible spans are therefore **9 and 12**. A least-span-only check passes 15; the greatest-span test vetoes it without reading the last gap. Dropping the exact birth entirely even admits the word (5,1,8,1) at the measured span, with the same residues and all row-one values 1 modulo 3.

This is a local marked countercheck, not an assertion that a real height-five contender achieves any of the allowed lifts. A too-large measured span is detectable only when the remaining gap sites are bounded by marks. In a long bridge containing an unpinned sink, use the lower bound or add legitimate independent anchors rather than assuming an upper cap.

## Replay

```js
function interval(a,M,fixed) {
 const n=a.length, mod=(x,m)=>(x%m+m)%m;
 a=a.map(x=>mod(x-1,M)+1);
 const E=Array.from({length:n},()=>[]),I=Array.from({length:n},()=>[]);
 for(let i=0;i<n-1;i++){const d=mod(a[i+1]-a[i],3);if(!d)return null;
   const u=d===1?i:i+1,v=2*i+1-u,w=mod(a[v]-a[u]-1,M)+1;E[u].push([v,w]);I[v].push(u);}
 const order=[],q=I.map((x,i)=>!x.length?i:-1).filter(x=>x>=0), indeg=I.map(x=>x.length);
 for(let j=0;j<q.length;j++){const t=q[j];order.push(t);for(const [v] of E[t])if(!--indeg[v])q.push(v);}
 const L=a.slice(),U=a.map(()=>Infinity);
 for(let i=0;i<n;i++)if(fixed[i]!==undefined){
    if(fixed[i]<a[i]||mod(fixed[i]-a[i],M))return null;
    L[i]=U[i]=fixed[i];
 }
 for(const u of order)for(const [v,w] of E[u])L[v]=Math.max(L[v],L[u]+w);
 for(const u of order.slice().reverse())for(const [v,w] of E[u])U[u]=Math.min(U[u],U[v]-w);
 if(L.some((x,i)=>x>U[i]))return null;
 return {L,U,min:L.reduce((s,x)=>s+x,0),max:U.reduce((s,x)=>s+x,0)};
}

const P=[277,281,283,293,307], list=[];
for(let p=P[0];p<=P.at(-1);p++)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))list.push(p);
if(String(list)!==String(P))throw Error("not consecutive");
const g=P.slice(1).map((p,i)=>(p-P[i])/2);
const r=interval(g,3,{0:2,1:1,2:5}),z=interval([1,2,3,1,2],3,{4:11});
if(r.min!==9||r.max!==12||z.min!==21||z.max!==45)throw Error("span");
const n=Array(9).fill(0);
for(let a=0;a<=2;a++)for(let b=a;b<=2;b++)for(let c=b;c<=2;c++)for(let d=c;d<=2;d++)n[a+b+c+d]++;
if(String(n)!=="1,1,2,2,3,2,2,1,1")throw Error("ideal polynomial");
```
