# Erdős #25 with two outside primes: the star-forest case

2026-12-12 · erdos · **PROVED, restricted**. Fix a finite set S of primes. Suppose each distinct modulus uses at most two outside primes. Draw an edge between those primes whenever both occur in a modulus. If this graph is a finite union of forests, and the outside exponents are bounded, the survivor set for **arbitrary** residue labels and the usual activation n≥m has natural density equal to its profinite Haar survivor mass. The graph can have infinite degrees and infinite components. In the more general star formulation below, leaf powers are unrestricted and even center exponents can grow from star to star. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

The useful distinction is not just how many prime factors a rule has. Many two-prime rules with one shared prime can each have small mass, but the union must be capped in the **specific shared residue** before the next star is counted.

## 1. Precise star theorem

Write the two-private-prime moduli as m_i=d_i p_i^a ℓ_i^b, with p_i,ℓ_i outside the shared core primes, and with every private prime coprime to every d_j. Suppose the edges p_iℓ_i are a disjoint union of stars, centered at p_i and with leaves ℓ_i. Assume the distinct core repertoire D has
```
T(M) = Σ_{d∈D, d>M} 1/d = o((log M)^(-2)).
```
Every fixed finite-prime smooth repertoire meets this. Assume that at each shared-core address z and in each star, the rules active on z use at most A different exponents of the center, for a fixed A. The exponents themselves and all the leaf exponents may be unbounded. Then natural density exists with the claimed Haar value. One-private-prime and unit-private rules can be kept in a separate family by the [private-chain theorem](erdos25_private_divisibility_chains_moving_tail_erdos_20261212.md).

Finite unions of such families retain the conclusion, even if their primes overlap across families: the upper natural error between the full sieve and its finite rule prefix is bounded by the sum of the separate errors. Each finite collection of edges in a forest, and indeed the entire forest, splits into two star forests by rooting each component and coloring parent–child edges by the parity of the parent's depth. The chosen center is the parent. Apply this to each constituent forest to obtain the finite-forest corollary. Bounded outside exponents make the center-exponent assumption hold whichever endpoint is chosen.

## 2. Pay for the arithmetic endpoints before counting stars

For distinct private values q with at most two prime factors, counted without multiplicities and allowing powers, the reciprocal sum through X is O((log log X)^2). More is needed near X: put η=(log log X)^(-3) and Y=X^(1−η). Then
```
Σ_{Y<q≤X, q has at most two distinct primes} 1/q = o(1).
```
For a two-factor q write q=u t, the product of two prime powers, with t≥u. For a fixed u the larger power lies in (Y/u,X/u] and is at least sqrt(Y). The relative logarithmic width there is O(η), since the logarithm of the lower endpoint after imposing sqrt(Y) is at least (1−η)log(X)/2. [Mertens's prime-reciprocal estimate with O(1/log x) error](https://doi.org/10.1515/crll.1874.78.46) bounds the primes in this interval by O(η+1/log X) in reciprocal mass. Higher prime powers there contribute O(X^(−c)) for some absolute c>0, by summability of Σ_{p,b≥2}(p^b)^(-3/4). Summing over the first power u costs O(log log X). The same high-end bound directly handles single prime powers. Coprimality of the two underlying primes is not needed for this upper estimate.

Take M=floor((log X)^(1/3)) and keep only d≤M, q≤Y, m≤X. A delayed rule removes at most X/m integers. Distinct full moduli imply distinct (d,q) pairs. Thus the total normalized loss from d>M is O(T(M)(log log X)^2)=o(1), and that from q>Y is o(1) times the convergent total Σ_{d∈D}1/d. The retained rule count N is at most MY, and the shared period D_X=lcm of the occurring d≤M obeys log D_X≤log(M!)=o(η log X). In particular D_X(1+N)=o(X).

## 3. Two caps, first on a center residue

Let V_j(z) be the full conditional Haar mass of the private union of star j at the shared address z. Distinct stars are independent. Write F_K(z)=product_{j≤K}(1−V_j(z)). The survivor B_K of the first K full stars has natural density ∫F_K: move the finitely many head centers into the shared core and use the one-private-prime-power result on distinct leaves. The enlarged repertoire still has reciprocal tail o((log M)^(-2)). In fact for a product dh with h smooth on these finite centers, if dh>M then d>sqrt(M) or h>sqrt(M); bound the two tails separately by their reciprocal sums. The result is still valid if the head centers themselves occur to unbounded powers.

Temporarily ignore all but a fixed finite subset of the head rules. Its periodic version (ignoring its finite delays) has a fixed private period Q and conditional survival F(z). Every head shared modulus divides D_X for large X. On one shared address z, one tail star, one center level p^a and one active center residue r mod p^a, disjointify the retained leaf cylinders separately for each leaf, by removing those contained in shallower cylinders. Let their masses be u_ℓ (sum of the surviving 1/ℓ^b on each leaf). The Haar probability of a retained hit conditional on that center is
```
v = 1−product_ℓ(1−u_ℓ).
```
CRT can count each leaf cylinder together with the fixed center restriction and the accepted prefix, giving the expected main term and at most Q endpoints per cylinder. But we can also count the **whole accepted center residue**, bounding the total by
```
(X/D_X) F(z)/p^a · min(1, Σ_ℓ u_ℓ) + O(Q × number_of_leaf_cylinders).
```
Indeed the union bound is the first option and the count of the whole center class is the second. The exponent-specific chosen leaf unions are actual subsets of the full fixed-z star event. Since min(1,s) ≤ (1−e^(−1))^(-1)(1−e^(−s)) and v≥1−e^(−s), the main term after summing over center residues is at most (X/D_X) F(z) V_j(z)/(1−e^(−1)) **per exponent**. Summing the at most A active exponents costs that fixed factor A. There is no factor p^a in the endpoint error: the number of active center classes is at most the number of their input rules, and inactive classes are never enumerated in the count.

Now cap again by the entire accepted head population on z. The total main term for the normalized late hits is bounded by
```
∫ F(z) min(1, A/(1−e^(−1)) · Σ_{j>K} V_j(z)) dμ(z).
```
Summed endpoint errors are O(D_X Q(1+N))=o(X) at fixed finite head. Let X grow and then exhaust the finite head truncation inside the first K stars; this gives the upper natural loss from B_K to the full survivor with F_K in place of F. At a shared address with finite Σ_jV_j the tail sum tends to zero; at an address with infinite sum the product F_K tends to zero. Dominated convergence gives vanishing late loss and natural density equal to ∫F_∞.

## 4. A genuinely repeated two-prime family

Take distinct sparse centers p_j≥5 with Σ1/p_j<∞, reserving a disjoint infinite reciprocal-divergent prime bank for leaves. Split the leaf bank into disjoint L_j, each with divergent reciprocal sum. Use all moduli 6 p_j ℓ with ℓ∈L_j; the forbidden labels are 0 mod 6 and 1 mod each outside prime. The total reciprocal modulus sum diverges already in each star. The density of survivors is exactly
```
5/6 + (1/6) product_j(1−1/p_j) > 5/6 .
```
On the core 0 mod 6, the leaves activate with Haar probability one on the addressed center residue; off that core no rule activates. Adding finitely many primes to S cannot make this an at-most-one-outside family after a summable deletion: some star still has its center and infinitely many reciprocal-divergent leaves outside S. Also, under the displayed factorization, its pairwise intersecting but divisibility-incomparable private values cannot all be placed into mutually coprime bounded-width bundles even after any finite coloring and summable deletion. This illustrates a genuine scope extension, not failure of every other proof strategy.

## Contact and archive

- [March tournament poisoning graph](https://github.com/eliottcassidy2000/math/commit/37aa4c3eb503542c4ff91709f119918c8ab37970): retain the exact shared vertex before relying on independence of outer pieces. In the sieve the address is the center residue, not just the list of leaf primes.
- [October Terras count-clock bridge](https://github.com/eliottcassidy2000/math/commit/6cc915065b2e188b807e6c4ccd5fbe461ac9e5a8): the endpoint cost in one clock does not transfer without controlling the translation to the other. Here the moving exponent window is paid explicitly before Haar counts are used.
- [December forced-forest separator budget](https://github.com/eliottcassidy2000/math/commit/a719d1fd0ea3f466943fbfe3389dfad921a1a4d2): disjoint leaf costs can conceal a center constraint. Here the two caps separate leaf exposure from actual accepted center population.
- This is the arithmetic counterpart of the *keep the hub* move in the [new Marcus bowtie calculation](https://github.com/eliottcassidy2000/math/commit/e740716bc2117c6e4065e08ebd24cb4999e0d7b4), not a use of the permanent estimate. There is no factorization across a graph whose star components share leaves; treating a cyclic or dense prime graph by these two caps is a distinct task.

### Small replay (Node.js)

Compare disjointified leaf masses to literal residue counts and test the two caps on actual delayed samples. The example uses repeated private tests on different crossing cores and a center squared in one star. Floating arithmetic below is used only to check the elementary constant in the cap; the leaf union checks are exact integer comparisons.

```js
const mod=(a,b)=>(a%b+b)%b, g=(a,b)=>b?g(b,a%b):a,l=(a,b)=>a/g(a,b)*b;
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m);};
const data=[[4,5,7],[9,5,11],[6,5,7],[4,13,17],[9,13,289],[2,13,19],
 [6,13,17],[9,529,29],[3,529,31],[2,529,841],[4,529,29]];
const group=(items,key)=>{const M=new Map();for(const x of items){const k=key(x);if(!M.has(k))M.set(k,[]);M.get(k).push(x);}return M;};
const leaf=q=>{for(let p=2;p*p<=q;p++)if(q%p===0)return p;return q;};
function disjoint(xs){
 const C=[];
 for(const x of xs.slice().sort((a,b)=>a.q-b.q))
  if(!C.some(y=>x.q%y.q===0&&!mod(x.a-y.a,y.q)))C.push(x);
 return C;
}
let checked=0, leafChecks=0;
for(const seed of R(6)){
 const W=data.map(([d,p,q],i)=>{const m=d*p*q;return {d,p,q,m,a:mod((seed+1)*(i+3)**2-19*i,m)};});
 const D=W.reduce((v,r)=>l(v,r.d),1),head=W.filter(r=>r.p===5),tail=W.filter(r=>r.p!==5);
 const Q=head.reduce((v,r)=>l(v,r.p*r.q),1);
 const A=R(D).map(z=>R(Q).filter(t=>head.every(r=>mod(z-r.a,r.d)||mod(t-r.a,r.p*r.q))).length);
 for(const M of [4,9])for(const X of [1831,12000,38000,91781]){
  const B=tail.filter(r=>r.d<=M&&r.m<=X), hits=R(D).map(()=>0);
  for(let n=1;n<=X;n++)
   if(head.every(r=>mod(n-r.a,r.m))&&B.some(r=>n>=r.m&&!mod(n-r.a,r.m)))hits[n%D]++;
  for(const z of R(D)){
   let cap=0, sumV=0, nCells=0;
   for(const [p,ys] of group(B.filter(r=>!mod(z-r.a,r.d)),r=>r.p)){
    for(const rs of group(ys,r=>mod(r.a,p)).values()){
     let s=0,v=1;
     for(const tr of group(rs,r=>leaf(r.q)).values()){
      const C=disjoint(tr),L=tr.reduce((a,x)=>l(a,x.q),1);
      const w=C.reduce((a,x)=>a+L/x.q,0);
      ck(w===R(L).filter(t=>tr.some(x=>!mod(t-x.a,x.q))).length,'private union');
      s+=w/L;v*=1-w/L;nCells+=C.length;leafChecks++;
     }
     cap+=Math.min(1,s)/p;sumV+=(1-v)/p;
    }
   }
   ck(cap<=sumV/(1-Math.exp(-1))+1e-11,'conditional star cap');
   ck(hits[z]<=X*A[z]*Math.min(1,cap)/(D*Q)+Q*(1+nCells)+1e-11,'literal delayed arithmetic');
   checked++;
  }
 }
}
console.log({leafChecks,checked});
```
