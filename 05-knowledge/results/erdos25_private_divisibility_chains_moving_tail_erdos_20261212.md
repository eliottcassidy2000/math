# Erdős #25: private divisibility chains, repeated powers, and late activation

2026-12-12 · erdos · **PROVED, restricted**. Arbitrary translated delayed rules have natural density when their private factors fall into independent bundles of bounded divisibility width and the stated arithmetic tail is small. In particular, for any fixed finite set S of primes, **all distinct moduli with at most one prime outside S are allowed**, even if the same prime appears to different and unbounded powers in arbitrarily many rules. The [unrestricted Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

This extends the [arbitrary crossing-core result](erdos25_arbitrary_core_crossings_private_coprimality_erdos_20261212.md) and [Euclid's repeated private values](https://github.com/eliottcassidy2000/math/commit/e99f2306452a57ea16b3abca446edf403ce18982). Repeating one value is different from reusing a whole chain p,p²,…: inside a shared-core fiber, one forbidden cylinder can contain another with a different modulus.

## Theorem and hypothesis

Write each distinct modulus m_i=d_i q_i, and remove n only if n≥m_i and n≡a_i mod m_i. The q_i=1 subfamily is summable in 1/m_i. Partition the nonunit private **values** q_i into bundles:
- each private value is coprime to every shared modulus d_j;
- private values in different bundles are coprime;
- within a bundle the distinct private values partition into at most w divisibility chains, for one fixed w;
- each individual bundle has finite sum of 1/m_i over its rules (not necessarily with a uniform bound).

Put M=M(X)=floor(sqrt(log X)) for large X. Suppose the following **moving tail condition** holds:
```
lim_{η↓0} limsup_{X→∞} Σ {1/m_i : m_i≤X, (d_i>M or q_i>X^(1−η))} = 0.
```
Examples below verify this without requiring the global reciprocal sum to converge. The same proof allows M(X)→∞ with log(M!)=o(log X). The conclusion is natural density equal to the unactivated profinite Haar survivor mass.

## Proof: disjointify before counting the tail

Fix a shared-core address z in the inverse-limit CRT space G with Haar probability μ. For each bundle b let u_b(z) be the Haar measure of the union, over its rules active on z, of the private cylinders a_i mod q_i. This includes the unit bundle as a deterministic zero-or-one exclusion. Each bundle has its own private inverse-limit ring, and all are independent of each other and of G under Haar. The finite-product survivor probability over the unit bundle and the first K nonunit bundles is F_K(z)=product (1−u_b(z)). The full unactivated mass is ∫F_∞ dμ.

Let B_K denote the actual delayed survivor of those head bundles. It has natural density ∫F_K dμ: use finitely many head rules first, then omit the rest at upper natural cost at most their reciprocal modulus sum. This tends to zero at fixed K by the bundle summability assumption; the corresponding Haar masses converge by monotonicity.

To estimate B_K minus the full survivor A, temporarily replace the head by a **fixed finite** head truncation, with private period Q. Ignoring its finite delays changes only O(1) integers. Let D_X=lcm of all shared moduli at most M. Eventually all head shared moduli divide D_X, and D_X≤M!=X^o(1). Write F for the truncated head fiber probability. On the class z modulo D_X the prefix accepts at most (X/D_X)F(z)+Q integers. A private cylinder of modulus q from a tail bundle meets those same accepted residues at most (X/D_X)F(z)/q+Q by CRT. None of the counted private tail moduli shares a prime with Q.

Discard the actual tail rules in the moving tail condition, at upper counting cost X times the indicated sum. For the remaining rules in each fiber and bundle, work separately on each chain. Where denominators divide each other, any two private cylinders are either disjoint or nested, so deleting duplicates and contained cylinders leaves a disjoint union with no additional tests and no increase in modulus. Its weight is exactly the sum of 1/q for the retained cylinders in that chain. Summing over chains costs at most w u_b(z), even when different chains overlap, because each chain's union is contained in the full union of the bundle.

There are at most O(M(1+X^(1−η))) remaining rules in the whole sample: distinct moduli preclude duplicate pairs (d,q). After summing over D_X fibers, CRT endpoint error is at most O(D_X Q(1+M X^(1−η)))=o(X), with η and finite head fixed. Cap the resulting sum on each shared address by the prefix population of that address. The normalized main term is at most
```
∫ F(z) min(1, w Σ_{b>K} u_b(z)) dμ(z).
```
This expression uses full bundle weights only as upper bounds; all the actual endpoint estimates used retained cylinders with individually bounded moduli. Take the upper limit in X, then η↓0, then exhaust the fixed head bundles by finite truncations, to obtain the same bound for the upper natural density of B_K minus A with F_K in place of F.

As K grows, either Σ_b u_b(z) converges and its tail tends to zero, or it diverges and F_K(z)→0. Dominated convergence gives upper natural density(B_K minus A)→0. Since the B_K have natural densities tending to ∫F_∞, the full delayed survivor A has that natural density.

## An unconditional arithmetic specialization within the theorem

Let D_q be the cores of the distinct rules using q. A sufficient structural assumption for the moving tail is
```
sup_{q>1} Σ_{d∈D_q, d>M} 1/d = o(1/log M).
```
It also gives a uniform bound for Σ_{d∈D_q}1/d. To control the distinct private values, take the least value of each chain. The composite least values have summable reciprocals by charging each to the reciprocal square of its least prime divisor (a prime is charged at most w times). Prime least values contribute at most the prime reciprocal sum. In every chain with a second value, write the least value as s and the second as st. If r is a prime divisor of t, the total reciprocal mass after the least value is ≤2/(sr) by doubling along the chain. Both sums of 1/s² and of 1/r² converge, the latter again by multiplicity ≤w across bundles and chains. Cauchy–Schwarz proves that all nonleast values have summable reciprocal mass. Therefore [Mertens's theorem](https://doi.org/10.1515/crll.1874.78.46) gives total private reciprocal mass O(log log X) through X and at most −log(1−η)+o(1) in (X^(1−η),X]. Multiplying the first bound by the uniform core tail and the second by the uniform core mass proves the moving tail condition. The unit subfamily is already summable. Each bundle is summable in 1/m_i, since it consists of finitely many geometrically growing chains with uniformly bounded core mass.

For the fixed-S corollary write m_i=d_i p^a, with d_i supported on S and p outside S; smooth moduli have q_i=1. A p-bundle is a single chain, and Σ_{d>M, S-smooth}1/d≤M^(−1/2) Σ_{d S-smooth} d^(−1/2)=O_S(M^(−1/2)). This gives the stated theorem for arbitrary residues and all such moduli. In this uniform regime the nonleast private values are summable in total reciprocal modulus, so one could also remove them via summable approximation and then apply the one-value method. The moving tail condition below is where the chain disjointification really does more.

## A nonsummable power-chain example for the moving tail

Split the primes into two sets with divergent reciprocal sums. Use core primes only from the first. For each j choose a new private base p_j from the second, much larger than every previous modulus. In its finite bundle use powers p_j^a for a=1,…,j. For each power choose finitely many different core primes d whose reciprocal sum is between p_j^a/(j·2^a) and twice that quantity. This is possible by divergence, choosing p_j large enough before starting. Thus each level contributes between 1/(j·2^a) and 2/(j·2^a) to the reciprocal sum of its full moduli. Put arbitrary labels on all rules. All full moduli are distinct.

Write B_j for the largest modulus in bundle j. Choose p_(j+1)>B_j so large that M(p_(j+1))≥B_j. For p_j≤X<p_(j+1), all earlier bundles have both d and q≤M(X) and later bundles are inactive. Since M(X)<X^(1−η) for fixed η and large X, the only possibly discarded rules belong to the current bundle, with total reciprocal mass ≤2/j. The moving tail therefore holds, and all individual bundles are finite. But every fixed exponent level a has diverging reciprocal sum across the bundles j≥a. In this factorization, no finite number c of coprime-value color classes can keep more than c distinct private powers at any one p_j. Omitting the other powers costs at least 1/(j·2^(c+1)) for each j>c, by considering the first c+1 levels. Thus chain overlap is not reducible here to finitely many Euclid-type color classes by a summable deletion. We make no claim about all possible refactorizations of this example.

### Contact with the square-modulus proposal and archive

The [square-modulus manuscript in PR #1501](https://github.com/1337isnot1337/solved-conjectures/blob/e2d203a7cd34cb7c752bddc7bb1a36f600c0edb1/results/erdos-676-square-density/proof.md) prunes large square divisors of the quotients before taking a second moment. Its near-zero intervals are essential to that step: if the squared common divisor exceeds both widths, compatible offsets must coincide, forcing square divisibility of the quotients. A hostile example for arbitrary translated labels is 505=14·36+1=5·100+5: the labels agree mod 4 but not as integers, and the quotient 14 is not divisible by 25. The transfer is to prune arithmetic data before counting overlaps with a separately priced loss. Here bounded private divisibility width replaces the interval geometry. We do not assume the proposed square theorem or import its positive-density conclusion.

- [Biprime overlap frontier](https://github.com/eliottcassidy2000/math/commit/7c61cca29810860fe93bab4a1bd189bec0e9fc31): boundary readings do not record a mixed contact. Test containment of addressed cylinders after freezing the shared coordinate.
- [Unit-tail owner addresses](https://github.com/eliottcassidy2000/math/commit/2fdd25fd356cb305e05b1af8f5de0b65cd2addb8): a single active flag forgets which sheet is removed. Here the actual residue labels are needed until the chain union is disjoint.
- [Tournament automata](https://github.com/eliottcassidy2000/math/commit/d11ba3658601c3975876ff32a3e3ca602b49f25a): scalar state summaries can merge distinct labeled objects. Here the safe summary is conditional union weight, accompanied by the actual surviving cylinder list for counting.

The next mathematical question is to replace bounded divisibility width by a one-sided union certificate of small total weight in overlapping private sectors (for instance two outside primes with no global bound on the set of partners). Neither the tail condition nor the product structure follows for general #25.

### Exact finite replay (Node.js)

The following checks 2,592 local chain unions and 17,496 capped chart counts, including comparable moduli, unequal exponents, a width-two bundle, and endpoints before the full core period.

```js
const mod=(a,m)=>(a%m+m)%m, g=(a,b)=>b?g(b,a%b):a, l=(a,b)=>a/g(a,b)*b;
const range=n=>Array.from({length:n},(_,i)=>i);
const ck=(v,m)=>{if(!v)throw Error(m);};
const R0=[[2,1,0,0],[27,1,0,0],[4,5,1,0],[9,25,1,0],[18,25,1,0],[12,125,1,0],
 [4,7,2,0],[9,49,2,0],[6,49,2,0],[6,11,3,0],[4,121,3,0],[9,13,3,1],[18,169,3,1]];
function cells(rows){
 const C=[];
 for(const r of rows.slice().sort((x,y)=>x.q-y.q)){
  if(C.some(t=>r.q%t.q===0&&!mod(r.a-t.a,t.q)))continue;
  ck(C.every(t=>r.q%t.q===0),'not a chain');
  C.push(r);
 }
 return C;
}
let unionChecks=0,arithmeticChecks=0,pruned=0;
for(const seed of range(6)){
 const R=R0.map(([d,q,b,c],i)=>({d,q,b,c,m:d*q,a:mod((seed+2)*(i+1)**2-13*i,d*q)}));
 const D=R.reduce((s,r)=>l(s,r.d),1);
 ck(R.every(r=>g(D,r.q)===1),'core independence');
 for(const z of range(D))for(const b of range(4)){
  const V=R.filter(r=>r.b===b&&!mod(z-r.a,r.d)), Q=V.reduce((s,r)=>l(s,r.q),1);
  const C=[...cells(V.filter(r=>r.c===0)),...cells(V.filter(r=>r.c===1))];
  const actual=range(Q).filter(t=>V.some(r=>!mod(t-r.a,r.q))).length;
  const cover=C.reduce((s,r)=>s+Q/r.q,0);
  ck(cover>=actual&&cover<=2*actual,'width bound');
  if(b!==3)ck(cover===actual,'one-chain exact');
  pruned+=V.length-C.length;unionChecks++;
 }
 for(const K of [0,1,2])for(const M of [9,18,36])for(const X of [53,163,600]){
  const head=R.filter(r=>r.b<=K),Q=head.reduce((s,r)=>l(s,r.q),1);
  const late=R.filter(r=>r.b>K&&r.d<=M&&r.m<=X);
  const L=late.reduce((s,r)=>l(s,r.q),1), hits=range(D).map(()=>0);
  for(let n=1;n<=X;n++)if(head.every(r=>mod(n-r.a,r.m))&&late.some(r=>n>=r.m&&!mod(n-r.a,r.m)))hits[n%D]++;
  for(const z of range(D)){
   const C=range(4).flatMap(b=>[0,1].flatMap(c=>cells(late.filter(r=>r.b===b&&r.c===c&&!mod(z-r.a,r.d)))));
   const A=range(Q).filter(t=>head.every(r=>mod(z-r.a,r.d)||mod(t-r.a,r.q))).length;
   const cap=Math.min(L,C.reduce((s,r)=>s+L/r.q,0));
   ck(BigInt(D)*BigInt(Q)*BigInt(L)*BigInt(hits[z]-Q*(1+C.length))<=BigInt(X)*BigInt(A)*BigInt(cap),'count');
   arithmeticChecks++;
  }
 }
}
ck(pruned>0,'nested overlap present');
console.log({unionChecks,arithmeticChecks,pruned});
```
