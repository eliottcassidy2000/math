# Erdős #25: arbitrary shared-core crossings with independent private factors

2026-12-12 · erdos · **PROVED, restricted**. In [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), write the distinct moduli as m_i=d_i q_i. Suppose the nonunit q_i are pairwise coprime, each q_i is coprime to every d_j, and the subfamily q_i=1 has summable reciprocal moduli. The shared moduli d_i may be arbitrary, with any incidence pattern or number of prime factors. Then the surviving integers have **natural density**, equal to the Haar density of the unactivated survivor set. In particular their logarithmic density exists.

This removes the laminarity condition of the [stopping-cut result](erdos25_laminar_core_erdos_20261210.md) in this private-factor regime. It uses a different bound: on each addressed shared-core fiber, spend at most the entire surviving prefix mass, no matter how many late rules hit that fiber. Crucially, we apply this cap after a moving truncation with controllable total arithmetic error.

## 1. Finite-prefix density and the fiber cap

Let A be the survivor set with delayed cuts (a rule removes n only when n≥m_i and n≡a_i modulo m_i), and A_K its first K truncation. Let G be the shared-core profinite space, the inverse limit of the rings modulo finite lcms of d_i, with Haar probability μ. Define
```
C_i = {z : z ≡ a_i mod d_i},
F_K(z) = product_{i≤K : z∈C_i} (1−1/q_i),
W_K(z) = sum_{i>K : z∈C_i} 1/q_i.
```
For a finite prefix the delays affect finitely many integers. CRT over the private factors gives d(A_K)=∫F_K dμ, and the unactivated survivor mass is δ=∫F_∞ dμ by bounded convergence. The difficult direction is to bound late removals in the integer sample. We prove
```
upper natural density(A_K ∖ A) ≤ ∫ F_K(z) min(1,W_K(z)) dμ(z).
```

## 2. Drop the two large coordinates separately

A delayed class of modulus m_i removes at most X/m_i integers through X. For a composite q_i>1 let its least prime factor be p_i. These p_i are distinct and 1/q_i≤1/p_i², so the reciprocals of the composite private factors are summable. The prime private factors form a subset of the primes. By [Mertens's prime-reciprocal theorem](https://doi.org/10.1515/crll.1874.78.46), the nonunit private reciprocal sum through X is O(log log X). For fixed 0<η<1 its sum on (X^(1−η),X] is at most −log(1−η)+o(1), since the composite contribution there tends to zero.

Put M=floor((log log X)²) for sufficiently large X. Throw away active rules with d_i>M: those with q_i>1 cost at most X·O(log log X)/M=o(X), because m_i≤X implies q_i≤X. Those with q_i=1 cost o(X) by the assumed summable subfamily. Separately, rules with q_i>X^(1−η) cost at most X(−log(1−η)+o(1)), since 1/m_i≤1/q_i. These are bounds on actual delayed hits, not an approximation to a profinite event. They require no assumption about residue labels.

## 3. Count all remaining fibers with one controlled error

Write D_X for the lcm of all the d_i≤M (use 1 if empty); D_X≤M!=X^o(1). Fix K first, so eventually the first K cores divide D_X. Put Q_K=product of the private factors of the first K rules. By hypothesis gcd(D_X,Q_K)=1, and for each i>K the nonunit q_i is coprime to both. The common prefix acceptance condition over the class z modulo D_X permits exactly Q_K F_K(z) residues modulo Q_K.

Let I_X be the remaining indices i>K with m_i≤X, d_i≤M, q_i≤X^(1−η). Its size is at most X^(1−η)+M: the nonunit private integers are distinct, and the unit-private surviving moduli are distinct integers at most M. For a fixed z, count using the periodic prefix in place of A_K (their discrepancy is bounded for fixed K).
* The total periodic prefix population in that class through X is at most (X/D_X)F_K(z)+Q_K.
* For each i∈I_X whose core contains z, the count of that population meeting the exclusion congruence is at most (X/D_X)F_K(z)/q_i+Q_K. This follows by CRT and counting each allowed residue once in a period D_X Q_K q_i, with at most one endpoint per allowed residue. Removing the delay only enlarges this bound.

Use either the first bound or the sum of the second bounds, whichever pays less in its main term. The resulting charge on this fiber is at most
```
(X/D_X) F_K(z) min(1, sum_{i∈I_X : z∈C_i} 1/q_i)
  + Q_K(1+|I_X|).
```
Summing errors over z costs D_X Q_K(1+|I_X|)=o(X) at fixed K and η. The average of the main term is exactly a Haar integral of functions of z modulo D_X, bounded above by the integral with W_K. Add the two discarded classes, take the upper limit in X, and then send η down to zero. This proves the claimed tail estimate.

At any z where the total weight Σ_{i:z∈C_i}1/q_i is finite, W_K(z) tends to zero. Where the total weight is infinite, F_K(z) tends to zero by 1−u≤exp(−u), including cuts with q_i=1. Dominated convergence gives vanishing upper natural tail error as K grows. Squeeze the counts of A by those of A_K to obtain d(A)=δ. Alternatively F_K min(1,W_K)≤(F_K−F_∞)/(1−e^(−1)) pointwise, which relates the arithmetic tail cost directly to the Haar prefix error.

## 4. Extensions and separation examples

- **Finite private coloring.** The conclusion still holds if the rules partition into finitely many families, each satisfying the hypotheses *within that family*. The full A_K minus A is contained in the union of the corresponding family tail errors. The answer is still the full Haar survivor mass, but cross-family overlaps need not admit a product formula.
- **Bounded reuse outside a finite prime set.** Fix a finite set S of primes. Suppose each modulus has at most r distinct primes outside S, and each outside prime occurs in at most b moduli. Use the S-smooth part for d_i. Color the private overlap graph with at most 1+r(b−1) colors, greedily; in each color the private parts are coprime. The unit-private moduli are S-smooth and their reciprocal sum is finite by a finite product of geometric series. No restriction on the S-smooth exponents or how their cylinders cross is needed.
- **Not a finite union of laminar cores, even on a two-prime grid.** For every distinct core d=2^u3^v with u,v≥1 choose a finite private prime bank, disjoint across d, whose reciprocal sum is at least d. Such banks exist by divergence of the prime reciprocals. Each rule forbids n≡0 modulo d and n≡1 modulo its private prime. Total reciprocal modulus mass diverges; all moduli share 6; no common integer shift generates all residues (it would have to be 1 modulo infinitely many primes and 0 modulo 6). For fixed u+v growing, the distinct zero classes intersect at 0 but are pairwise incomparable, giving cliques of arbitrary size in the crossing relation. Thus no finite laminar coloring exists. Every integer not divisible by 6 survives, so density is at least 5/6; any individual exclusion shows it is below 1. No count is charged to the lcm of two crossing cores as though it were itself a delayed modulus.
- **Remaining barrier.** Setting every q_i=1 would recapture arbitrary cores, but violates the summability assumption exactly in the hard case. Reusing private primes without a finite coloring also invalidates the prefix–one-test factorization. This is not a resolution of #25. The [finite-union-breadth result](https://github.com/eliottcassidy2000/math/commit/db3f44067523a2989daf8f8fd393283f80f9c5fd) controls some overlapping private families by a different hypothesis and only needs a logarithmic conclusion there. For context, [Chojecki](https://www.ulam.ai/research/erdos25.pdf) treats globally pairwise-coprime **full moduli** and the summable case; the shared cores here can be highly noncoprime.

## Archive transfers and arithmetic checks

- [June runner tope-wall split](https://github.com/eliottcassidy2000/math/commit/372a88c8c99b2777d15bf24e43ddd5a305fd49e9), HYP-2986: a boundary outcome must be tracked separately from the ambient cell. Here an integer hitting two delayed rules need not be delayed in their intersection. The old hostile crossing at 200 with common core lcm 432 remains a genuine endpoint; the proof pays for each arithmetic endpoint before aggregating fibers.
- [July tiling/class dictionary](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-1430-the-tiling-class-metagraph-dictionary-and-which-tricks-pay.md), THM-1430: keep the activation/order sidecar after projecting to a finite marked chart. The finite chart here preserves the prefix count and one private-tail increment, discarding multi-test order only because the fiber population caps it.
- [December joint Dickman block cover](https://github.com/eliottcassidy2000/math/commit/82899f5f544698915e8b9941b48aef6ede631b05): separating shared block addresses from independent coordinates matters for simultaneous tails. Here the independent prime reciprocal mass determines the only two moving cutoffs; no stochastic sieve assertion is needed.

Small Node.js replay of 38,880 per-fiber inequalities with crossing cores, unit-private tests, and sample lengths both below and above the combined core modulus. This is a control, not a substitute for the proof.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const R=(n)=>Array.from({length:n},(_,i)=>i),eq=(a,b)=>a===b;
const ck=(x,m)=>{if(!x)throw Error(m);}, mod=(x,m)=>(x%m+m)%m;
const raw=[[4,5],[9,7],[6,11],[12,13],[18,17],[36,19],[27,1],[16,1]];
let checks=0;
for(const seed of R(6)){
 const rows=raw.map(([d,q],j)=>({d,q,m:d*q,a:mod((seed+3)*(j+2)**2-37*j+5,d*q)})).sort((u,v)=>u.m-v.m);
 const D=rows.reduce((d,r)=>lcm(d,r.d),1); // crossing d=4,9; D may greatly exceed X
 for(const K of [1,3,4]){
  const prefix=rows.slice(0,K),tail=rows.slice(K),Q=prefix.reduce((s,r)=>s*r.q,1),L=tail.reduce((s,r)=>s*r.q,1);
  const A=R(D).map(z=>R(Q).filter(t=>prefix.every(r=>mod(z-r.a,r.d)||mod(t-r.a,r.q))).length);
  const cap=R(D).map(z=>Math.min(L,tail.reduce((s,r)=>s+(mod(z-r.a,r.d)?0:L/r.q),0)));
  for(const X of [36,79,200,432,1409]){
   const hits=new Array(D).fill(0);
   for(let n=1;n<=X;n++)if(prefix.every(r=>mod(n-r.a,r.m))&&tail.some(r=>n>=r.m&&!mod(n-r.a,r.m)))hits[n%D]++;
   for(const z of R(D)){
    ck(D*Q*L*(hits[z]-Q*(1+tail.length))<=X*A[z]*cap[z],'per-chart capped count');
    checks++;
   }
  }
 }
}
// The marked heavy crossing: both original rules are active at n=200,
// but treating their common class as delayed modulo 432 would discard it.
ck(eq(lcm(16,27),432)&&mod(200-40,80)===0&&mod(200-11,189)===0,'crossing');
console.log({chartChecks:checks});
```
