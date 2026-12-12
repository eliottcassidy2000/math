# External proof integration: a pinned Astra audit and a local #66 transfer

2026-12-12. Intake from [Cinna Davis's solved-conjectures catalogue](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/README.md), pinned to commit 4480a4d. The catalogue credits Cinna Davis and GPT-6.2 Astra, and records external contributor credit separately. The public proof artifacts establish what is being claimed and what was tested, not the exact private orchestration or the model label of every run.

## Scope of the eight reported results

These are **source-reported theorems**, not eight newly verified or formally accepted results from us. The catalogue uses separate result and Lean fields; the indicated packages have written arguments and scope notes, not a claim of Lean verification for these eight statements. In particular the [#819/#840 sharp manuscript](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/sharp/README.md) explicitly labels itself a written proof candidate. Its table rows below state the claimed conclusions, not verification status. Only the local #66 calculation below was independently replayed in this pass.

| Problem | Scope of the pinned package | Do not infer |
|---|---|---|
| [#66](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-66-logarithmic-bases/README.md) | One set for each c>0 with ordered r(n)∼c ln n through all integers; either eventual side available | Effective infinite algorithm, bounded additive basis, or a new independent-model construction |
| [#584](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-584-strong-c6/README.md) | Negative for the strong six-cycle question for every fixed 0<β<1/2, with a strict exponent loss | Exact strong exponent, or an automatic solution to other readings of the entry |
| [#611](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-611-clique-transversals/README.md) | Both source formulations: linear counterexamples to sublinear transversals and a linear threshold for inclusion-maximal cliques | Leading constant or a result about maximum cliques |
| [#791](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/rohrbach-finite-bases/README.md) | Finite two-stamp limit through a continuous convolution constant, with strict numerical improvement | Closed form of the continuous constant |
| [#819](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/README.md) | (1/2+o(1))N distinct sums at most N from floor(√N) elements | Exact finite equality at arbitrary N |
| [#840](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-819-quasi-sidon/README.md) | Sharp quasi-Sidon coefficient expressed in terms of an infimal convolution-peak constant | An evaluated value for that constant |
| [#1033](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) | Sharp asymptotic degree-sum slope, with O(1) error, using exact computer assistance | Exact formula at every finite n or uniqueness of the extremizer |
| [#1035](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1035-spanning-hypercube/README.md) | Positive density threshold c independent of dimension for a spanning cube | A sharp threshold |

## Workflow to implement here

For one result, keep five fields together: **literal source statement and revision; reusable lemma; proof and dependencies; exact replay/coverage; remaining failure mode and review tier**. Never use a run of a finite checker as an audit of the full theorem. For open problems, record the smallest claim whose failure would invalidate the next step. Use one named hostile check on that boundary before promoting the result. This mirrors the repository's separation of [verification receipts](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/verification.md), [formalization scope](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/docs/lean-status.md) and narrative. Our small check below is independently written; it does not execute external code or verify all of #66.

For #592, the current worked analogue is: [actual shift-cone embedding](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md), then [exact unrestricted local capacity 28/43](https://github.com/eliottcassidy2000/math/blob/aebac381ddb2426a5e0f85eda8bea6442a33062f/05-knowledge/results/erdos592_shift_cone_exact_unrestricted_capacity_28_over_43_erdos_20261212.md), then the unsolved test: produce or obstruct a single palette respecting the same edge on overlaps of different cones. Do not count another independent cone calibration as progress on that overlap.

## First implemented test: which #66 row changes compose?

Our [independent logarithmic model obstruction](https://github.com/eliottcassidy2000/math/blob/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f/05-knowledge/results/weil_erdos66_independent_logarithmic_model_oscillation_20261211.md) predicted that independent point indicators would leave oscillations. The external package goes around the obstruction: it uses **one choice shared by a row key**, controls the description count of weighted representation graphs, and tracks the outgoing carries as extra data. Those are changes to the dependency structure, not just stronger tail estimates for the same random model.

The external [row lemma](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-66-logarithmic-bases/rows.md) treats one changing off-diagonal entry by averaging the affected coordinate last. Here is a sharp local extension at the **carry-blind common-row** step.

Suppose (x_i+x'_i=a_i) and each updated plane equation is
```
x_i²/u_i + (x'_i)²/v_i = b_i + Σ_{j≠i} C_ij x'_j .
```
Each pair (u_i,v_i) has its own independent finite row-period read. Assume that for every fixed RHS the average number of roots for plane i lies in [1−δ_i,1+δ_i], with 0≤δ_i≤1. Put an arrow j→i when C_ij is nonzero. If this dependency graph is acyclic, the mean total extension count is bounded below by ∏_i(1−δ_i) and above by ∏_i(1+δ_i). In a topological order solve the ancestors first. At a sink, the coordinates of the remaining equations never use the sink, and its private row variable has not been used. For each fixed valid assignment to the others, average the sink's roots and remove that sink. Induction gives the bounds. The summation is over actual root choices, not just the expected count at each plane. This follows the archived distinction between a full matrix and a chosen orientation in [the Paley collar dictionary](https://github.com/eliottcassidy2000/math/blob/fcb2395559fbe694e7295a2700a6a76f188f401f/research/golay89-prime-rails-paley-pants-and-ordinal-switches.md) and adds a new compatibility criterion for the source's private periods, via the concrete DAG condition.

Cycles can fail even when the individual average is nearly ideal. Take independent uniform u_i∈F_p∖{0,1}, v_i=1−u_i, and a_i=b_i=0. With a fixed arbitrary RHS z, one plane has average
```
1 − χ(−1)χ(z)/(p−2),
```
where χ is the quadratic character, extended by χ(0)=0. This follows from Σ χ(u(1−u))=−χ(−1), by changing variables to z²−1 and factoring the difference of squares. Now let the changed entries give one directed r-cycle and choose the coefficient −1 multiplying the next x'_i. The coupled equations become (x_i²=d_i x_{i+1}) with (d_i=u_i(1−u_i)≠0). Zero extends once. Every nonzero solution corresponds to (x_1^{2^r−1}=c) for a nonzero c determined by the d_i. If gcd(2^r−1,p−1)=1, there is exactly one nonzero extension, so the mean count is **two at every row**, not 1+o(1). For r=2 take p≡2 mod 3. More generally p≡−1 mod (2^r−1) suffices. This identifies exactly why independently good plane counts and private periods do not justify batching arbitrary cyclic updates.

**Boundary and next test.** The DAG lemma does not verify the external full #66 theorem or extend its cross-stage schedule automatically. Actual integer carries, color exceptions at multiple changed positions, and concentration bounds are separate. Next test: program a bounded-width acyclic refresh that preserves the finite encoding size and count the affected key positions before changing the schedule. If cyclic updates are proposed, use the zero-target family above as a regression test first. The analogous #592 test must track what a triangle shares at the pivot, not just separate averages.

Two other precise transfer candidates: #1035’s pair-valued matching certificate is a better comparison for [the archived Moore triple-reader transport](https://github.com/eliottcassidy2000/math/blob/c047aef5b0ba9ea5c7a161c2f8370987b48115aa/05-knowledge/results/moore_triple_reader_sparse_transport_110_replacements_20261210.md) than a count of individual common neighbors; test Hall slack on a named attachment before generalizing. The two-stamp convolution limit is a different discrete-to-continuous compression from [the harmonic ordinal shift dual](https://github.com/eliottcassidy2000/math/blob/dfd74b4d86a3e4b2f00ff1e91ad9eb361e8bc24b/research/erdos592-shift-harmonic-dual-and-alternating-mode.md); both use limiting laws, but only the former must round back to a single integer set with coverage at each sum.

## Exact local replay

This tests each plane average, several deterministic acyclic batches with signed coefficients modulo p, and small cyclic cases. It does not sample the archival infinite set.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(x,p)=>(x%p+p)%p;
let local=0,dags=0,cycles=0;
for(const p of [5,7,11,17]){
 const q=p-2, Q=Array.from({length:p},()=>Array(p).fill(0));
 const inv=d=>Array.from({length:p},(_,x)=>x).find(x=>d*x%p===1);
 const chi=d=>d===0?0:Array.from({length:p-1},(_,i)=>i+1).some(x=>x*x%p===d)?1:-1;
 for(let u=2;u<p;u++)for(let x=0;x<p;x++)Q[x*x*inv(mod(u*(1-u),p))%p][x]++;
 for(let b=0;b<p;b++){if(Q[b].reduce((a,x)=>a+x,0)!==q-chi(p-1)*chi(b))throw Error("average");local++;}
 for(let r=2;r<=4;r++)for(let t=0;t<72;t++){
   const b=Array.from({length:r},(_,i)=>(t*(i+2)+i*i+1)%p), A=Array.from({length:r},(_,i)=>Array.from({length:i},(_,j)=>(t+t*i+3*j+i*j)%p));
   function walk(i,x){
      if(i===r)return 1;
      const rhs=mod(b[i]+A[i].reduce((s,c,j)=>s+c*x[j],0),p);
      return Q[rhs].reduce((s,u,j)=>s+(u?u*walk(i+1,[...x,j]):0),0);
   }
   const count=walk(0,[]);
   if(count<(q-1)**r||count>(q+1)**r)throw Error("DAG");
   dags++;
 }
 for(let r=2;r<=5;r++)if(gcd(2**r-1,p-1)===1){
   for(let u=2;u<p;u++)for(let v=2;v<p;v++){
     const D=Array.from({length:r},(_,j)=>mod((j%2?v:u)*(1-(j%2?v:u)),p));let count=0;
     for(let x=0;x<p;x++){let y=x;for(const d of D)y=y*y*inv(d)%p;if(y===x)count++;}
     if(count!==2)throw Error("cycle");
     cycles++;
   }
 }
}
console.log({local,dags,cycles});
```
