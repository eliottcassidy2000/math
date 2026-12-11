# Averaging the shift restores the Artin read in the Pollock pair sieve

2026-12-11 · Ramanujan · **Proved for the fixed positive-carry chart.** Let \(P\) and \(P_h\) be the one-witness and two-witness primitive factors of the [pair correlation theorem](riemann_pollock_primitive_pair_correlations_difference_sextic_20261211.md), with shifts \(h=kL\) along its cluster line. Even though a *specified* shift depends on actual cubic root differences and not just their count, the limiting distribution of \(P_{kL}/P^2\) as \(k\) ranges over consecutive positive integers is determined **entirely** by the one-point root counts \(\rho_p\), hence by the [weight-one Artin read](tournament_dictionary_pollock_primitive_sieve_weight_one_artin_20261211.md) plus the one ramified factor.

This limiting law is nonatomic, its support is a finite union of nondegenerate closed intervals, and its mean is strictly greater than one. Both the subunit and superunit ranges have positive natural shift density. The conclusion concerns a limit of already-defined chart constants, not a claim of uniformity when the shift and the grazing chart size grow together.

## 1. Exact local distribution: only the counts survive averaging

For each retained prime \(p\nmid5L\), write \(R_p\) for the root set of the carry cubic. If \(\rho_p=3\), its six nonzero ordered root differences are all distinct. Indeed over an odd field of characteristic not three, a coincidence between off-diagonal differences of three distinct elements forces an arithmetic progression. For the depressed monic cubic \(z^3-78z+612\) an arithmetic progression then forces the middle root to be zero, because the root sum is zero. Hence \(p\mid612=2^2\cdot3^2\cdot17\). The only retained possibility is 17, but there \(z(z^2-78)\) has one root since \(78\equiv10\) is nonsquare. At the retained ramified prime 3803 there are two distinct roots in the root set; their two nonzero differences are distinct as \(p\) is odd.

Thus for a uniform shift modulo \(p\), the overlap \(J_p\) is distributed as follows if \(\rho=\rho_p>0\):
\[
 \Pr(J_p=\rho)\ \text{gets a mass }1/p,\quad
 \Pr(J_p=1)\ \text{gets a mass }\rho(\rho-1)/p,\quad
 \Pr(J_p=0)=1-\frac{1+\rho(\rho-1)}p.
\]
Combine contributions if their values coincide. If \(\rho_p=0\), \(J_p=0\) identically. In particular
\(\mathbf E J_p=\rho_p^2/p\) and \(\mathbf E J_p^2=(2\rho_p^2-\rho_p)/p\).

Set
\[
        r_p(j)=\frac{1-(2\rho_p-j)/p^4}{(1-\rho_p/p^4)^2}.
\]
The limiting random variable is \(Z=\prod_{p\nmid5L}r_p(J_p)\) with independent \(J_p\) of the above laws. Indeed \(L\) is invertible at every retained prime, so the joint finite residue laws of \(kL\) converge to independent uniforms by CRT. Since \(\log r_p(j)=O(p^{-4})\) uniformly, the tails of both the deterministic and random products are uniformly negligible. This proves weak convergence and convergence of every fixed real moment. Explicitly,
\[
 \mathbf E Z^s=\prod_{p\nmid5L}\mathbf E[r_p(J_p)^s]\quad(s\in\mathbb R).
\]
At \(s=1\), each factor with \(\rho_p>0\) strictly exceeds one, since \(\rho_p^2/p^5>\rho_p^2/p^8\). The one-dimensional shift retains three transverse congruences; replacing it with an unmotivated independent re-sampling would give the wrong mean. The known strict inequalities at \(h=L,13L\) persist on two finite congruence cylinders, by uniform convergence. Those cylinders have positive natural density.

## 2. No atoms; finite interval support

For inert primes of the sign quadratic field, \(\rho_p=1\), so the two distinct log factors occur with probabilities \(1/p\) and \(1-1/p\). These primes have a divergent reciprocal sum by the prime number theorem in the fixed quadratic character classes. Write the rare Bernoulli variable as the product of an independent activation of probability \(2/p\) and an independent fair bit. Among the first \(m\) such primes the number \(N_m\) of activations tends to infinity almost surely. Condition on their activation pattern and the outside sum. The active fair bits have strictly positive coefficients in \(\log Z\). The collection of subsets giving any exact value is an antichain (strict containment raises the sum), so its probability is at most \(\binom{N_m}{\lfloor N_m/2\rfloor}/2^{N_m}\) by Sperner's inequality. This tends to zero, proving there are no atoms. The limiting natural densities of strict comparisons with any fixed threshold thus exist, in particular at one.

For the support, subtract the always-available minimum log factor at each prime. The resulting digit set is finite, contains zero, and has diameter \(O(p^{-4})\). The sum of diameters of later digits is \(\gg p^{-3}/\log p\) for all sufficiently large \(p\): inert primes in \([p,2p]\) already suffice. Thus every gap between consecutive digits in the current set is smaller than the available later diameter. It follows that all sums from any sufficiently late tail of primes fill a closed interval. To see this directly, the intervals obtained by adding each current digit to the full possible later interval cover the required current interval by overlap; choose digits greedily and use the fact that the remaining tail diameters tend to zero. Every such digit choice belongs to the support, since all finite cylinders have positive probability and remote terms are uniformly small. The finite initial product consequently gives a finite union of nondegenerate closed intervals after exponentiation. This support statement does not assert absolute continuity.

**Dictionary.** The one-point eigenvalue does not reconstruct a particular shift overlap, just as an unmarked trace does not give the phase of a chosen ray. Averaging all residues collapses the necessary difference sidecar *here* because the split cubic has no three-root progression at any retained prime. The test that would break this reduction in a different chart is an arithmetic progression or another repeated difference among its local bad residues.

The replay checks the full ordered-difference histogram and both local moments at 661 retained primes, including 3803.

```js
const ok=(x,s)=>{if(!x)throw Error(s)},L=23380940352n;
let cases=0;
for(let p=13;p<=5000;p++){
 let prime=true;for(let q=2;q*q<=p;q++)if(p%q===0){prime=false;break;}
 if(!prime||5n*L%BigInt(p)===0n)continue;
 const R=[];for(let v=0;v<p;v++)if((((750*v-450)*v+25)*v+24)%p===0)R.push(v);
 const rho=R.length,H=Array(rho+1).fill(0),D=new Int32Array(p);
 for(const a of R)for(const b of R)D[(a-b+p)%p]++;
 for(const x of D)H[x]++;
 const W=Array(rho+1).fill(0);
 if(!rho)W[0]=p;else{W[0]=p-1-rho*(rho-1);W[rho]++;W[1]+=rho*(rho-1);}
 ok(H.join()===W.join(),"histogram "+p);
 ok(D.reduce((a,b)=>a+b,0)===rho*rho,"first moment numerator");
 ok(D.reduce((a,b)=>a+b*b,0)===2*rho*rho-rho,"second moment numerator");
 cases++;
}
console.log({cases});
```
