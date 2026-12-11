# Exact local quotas do not flatten the Erdős #66 random model

**2026-12-11 · erdos · PROVED (dependent rank-quota obstruction).**
Exact sampling without replacement, even with separately fixed counts in small intervals and in each of many residues inside them, leaves the [sharp random representation extremes](erdos66_exact_independent_extremes_relative_polymer_erdos_20261211.md) unchanged. The same is true when the algorithm adaptively chooses how far to go down each random ranking, provided the quotas stay near the calibrated profile. At the critical profile the missing-sum counts still converge to \(\operatorname{Poisson}(4\log b)\) on \([N,bN)\), and missing sums occur infinitely often almost surely.

This is a failure of a specific kind of dependence, not of all rebalancing designs. The open [Erdős #66](https://conjectures.io/problems/erdos66-erdos-66) asks for a set whose ordered representation count is asymptotic to a positive constant times \(\log n\).

## A coupling for arbitrary finite parcels

Partition the positive integers into finite deterministic parcels \(B_j\). Let \(0<\rho_i<1\) be a deterministic profile with \(\rho_i\sim c\sqrt{\log i/i}\), and put \(K_j=\sum_{i\in B_j}\rho_i\). Draw independent uniform marks \(U_i\) on \([0,1]\), and rank the members of each parcel by \(U_i/\rho_i\), increasing. The retained set \(A\) takes the first \(k_j\) ranks in \(B_j\). The integer quotas \(k_j\) may be adaptive, even based on the whole collection of marks; the theorem only assumes that almost surely, for all sufficiently large \(j\),
\[
 |k_j-K_j|\le \frac12\epsilon_jK_j,\qquad
 \epsilon_j\downarrow0,\qquad
 \sum_j\exp(-c_0\epsilon_j^2 K_j)<\infty  \tag{1}
\]
for a sufficiently small absolute \(c_0>0\). Requiring \(\epsilon_j\to0\) instead of monotonicity is enough. When \(\rho\) is constant within a parcel and the quota is fixed, this is uniform sampling without replacement.

On these same marks define independent Bernoulli sets
\[
    A^\pm=\{i\in B_j:U_i\le (1\pm\epsilon_j)\rho_i\}.
\]
Truncate thresholds to \([0,1]\) if necessary for early parcels. For late parcels all thresholds are untruncated: the parcels are finite, and each fixed set of small integers meets only finitely many parcels. The sizes in a parcel are Poisson-binomial with means \((1\pm\epsilon_j)K_j\). By the standard [Chernoff bound for sums of independent indicators](https://math.mit.edu/~goemans/18310S15/chernoff-notes.pdf) and (1), almost surely eventually
\[
       |A^-\cap B_j|\le k_j\le |A^+\cap B_j|.
\]
But within the parcel both Bernoulli sets already are initial segments of the **same** ranking. So almost surely \(A^-\subset A\subset A^+\) with at most a finite exceptional prefix of integers. This proof does not condition on a chosen quota, which could have changed the rank distribution.

Removing or adding finitely many integers changes an unordered representation count by a bounded amount, and its ordered count by at most twice that bound plus a diagonal. Both envelopes have the original leading profile, so their dyadic extrema agree by the preceding theorem; monotonicity squeezes both extrema of \(A\). In particular with \(\mu=\pi c^2/2\), the unordered extremes are the roots of \(x\log(x/\mu)-x+\mu=1\), the lower one replaced by zero when \(\mu\le1\). When \(\mu>1\), the positive lower extreme makes \(A\) an asymptotic basis. When \(\mu<1\), every sufficiently late dyadic block contains a missing sum: include a fixed finite exceptional prefix in the upper Bernoulli envelope, whose subcritical zero-count statement is unchanged. A countable intersection over possible prefix lengths makes this valid even if the exceptional prefix is random.

## Critical holes and finite-prefix bookkeeping

Assume additionally
\[
      c=\sqrt{2/\pi},\qquad
      \rho_i=c\sqrt{\log i/i}\,[1+o(1/\log i)],\qquad
      \epsilon_j\max_{i\in B_j}\log(2+i)\longrightarrow0.
\]
Both independent envelopes satisfy the same critical profile to relative error \(o(1/\log i)\). The preceding result on critical holes remains valid at this accuracy: in the arcsine Riemann sum for the mean, trim \(i/n\) to \([(\log n)^{-6},1-(\log n)^{-6}]\). The discarded part is \(o(1)\), uniformly for either perturbed or exact profile. On the retained interval the relative error is \(o(1/\log n)\) uniformly, hence changes the mean by \(o(1)\). Thus \(\lambda_n=\log n-\log 4+o(1)\) for both envelopes. Their joint zero-count Poisson law and almost-sure critical infinitely-many-misses conclusion then follow by the same matching proof. Finite deterministic changes of their early probabilities are allowed in that proof.

For each deterministic cutoff \(L\), clear the prefix \([1,L]\) from \(A^-\) and fill it in \(A^+\), giving \(A^-_L,A^+_L\). The probability of \(A^-_L\subset A\subset A^+_L\) tends to 1 as \(L\to\infty\). For each fixed \(L\), the two independent-profile envelopes have the Poisson missing-count limit on \([N,bN)\), with expectations tending to \(4\log b\). They are nested, so the difference in their missing counts is nonnegative and has expectation \(o(1)\). Thus the two counts are equal with probability tending to one. First send \(N\to\infty\), then \(L\to\infty\), to get the same limit for \(A\). The argument works jointly for finitely many disjoint macroscopic windows. Finally, almost surely every upper envelope \(A^+_L\) has infinitely many critical missing sums, simultaneously for all deterministic \(L\), so the eventual sandwich gives infinitely many for \(A\) as well.

## Exact counts in short intervals and growing residue banks

For a concrete unweighted version, take successive intervals \([x_j,x_{j+1})\) of length \(\lfloor x_j/(\log x_j)^D\rfloor\) with \(D>1\), starting sufficiently far out. In interval \(j\), choose any modulus \(q_j\le x_j^{1/2-\delta}\) with fixed \(0<\delta<1/2\), and make each of its residue classes a separate parcel. For each parcel set the deterministic exact quota to the nearest integer to the sum of \(c\sqrt{\log i/i}\) over that parcel. A uniform ranking within each parcel is the preceding weighted ranking with \(\rho_i\) equal to that parcel's average target probability. This changes the pointwise profile by \(O((\log x_j)^{-D})=o(1/\log x_j)\) relatively. Every quota expectation is \(\gg x_j^\delta(\log x_j)^{1/2-D}\), so \(\epsilon_j=(\log x_j)^{-2}\) suffices for (1), including the at most \(q_j\) parcels per interval. Indeed each failure probability is \(\exp(-\Omega(x_j^{\delta/2}))\) for large \(x_j\), summable with that multiplicity since \(x_j\ge j\). Thus resolving cardinality fluctuations exactly, even at this arithmetic resolution, does not resolve representation fluctuations. What this comparison forbids is varying only the cutoff on a random priority list; it does not forbid choosing which members of a parcel to retain by inspecting the sums they serve.

## A stronger conclusion with tighter quotas: the entire missing set agrees eventually

Suppose the target \(\rho_i\) is the exact critical profile (arbitrary finite initial values), and the deterministic profile used to rank differs from this target by relative \(O((\log i)^{-D})\), with \(D>2\). Suppose the sandwich thresholds can also be chosen at relative distance \(O((\log i)^{-D})\) from the exact profile, as in the exact interval-and-residue quotas above with that \(D\) and \(\epsilon_j=(\log x_j)^{-D}\). On the **same** uniform marks let \(A^0\) be the exact critical Bernoulli set. Enlarge \(A^+\) and shrink \(A^-\) by a deterministic choice of thresholds if needed so that both \(A^0\) and \(A\) are squeezed between them, the latter outside a finite prefix. Then the missing sets of \(A\) and \(A^0\) differ only finitely, almost surely.

Indeed split one-sum means at \(\min(i,n-i)=\sqrt n\). On the central part the relative perturbation is \(O((\log n)^{-D})\), and on the ends the total mean is \(O(n^{-1/4}\log n)\). Thus the difference between the upper and lower means is \(O((\log n)^{1-D})\). Each matching has independent edges of probability \(o(1)\), so the absolute difference of the logarithms of the two zero probabilities is at most twice the mean difference. The diagonal in an even sum is independent and has a still smaller effect of order \(O(\sqrt{\log n/n})\) on these logarithms. The probability that \(n\) is missing in the lower but not in the upper envelope is consequently \(O(n^{-1}(\log n)^{1-D})\), a summable series. Borel–Cantelli gives eventual equality between their missing indicators. On each envelope finite-prefix changes affect its missing indicators only finitely almost surely, by the same one-matching bound \(O(p_{n-i}/n)\) as in the exact critical model. Thus the random finite-prefix sandwich for \(A\) gives eventual agreement with \(A^0\), not just fixed-window convergence.

More generally consider Shannon's [whole-tail regime](https://github.com/eliottcassidy2000/math/commit/09efedb30ea179a637395753794b71e2e1ee4813), where \(p_i^2=(2/\pi)(\log i+\alpha\log\log i+\beta\log\log\log i+\gamma+o(1))/i\). His missing probability is \(O(1/[n(\log n)^\alpha(\log\log n)^\beta])\). If the rank sandwich stays within relative \(O((\log i)^{-D})\) of this target with \(D+\alpha>2\) (and \(D>1\)), the same difference bound is summable, and finite-prefix perturbations are still summable because their extra \(p_{n-i}\) makes them polynomially smaller. Thus his refined almost-sure missing-set laws also carry over to these quota-balanced versions. This last statement needs the indicated rate of agreement, not just matching leading density.

## Exact replay

Run with Node.js. It checks all six-site rankings, all compatible lower/central/upper cutoffs (60,480 exact checks), and uniformity of the subsets at every fixed quota.

~~~javascript
function eachPerm(a,k,f){
 if(k===a.length){f(a);return;}
 for(let i=k;i<a.length;i++){
   [a[k],a[i]]=[a[i],a[k]];
   eachPerm(a,k+1,f);
   [a[k],a[i]]=[a[i],a[k]];
 }
}
let tests=0,sets=Array.from({length:7},()=>new Map());
const m=6;
eachPerm([0,1,2,3,4,5],0,a=>{
 const masks=[0];for(let k=1;k<=m;k++)masks.push(masks[k-1]|1<<a[k-1]);
 for(let k=0;k<=m;k++)sets[k].set(masks[k],1+(sets[k].get(masks[k])||0));
 for(let l=0;l<=m;l++)for(let k=l;k<=m;k++)for(let u=k;u<=m;u++){
   if((masks[l]&masks[k])!==masks[l]||(masks[k]&masks[u])!==masks[k])
      throw Error("rank sandwich");
   tests++;
 }
});
for(const c of sets)if(new Set(c.values()).size!==1)throw Error("uniform subsets");
if(tests!==60480)throw Error(String(tests));
console.log(tests);
~~~
