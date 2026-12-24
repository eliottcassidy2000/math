# A mismatch-walk area bound for priced odd-run budgets

This combines the [sharp odd-clock allocation](https://github.com/eliottcassidy2000/each-problem/commit/b2b509d408c622ce52eb26d360683d3fd88819cf) and the [Plasma gap-walk lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/late_parities.tex#L107-L172). It is a finite-residue statement, not the permanent-pair extraction hypothesis.

For a synchronized positive pair at most X, with fixed starting gap Δ>0, observe until the first correction threshold H (or any earlier stopping boundary satisfying the tariff hypotheses). Suppose it has at most m mismatches. At each matching-run start let h_j be the signed difference of odd counts after j mismatches. Put
 K=max(0,ceil(log2(2X(m+1)/Δ))).
For the first-correction setting of the linked notes, one can retain an odd-slot budget
 s ≤ m+(m+1)(K+1)+log2(3) Σ_(j=0)^m |h_j|,
where only actual mismatch indices contribute to the sum (zero after the final observed run). Indeed there is at most one run per mismatch index, its V is at most 2X3^|h_j|, and the peer's capped odd-tail estimate is V/2^(k+1). Choose k=min(t,K+ceil(|h_j|log2(3))); each discarded tail is ≤Δ/(2(m+1)). Counting the retained odds and the individual mismatches gives the inequality, valid even when the choice of qualifying trajectory depends on the future.

## Probabilistic area control

Take a fixed integer shift Δ and Haar input Y in Z_2, comparing Y and Y+Δ. At each ordinary time the event that parities mismatch is determined by the already revealed low bits of Y; conditional on this event, the new odd-count increment is an unbiased sign. This is the exact source-labeled gap walk in the Plasma lemma, not two independent Collatz trajectories.

For any fixed horizon n, read mismatches until time n or the m-th mismatch. Extend the sequence with independent fair signs after it stops. Predictability and the fair unread bit imply the completed sequence has iid Rademacher law. This couples every actually observed mismatch area through the horizon to
 A_m=Σ_(j=1)^m |S_j|, S_j=ε_1+...+ε_j.
The bound applies to the qualifying pair without conditioning on its synchronizing or reaching a correction threshold.

Exact mean:
 E A_m=Σ_(j=1)^m j*binom(j−1,floor((j−1)/2))/2^(j−1)
       =(2/3) sqrt(2/π) m^(3/2)+O(sqrt(m)).
The identity is the standard telescoping binomial expectation of |S_j|, and Stirling plus summation gives the asymptotic. Changing ε_i alters the area by at most 2(m−i+1). The bounded-differences martingale estimate gives
 Pr(A_m≥ E A_m+u) ≤ exp(−u²/(2Σ_(i=1)^m i²)).
For completeness, reveal signs one at a time, apply the exponential Hoeffding bound to each centered conditional increment with range length ≤2(m−i+1), multiply and optimize the exponential parameter.

Thus with probability ≥1−δ the total priced budget above is O(m log(2X(m+1)/Δ)+m^(3/2)(1+sqrt(log(1/δ)))). When Δ is comparable to X, this replaces the worst-case quadratic mismatch tariff by a typical m^(3/2) tariff. An exact consequence for fixed positive shifts and starting values uniform on any interval of N consecutive integers: the exceptional fraction for a fixed ordinary horizon n is at most δ+2^n/N, since the imbalance read through n depends only on Y mod 2^n and interval residue masses differ from uniform by at most 2^n/N in total variation. Restricting afterward to pairs meeting the first-threshold hypotheses *does not* imply the same conditional exceptional fraction: the extracted population could lie entirely in the exceptional set. Likewise long horizons with 2^n comparable to N lose the transfer.

With the [population height assumption](https://github.com/eliottcassidy2000/each-problem/commit/edbdbcb04bd0fad78ef904f2d491a088fb740979), on a selected pair obeying this area bound the necessary condition νs²>(7G/12)^3 survives. For Δ comparable to X and fixed δ, this implies m+1=Ω(G/ν^(1/3)) in the regime where the m^(3/2) term dominates. This is a conditional mismatch floor, not a way to select the pair.

## Archive connections
[Dyadic parity breaks](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_dyadic_energy_breaks_20261013.md) distinguish the event clock from ordinary integer time; [source-preserving ternary refinement](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/collatz_wavelet_energy_20261013d.md) retains the covariance that independent noise loses; [exceptional-address Cantor cells](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/controllers/EXCEPTIONAL_CANTOR_RECURRENCE.md) explain why Haar sparsity alone cannot exclude selected positive sources. The concrete transfer test is whether permanent-component extraction can be made before observing the unread bits, or with a subexponential enough conditioning cost in this area tail.

## Exact replay
Through twelve ordinary steps over shifts 1..32 and 4096 representatives, the stopped prefix counts never exceed the completed iid counts, the final increment at each actual mismatch is balanced, and the total actual area is bounded by the fair-walk mean. 131072 starts and 19690 nonempty prefix checks.
```js
let checked=0, prefixes=0;const n=12,N=2**n;
for(let delta=1;delta<=32;delta++){
 const F=Array.from({length:n+1},()=>new Map());
 let area=0;
 for(let x=1;x<=N;x++){let a=x,b=x+delta,w=0,j=0,h=0;for(let i=0;i<n;i++){const ea=a%2,eb=b%2;if(ea!==eb){w=2*w+eb;j++;h+=eb-ea;area+=Math.abs(h);F[j].set(w,(F[j].get(w)||0)+1)}a=ea?(3*a+1)/2:a/2;b=eb?(3*b+1)/2:b/2;}checked++;}
 let fairBound=0;
 for(let j=1;j<=n;j++){for(const [w,z] of F[j]){if(z>2**(n-j)||z!==(F[j].get(w^1)||0))throw Error("prefix");prefixes++}let sum=0;for(let w=0;w<2**j;w++){let s=-j;for(let z=w;z;z&=z-1)s+=2;sum+=Math.abs(s)}fairBound+=sum*2**(n-j);}
 if(area>fairBound)throw Error("area");
}
if(checked!==131072||prefixes!==19690)throw Error('census');
```
