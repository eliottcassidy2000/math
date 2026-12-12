# Fixing the number of Mersenne clocks does not move the Benford precision threshold

[The unconditional sharp scale](https://github.com/eliottcassidy2000/math/commit/76d8dadd3d108f644a3b290bc2edb1de66f42e0a) is b=o(log_B Y) fractional mantissa digits. It remains sharp after conditioning on a typical positive number r of selected degrees. The empty large-degree event is now distributed by a different law, and gives a more precise obstruction.

Use odd prime degrees p≤Y outside any fixed finite omitted set. Select p independently with probability 1/p, multiply the initial denominator by 2^p−1 for each selected p, and then condition on the total count being r. Set w_p=1/(p−1), W=Σw_p∼log log Y, and K=B^b. Fix an integer radix B not a power of two.

1. Uniformly when cW≤r≤CW for fixed 0<c<C, and uniformly in the independent initial phase law, the rounded law tends in total variation to the Benford histogram if log K=o(log Y). A bound is
     
       O_((B,c,C))(((log(K+2)+log log Y)/log Y)^c).

2. If r/W→τ∈(0,∞), the selected degree coordinates log p/log Y converge, away from zero, to the Poisson process on (0,1] with intensity τ dx/x. Thus the largest coordinate has limiting CDF u^τ for 0<u<1, and the sum of coordinates tends to a positive continuous variable S_τ with transform

       E exp(−t S_τ) = exp(τ∫_0^1 (exp(−tx)−1) dx/x),  t≥0.

3. At K≥Y^a for fixed a>0 and fixed finite initial support, the liminf TV distance from Benford is at least P(S_τ<a)>0. For 0<a≤1 this lower profile equals a^τ P(S_τ≤1). For K=Y^(a+o(1)) the limsup is at most (A_B a)^τ when a is small enough, for a fixed A_B. Thus the boundary distance has matching a^τ order as the positive exponent a decreases to zero (Y first). This is not a claim about distinguishing two initial laws at that boundary.

## Weighted distinct draws

The exact law of the selected r-set is proportional to the product of its w_p. Equivalently make r independent draws from probabilities w_p/W and condition on all addresses being different. The probability of this last event tends to

    C(τ)=∏_p (1+τw_p)e^(−τw_p)>0,

uniformly when r/W lies in a fixed compact positive interval (use C(r/W) in the approximation). For the first finitely many eligible addresses, their occupancies tend to independent Poisson variables of means τw_p, by the multinomial probability generating function. The chance of a collision anywhere else is at most binom(r,2) Σ_(p after the cutoff)(w_p/W)^2. That tail vanishes as the cutoff grows, uniformly on the compact interval. This is a direct weighted occupancy argument in the spirit of [Arratia–Goldstein–Gordon's birthday section](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/pacs-1.pdf#page=6); a uniform birthday approximation would give the wrong correction because the first small primes have nonvanishing occupancy. In particular the elementary symmetric normalization e_r(w) = (W^r/r!)(C(r/W)+o(1)).

The same multinomial generating function gives independent Poisson occupancies for finitely many disjoint intervals (a,b] away from zero: by the Mertens estimate their weights sum to log(b/a)+o(1). These intervals and any fixed collection of small-prime addresses are disjoint for large Y. Thus the Poisson interval counts are independent of the finite-address no-collision event in the limit; the tail collision bound removes all other restrictions. This proves the point process assertion and the maximum CDF. For the sum, discard degrees below Y^ε. Even after conditioning on distinctness its expected discarded normalized weight is at most a constant times

    (r/W) Σ_(p≤Y^ε) w_p log p/log Y = O(ε)+o(1).

Hence truncation followed by ε→0 proves the transform and convergence. The sum has no atoms: conditional on at least one Poisson point above ε, the sum of the points there is continuous and independent of the lower sum, and the complementary event has mass ε^τ. For a≤1 the event S_τ≤a excludes all points above a, of probability a^τ, and scaling the lower process by 1/a leaves exactly the original process. Positivity at 1 follows by excluding points above small ε and using Markov below ε.

## Fourier bound conditional on the count

Use the cutoff X to separate lower and higher degree primes. Write W_X for the lower weight. Conditional mass of no higher selected degree is

    P_quiet = e_r(w_≤X)/e_r(w) ≤ O_((c,C)) (W_X/W)^r.

Write F_lo(z,k)=∏_(p≤X)(1+z w_p e(kθ_p)), θ_p=log_B(2^p−1), and F_hi for the other factors. The nonempty part of the law at every nonzero frequency is exactly [z^r]F_lo(F_hi−1)/e_r(w). The Matveev–Vaughan bound from the unconditional proof gives F_hi−1=O(X^−η) on every bounded z-disk, for 1≤|k|≤X^ρ with fixed positive η,ρ. Its inputs are the power-saving prime-rotation tail and an O(X^−1) quadratic product error, unchanged by inserting bounded z. On |z|=r/W, use |F_lo|≤exp(rW_X/W). The coefficient bound and Stirling give

    |[z^r]F_lo(F_hi−1)/e_r(w)| ≪ √r X^−η exp(−(r/W)(W−W_X)).

The initial phase and binning are handled as in the unconditional proof: the interval discrepancy estimate costs at most O(K√r X^−γ) for a fixed γ>0, and the quiet component costs P_quiet. Take X=(max(K+2,log Y))^A with A large depending on B,c,C. Mertens gives exp(−c(W−W_X))≪(log X/log Y)^c, proving statement 1 (when X>Y the trivial bound suffices). The exponent A for the fixed power-scale limsup can be fixed depending only on B by taking A sufficiently large relative to γ. In fact take log X/log Y→Aa<1; P_quiet then tends to (Aa)^τ by the maximum limit, and the nonquiet discrepancy tends to zero. This complements typical-count polylogarithmic superpolynomial estimates, which are stronger at low resolution but do not locate the precision cutoff.

For the converse the degree product J=∏ selected p identifies the selected subset. On J≤Y^(a−ε) there are ≤Y^(a−ε) possible addresses. With a fixed finite initial law these occupy ≤L Y^(a−ε) bins, of Benford mass O_B(L Y^−ε). Their actual mass tends to P(S_τ≤a−ε). Let ε go down to zero for statement 3.

## Archive and finite replay

The [September Pascal outsider chart](https://github.com/eliottcassidy2000/math/commit/6c45459eb0cbf5cf7cd1e19c3c6a4c0477aa24e4) covers a larger union by splitting into literal cardinality layers rather than aggregating first. Here the transfer is to extract the exact r-th coefficient and remove the quiet event within that same layer. Its geometric safe-mass bound is not used. In the present dictionary the count r changes the normalized prime-degree point process but does not move the logarithmic Benford threshold. Exact rounded distinguishability between the original two old laws remains a separate problem.

This replay checks 14,892 weighted subsets across six fixed count layers, compares the maximum's cumulative weights with exact coefficient extraction, and counts small-product support explicitly. It does not numerically validate the limit.

```js
function exact(P,r){
 const to=512n, n=P.length, max=P.map(()=>0n);let total=0n,good=0n,checks=0;
 for(let mask=0;mask<(1<<n);mask++){
  let k=0,top=-1,j=1n,w=1n;
  for(let i=0;i<n;i++)if((mask>>i)&1){k++;top=i;j*=P[i]}else w*=P[i]-1n;
  if(k!==r)continue;checks++;total+=w;max[top]+=w;if(j<=to)good+=w;
 }
 let coeff=Array(r+1).fill(0n);coeff[0]=1n;
 let prefix=0n;
 for(let i=0;i<n;i++){
  coeff=coeff.map((a,k)=>a*(P[i]-1n)+(k?coeff[k-1]:0n));
  prefix+=max[i];
  const tail=P.slice(i+1).reduce((a,p)=>a*(p-1n),1n);
  if(prefix!==tail*coeff[r])throw Error("maximum prefix");
 }
 if(total!==coeff[r])throw Error("normalization");
 return {r,checks,total:String(total),good:String(good),prefix17: String(max.slice(0,4).reduce((a,b)=>a+b,0n))};
}
const P=[5n,7n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n];
console.log([1,2,3,4,5,6].map(r=>exact(P,r)));
```
