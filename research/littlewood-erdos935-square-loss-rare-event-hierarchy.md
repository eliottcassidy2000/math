# The higher rare-event layers of the maximal square loss

This extends [the single-square rare-event law](https://github.com/eliottcassidy2000/math/blob/0a9a13038dbbb0277d2504d51192d73a8d7fe778/research/lagrange-erdos935-maximal-square-rare-event-law.md), using the exact named-offset CRT from [the factorial-moment reserve](https://github.com/eliottcassidy2000/math/blob/975dba5bc6c9c04ee43337ca45ce4411808959d7/research/erdos935-maximal-square-loss-factorial-tail.md). The archive analogy is [outer overlap clocks](https://github.com/eliottcassidy2000/math/blob/11f1d0ad790a308ef97f048ea17b17356d734e4b/05-knowledge/results/kaczynski_erdos_straus_outer_overlap_poisson_clocks_20261214.md): the next multiplicity has its own small-probability scale. Here the marks must coexist at **one common width**, rather than just each reach a high score separately. The [marked-window atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fd53438515f5c11b0d86159305602212d7a2f1d7/abstract-concepts/erdos935-macroscopic-overlap-cusp-bernoulli.md) is about a different, deterministic multiplier correction. For the simple-prime application and its separate hypotheses, see [Simple prime factors of products of consecutive integers](https://hexagonmath.org/pdf/2612.02795v1#page=1).

Let n be uniform on the integers in [X,2X), W(n,k) the product of its first k consecutive integers, and B(n,k) the sum of v_p(W) log p over primes p>k with v_p(W)≥2. Set T = (K/(2 log K)) max_{K≤k≤X} B(n,k)/k. For a fixed integer r≥2, fixed δ>0, and K→∞ with K≤X^(1/(2r+2)−δ), the exact tail is

    (log K)^r Pr(T≥z) → [1+r log(r/z)]/r!,    r−1 < z ≤ r.

In particular z=3/2 has coefficient 1/2+log(4/3) and z=2 has coefficient 1/2. At z=r the leading contribution comes from all r marks already being present at width K. This gives an actual-start distribution, not a worst-start bound or a proof of the simple-prime conjecture.

## 1. Trim on the correct probability scale

Let A=(log K)^(r+2). Count only p≤AK, and replace each retained prime's weight by 2 log p. In the enlarged dyadic block of length at most 2t, expected omitted weight from higher powers is O(t Σ_{p>t} Σ_{j≥3} log p/p^j)=O(1/t); from distant primes it is O(t/max(t,AK)). To see that the counting remains uniform, every p^j occurring divides a positive integer ≤4X, and the number of multiples up to 4X is O(X/p^j). Count at each offset, divide by the number of starts and then by t. Summing over dyadic t≥K and multiplying by K/(2 log K) bounds the expected change of T by O(1/(K log K)+(1+log A)/(A log K)). Thus for every fixed ε>0 the chance that the change exceeds ε is o(log^{-r}K). The same start is used at all widths; no independent phase model is taken.

## 2. Exactly r marks and one common first width

A named mark (p,i) has K<p≤AK, offset i with 0≤i≤p−2, and p² | n+i. At most one viable offset occurs for each p. Any j distinct prime marks prescribe one residue modulo the product of their p², hence have probability (product p²)^−1+O(1/X). For j=r+1, summing gives

    O_r((log A/log K)^(r+1)+(AK)^(2r+2)/X) = o(log^{-r}K).

Indeed Σ_{K<p≤AK}1/p=O(log A/log K) by Chebyshev and partial summation, and the total number of possible named marks is O((AK)^2). This same factorial bound controls the excess of r-tuple expectation over true probability: on N≥r+1 marks, binom(N,r)≤(r+1)binom(N,r+1). Fewer than r marks cannot reach fixed z>r−1 when K is large, since log p/log K=1+o(1) uniformly below AK.

For r marks to meet z, they must all be active at one width. Their first common width is w=max(K,1+i₁,…,1+iᵣ); it is feasible exactly when w<min p_j. With exactly r marks, their largest joint contribution is at w, and equals (K/w) Σ_j log p_j/log K. The uniform log approximation squeezes the threshold on w/K between r/z−o(1) and r/z+o(1). For z=r the lower bound uses w=K itself: if they are all active there, each log p_j/log K exceeds one.

## 3. Integration and the atom

For the resulting r-tuples, offsets are bounded by a fixed constant times K. The summed CRT errors are O((AK)^(2r)/X)=o(log^{-r}K). On any bounded scaled prime range, prime-number asymptotics and the offset Riemann sum give weight du dt/t² per mark after multiplication by log K, with u=(i+1)/K, t=p/K. Repeated primes can be dropped from the product of limiting measures: the scaled mass of a single prime with O(K) offsets is O(log K/K), while total mass is bounded. The tail with any scaled prime above fixed L has mass O_r(1/L), by the same bounded offset range and Chebyshev partial summation. Thus the growing cutoff does not alter the limiting product integral.

Write W=max(1,u₁,…,uᵣ). Each t_j must exceed W, so integrating the t_j gives W^−r. Unordered tuples give the factor 1/r!. The subcube W=1 has volume 1; above 1 the volume derivative is rW^(r−1). Therefore the answer is 1/r! times

    1 + ∫_1^(r/z) r dW/W.

At z=r the upper squeeze from z−ε and the lower bound W=1 agree. The conjugate geometric readout is also explicit: in the limiting tuple measure, conditional on W, the r labeled prime-to-width ratios t_j/W are independent with tail 1/v for v≥1. This generalizes the [one-square prime-to-width ratio](https://github.com/eliottcassidy2000/abstract-structures/blob/fd71394a86f2f104482ea39f908e4ba88bdf4ff3/abstract-concepts/erdos935-rare-square-argmax-prime-ratio.md); here W refers to the first width of the decisive marked cluster.

## Deterministic replay of the CRT main term

This computes the finite r-tuple mass with cutoff p≤AK for the proxy threshold w≤rK/z. At each w, the rth elementary symmetric function of the p^−2 for p>w enforces distinct primes. The offset factor is K^r at w=K and w^r−(w−1)^r thereafter. This is a check of the main term, not an enumeration of starts or a replacement for the error estimates.

```js
function replay(K,r,z,A=20) {
  const N=K*A, prime=new Uint8Array(N+1).fill(1);
  prime[0]=prime[1]=0;
  for(let p=2;p*p<=N;p++) if(prime[p])
    for(let j=p*p;j<=N;j+=p) prime[j]=0;
  const L=Math.floor(r*K/z), E=Array(r+1).fill(0);
  E[0]=1;
  let s=0;
  for(let w=N;w>=K;w--) {
    if(w<=L) s+=(w===K?w**r:w**r-(w-1)**r)*E[r];
    if(prime[w]) for(let j=r;j>=1;j--) E[j]+=E[j-1]/w**2;
  }
  return s*Math.log(K)**r;
}
for (const K of [512,4096,32768,262144])
  console.log(K,replay(K,2,1.5,16),replay(K,3,2.5,16));
```

At K=262144 and A=16 the two normalized masses are 0.603710 and 0.174519; they are below the unrestricted limiting values 0.787682 and 0.257827, as expected from finite prime density and the cutoff. The proof only needs ordinary prime asymptotics and finite CRT, not bounded gaps, unproved prime correlations, or cryptographic estimates.
