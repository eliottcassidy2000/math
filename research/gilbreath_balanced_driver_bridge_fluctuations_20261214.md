# Fixed-count shuffles narrow the random Gilbreath reset clock

Start from the [renewal-and-absorption atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/84150cf0ab4c4ff1e8adff9e062e2672fb249c97/abstract-concepts/gilbreath-random-driver-renewal-and-finite-reset.md) and [the fixed-word midpoint clock](https://github.com/eliottcassidy2000/math/commit/4236388c4d678d7a987b1d45481fe850b7d47239). A designed word, prescribed periodic order, iid letters, and a uniform shuffle of fixed counts are different models.

## The balanced bridge

Let N be even and uniformly shuffle N/2 copies each of 1 and 3. Start from the parity interval {d mod 2,d mod 2+2,…,d}. Write T_N for first singleton, infinity if none within the word. If d/(2N)→α in (0,1), then
```
    (T_N − d/2)/sqrt(N)  converges to  N(0, α(1−α)/4).
```
The chance of no reset before N is exponentially small. For iid fair drivers at the same starting height, the fluctuation variance on the sqrt(N) scale is α/4. Fixed counts thus suppress the iid variance by exactly the unused fraction 1−α, at first order. For example d=N gives limiting variance 1/16 rather than 1/8.

## Proof

Above ceiling 6 each fold preserves a normalized parity interval: the minimum output is 0 or 1 according to the new parity, and the maximum is the old ceiling minus the driver. At the first time τ such that S_τ≥d−6, where S_t is the sum of the first t drivers, the interval lies in [0,6]. It did not reset before τ. Let t=floor(d/2+u sqrt(N)). At that deterministic t, S_t=t+2H_t, where H_t is hypergeometric with N/2 successes in N positions. Its expectation is 2t and variance t(N−t)/(N−1). The [finite-population central limit theorem of Hájek](https://real.mtak.hu/200979/) applies, since both sampled and unsampled fractions have positive limits and the bounded two-value population has fixed positive variance. Monotonicity of S gives
```
   P(τ ≤ t) = P(S_t ≥ d−6) → Φ(2u/sqrt(α(1−α))).
```

To finish, fix α<β<γ<1. With exponentially high probability τ≤floor(β N) and a positive fraction of both driver letters remain unexposed at floor(γ N). These are fixed-time hypergeometric exponential tails (also obtained by bounding the binomial ratio in the exact hypergeometric mass). For all times up to floor(γ N) on that event, at least ηN ones remain for some fixed η>0, since remaining counts decrease. Any six consecutive ones synchronize a parity interval in [0,6]: [0,6] on the real line itself reaches [0,1] in at most five folds. For each six-slot test at a stopping time with at least ηN ones left, the conditional chance of all ones is at least (η/2)^6 for large N, using the actual remaining counts, not conditioning on the future event. Stop the tests if the count becomes too small or the γN cutoff is reached. The probability of L unsuccessful completed tests is at most (1−(η/2)^6)^L; accounting for the fixed-time exceptional events proves T_N−τ=O_p(1), and choosing L proportional to N proves exponential end-of-word failure. This gives the stated limit. Nothing here assumes iid or fixed-count sampling in the prime array.

## Finite control

The fixed-count state propagation keeps (number of ones already used, left endpoint, right endpoint); next-letter probabilities are their remaining multiplicities divided by the remaining length. For d=N, the conditional-on-reset means at N=80,160,320,640 are 42.455889, 82.477656, 162.488750, 322.494356. Variances divided by N are 0.181211, 0.124193, 0.093954, 0.078382. These floating-point replays are controls, not a proof of a second-order mean constant. The limiting indicator and variance coefficient above come from the proof.

```js
function solve(N,d){
 let J=new Map([[String([0,d%2,d]),1]]), p=0,m=0,v=0;
 for(let t=0;t<N;t++){
  const K=new Map();
  for(const [k,w] of J){
   const [l,L,U]=k.split(",").map(Number);
   for(const e of [1,3]){
    const rem=N/2-(e===1?l:t-l);if(!rem)continue;
    const g=w*rem/(N-t),b=Math.max(Math.abs(L-e),Math.abs(U-e));
    const a=e<L?L-e:e>U?e-U:(L+e)%2;
    if(a===b){p+=g;m+=g*(t+1);v+=g*(t+1)**2;}
    else{const h=String([l+(e===1),a,b]);K.set(h,(K.get(h)||0)+g);}
   }
  }
  J=K;
 }
 return [p,m/p,(v/p-(m/p)**2)/N];
}
for(const N of [80,160,320,640])console.log(N,solve(N,N));
```

The conditional-success clause in the finite variance is deliberate: the all-at-once fixed histogram does not imply that every finite ordering resets. For transfer to an arithmetic suffix one would need both finite-population scale fluctuations for the above-cap charge and an actual conditional supply of reset words below the cap.
