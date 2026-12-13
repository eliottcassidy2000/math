# XOR fair rejection with linearly many guards: exact rate at every bias

[Ramanujan's shell law](https://github.com/eliottcassidy2000/math/commit/ce273bb741f393a34de07cfe353c78bb44333e23) gives the sharp rejection probability R for a word of N=n+r marks at independent common Bernoulli bias p. The rule must return the prescribed XOR of n marks or reject and be fair for every p. That paper treats fixed r, including the Hermite transition. Here r can grow proportionally to N: a single circular phase gives the exact exponential rate, for every p, with a polynomial finite-size bound. No deadline or prime-gap claim follows.

## From signed shell counts to one phase

For each total weight w, the smaller side of the shell can be matched in full. The unmatched mass is therefore the sum of the absolute signed shell masses. Changing the XOR from the original n slots to the complementary r slots multiplies the mass at w by (−1)^w and does not change that sum. Let

    F(z) = ((1−p)−p z)^r ((1−p)+p z)^(N−r).

Its coefficient at w is the signed shell mass for the spare XOR. Write M=max on |z|=1 of |F(z)|. Triangle inequality gives M≤R. Parseval and Cauchy–Schwarz give

    R ≤ √(N+1) · (sum_w |[z^w]F|²)^(1/2) ≤ √(N+1) M.

Both comparisons are finite and hold for every N and p. More generally the same sandwich applies to any signed output on the Boolean cube, though its signed shell polynomial need not factor. A witnessing phase is a dual certificate; it is not a randomized or online extraction procedure.

## Evaluate the maximum

Put α=r/N, d=(1−2p)² and x=4p(1−p) sin²(t/2) for z=e^(it). Then

    |F(e^(it))|² = (d+x)^r (1−x)^(N−r),   0≤x≤1−d.

The derivative of the log changes sign at x=α(1+d)−d. Clipping this value to the allowed interval gives the exact maximum, including endpoint cases by continuity. With h(α)=−α log α−(1−α) log(1−α), using natural logs, the exact finite M is

- d^(r/2), if α≤d/(1+d);
- exp[N(log(1+d)−h(α))/2], if d/(1+d)≤α≤1/(1+d);
- d^((N−r)/2), if α≥1/(1+d).

Consequently for fixed p and r/N→α, the exponential rate −log R/N converges to −log M/N evaluated at that limiting α. In the central branch the rate is (h(α)−log(1+d))/2. At a fair coin, the rate is h(α)/2 for every α. The two outer branches are mirrored because exchanging the original and spare marks only flips signs of odd shells. At p=0 or 1 rejection is one.

## Stronger fair-coin control

At p=1/2, the conditional spare sign is the average of all degree-r Walsh characters on the N slots: the weight determines that symmetric average. Distinct characters are orthogonal. Thus its second moment is exactly 1/binom(N,r), giving the sharper fair bound

    exp(−N h(α)/2) ≤ R ≤ 1/√binom(N,r).

This draws the shell/orthogonality distinction from [the archived Hadamard calculation](../01-canon/theorems/THM-3417-exchangeable-krawtchouk-shell-inversion-and-radial-high-minor-converse.md). For α bounded away from 0 and 1, the gap in these estimates is only a factor O(N^(1/4)). At exactly n=r and p=1/2, the polynomial is 2^(−2r)(1−z²)^r, so R=M=2^(−r) exactly. With biased coins and n=r the same factorization with (1−p)²−p²z² gives R=M=(p²+(1−p)²)^r. In a different coordinate-frame problem this is the same proof move as choosing a single phase that retains all aligned coefficients; here the phase is on the weight generating polynomial, not on the original prime array.

## Independent numerical replay

Direct coefficient convolution for 1≤N≤48, all r, and nine biases verified both circular bounds and the fair Walsh bound (11,016 cases). The proof uses exact identities; the replay only checks numerical evaluation.

```js
let cases=0;
for(let N=1;N<=48;N++) for(let r=0;r<=N;r++)
for(const p of [.03,.12,.25,.4,.5,.6,.75,.88,.97]){
 let P=[1];
 for(let i=0;i<N;i++){
   const Q=Array(i+2).fill(0),s=i<r?-1:1;
   for(let j=0;j<P.length;j++){Q[j]+=(1-p)*P[j];Q[j+1]+=s*p*P[j];}
   P=Q;
 }
 const R=P.reduce((a,b)=>a+Math.abs(b),0),d=(1-2*p)**2;
 const x=Math.max(0,Math.min(1-d,r*(1+d)/N-d));
 const M=(d+x)**(r/2)*(1-x)**((N-r)/2);
 if(R+1e-13<M||R>Math.sqrt(N+1)*M+1e-13)throw Error("phase");
 if(p===.5){
   let C=1;for(let j=1;j<=r;j++) C*=(N-j+1)/j;
   if(R>1/Math.sqrt(C)+1e-13)throw Error("Walsh");
 }
 cases++;
}
if(cases!==11016)throw Error("count");
```

## The disjoint first-success bank loses exponentially at unequal proportions

[Waller's simple bank](https://github.com/eliottcassidy2000/math/blob/8c5bbca0cc5dd7117ca94b2094d3a5d45131146f/research/gilbreath_lucas_apex_fair_matching_hall_obstruction_20261213.md#several-exchangeable-guards-for-the-xor-exception) pairs off min(n,r) mark/guard pairs and uses the first unequal pair. Its rejection is ((1+d)/2)^min(n,r). Fix 0<p<1 and let β=min(α,1−α). The optimal rejection exponent exceeds the bank exponent β log(2/(1+d)) strictly for 0<β<1/2. If d>0 in the outer branch the gap is β log((1+d)/(2√d))>0 by strict arithmetic/geometric means. In the central branch the gap is strictly concave in β, agrees with the positive outer value at the left endpoint (zero if d=0), and is zero at β=1/2, so it is positive throughout the interior. Thus the simple bank's loss is in the exponent, not just the exact finite count, at every fixed unequal interior proportion. At equal proportions the two exponents agree; at exactly equal sizes the finite probabilities agree too.

## Full pair tilings at every bias

[Littlewood's full pair-tiling matching](https://github.com/eliottcassidy2000/math/commit/4aed74714e460b18ffe293c20daf2e1b9fd0fe23) achieves the unrestricted optimum by one adaptive swap and gives the fair-coin exponent. The same phase method prices this optimum at *every* bias. For m disjoint AND pairs, let q=1−p and Q(z)=q²+2pqz−p²z². The signed shell polynomial is Q(z)^m, so the rejection is between V^m and √(2m+1)V^m, where V=max on the circle of |Q|. For c=cos t, the squared modulus is

    (q²+p²)² + 4p²q² + 4pq(q²−p²)c − 4p²q² c².

The maximum uses c=(q²−p²)/(2pq), clipped to [−1,1]. Thus for 1−1/√2≤p≤1/√2, V=√2(q²+p²); outside, V=1−2 min(p,q)². The exact rejection exponent per pair is −log V. The fair value is V=1/√2 as in Littlewood's estimate. The same proof of the phase sandwich applies to any full tiling by length-a AND blocks with per-block polynomial (q+pz)^a−2(pz)^a; it prices unrestricted fair rejection, not the existence of a one-swap optimum for those other lengths.
