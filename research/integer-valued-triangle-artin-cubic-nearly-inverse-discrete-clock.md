# Nearly inverse-length error for the discrete signed cubic clock

[Euler’s balanced two-power clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/430dd092dd15e830cef6a6a22d91fdfd194d82d3/sources/split-witt-artin-cubic-balanced-discrete-clock.md) reaches O(N^(−1/2+ε)) for each fixed unmatched spectral triple. The square-root compromise is unnecessary: apply the first-derivative test directly to the **discrete** phases, without comparing to an integral or treating the drift as an arbitrary amplitude.

Let L(n)=log(n+3), and choose any constants a>b>0. Set

    t_n = n + n/L(n)^a,     v_n = n/L(n)^b.

Use the [one-clock cubic comparison](https://github.com/eliottcassidy2000/math/blob/c6ea55d0ac726c8160347e76dacf74f417115bf5/research/integer-valued-triangle-artin-cubic-one-clock-split-window.md) at t_n+s, t_n−v_n, v_n. Its latest input is N+N/L(N)^a+|s|, and the same signed cubes survive. For a fixed finite spectrum, the normalized error of the nondiagonal terms is **O((log N)^a/N)**. The exponent a can be any positive number. One can replace log by an iterated log, with the same bound O(L(N)^a/N). Constants depend on the fixed spectral differences and on the two chosen exponents; no separation-free rate is claimed for the full Artin response.

## The directly discrete bound

A triple of spectral frequencies has phase A t_n+B v_n, where A=γ−η and B=η−κ, plus the fixed lag phase. Write f_c(x)=x/L(x)^c. In the actual discrete phase,

    A n + A f_a(n) + B f_b(n),

the derivative tends to A, and
`f_c′(x)∼L(x)^(−c)`, `f_c″(x)∼−c L′(x)L(x)^(−c−1)`.
These hold for the stated log and iterated logs by differentiating (more generally, require xL′/L→0 and xL″/L′→−1). Hence any nonzero combination is eventually monotone in its derivative, with the b-term dominating if B≠0.

Use the elementary monotone-increment geometric bound. If the consecutive phase increments stay at distance ≥λ from 2πZ in one gap between consecutive multiples, rewrite each exponential as its successive difference divided by 1−exp(i increment); summation by parts gives O(1/λ). The total variation of the reciprocal is O(1/λ), because on that gap it is 1/2+(i/2)cot(increment/2) with monotone cotangent. The same bound applies to increments of a smooth phase whose derivative has the analogous monotonicity and separation.

- If A is not a multiple of 2π, the phase derivative is eventually a fixed positive distance from 2πZ. The unnormalized sum is **O(1)**.
- If A is a multiple of 2π, first remove A n exactly from the discrete exponential. For B≠0 the residual derivative has magnitude asymptotic to |B|/L^b; its entire late interval stays in the nearest gap, so the unnormalized sum is O(L(N)^b).
- If B=0 and A≠0, the same estimate is O(L(N)^a). The remaining A=B=0 case is exactly the diagonal.

Thus nonresonant terms incur no large drift variation loss. Exact integer aliases use the small derivative instead of evaluating a continuous integral and paying for the sum–integral gap. An absolutely summable spectrum follows by finite cutoff and bounded tail; an additive o(1) in the input produces an additive o(1) in the cubic average, without inheriting the quantitative rate unless it has its own rate.

## The pure-drift scale is real

For this clock take a fixed exact alias A=2π, B=0. On blocks of length a sufficiently small multiple of L(N)^a starting at N, the residual phase increments total less than a quarter turn. Their sum has magnitude ≫ L(N)^a, so one of the two endpoint partial sums has that size. This realizes the upper scale along a subsequence for that fixed frequency pair. More generally any drift whose increments tend to zero permits increasingly long nearly constant blocks for an exact alias; bounded partial sums are impossible in this class. Thus the logarithmic overhead can be made arbitrarily slow by changing L, but a uniform O(1/N) is not a consequence of a slowly drifting integer clock.

## Archive transfers and small check

- [The Collatz same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) separates the leading slope from the carry on the same address. Here the leading slope must be reduced modulo 2π *before* measuring the actual drift; the integer alias is not merely a small nonzero slope.
- [Reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) use a denominator in the same marked frame. In this test the reciprocal geometric denominator is read only in its one gap, where its total variation is controlled by its extremal reciprocal size.
- [Exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes the digital measurement model from a smooth surrogate. The stronger rate comes precisely from using the discrete model directly, not from an asserted improvement of a continuous bound.

The following numerical illustration includes both exact aliases and a nonresonant triple; it is not used in the proof.

```js
const N=400000,tau=2*Math.PI;
const pairs=[[0,1],[tau,0],[tau,-tau],[1,0.4]];
const result=[];
for(const [a,b] of pairs){
 let x=0,y=0;for(let n=2;n<=N;n++){
  const L=Math.log(n+3),z=a*n+a*n/(L*L)+b*n/L;
  x+=Math.cos(z);y+=Math.sin(z);
 }
 result.push({a,b,absoluteSum:Math.hypot(x,y),normalized:Math.hypot(x,y)/N});
}
console.log(result);

```

This is an error rate for the finite-frequency portion of a signed divisor read after location, not a proof of Artin holomorphy.
