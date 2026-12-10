# Conductor-five GRH is equivalent to one fixed prime sign on (X,8X)

December 10, 2026. The [six-zero rational packet](quadratic_grh_conductor_five_certified_six_zero_filter_20261210.md) was built to damp the lowest frequencies. A tighter count shows a more basic fact: **no extra low- or high-frequency filter is needed** for the real primitive character modulo 5. All constants below are for this one character.

Write χ(n)=(n/5) and define

    F(X)=Σ_(p>X) χ(p) p^(−2) (1−X/p)²,
    H(X)=F(X) − (7/4)F(2X) + (7/8)F(4X) − (1/8)F(8X).

Then GRH for L(s,χ) holds if and only if **H(X)≤0 for every sufficiently large integer X**. Under that hypothesis the sign is strictly negative with normalized margin at least 0.06 in the leading coefficient. All primes outside (X,8X) cancel identically. This proves the equivalence, not the prime inequality or an explicit X threshold.

## No real zero needs a separate switch

For real s>0 group the Dirichlet series in blocks. Each block is

    [(5n+1)^(-s)−(5n+2)^(-s)] − [(5n+3)^(-s)−(5n+4)^(-s)] > 0

by strict convexity of t^(-s). Thus L(s,χ)>0 on the real interval in question. The compact filter multiplier is M(s)=B(s,3)∏_(j=0)^2(1−2^(−s−j)). Its factors do not vanish in 1<Re(s)<3/2. By the Mellin/Landau converse in [the existing compact prime-sign theorem](quadratic_grh_compact_sign_gates_detect_real_and_nonreal_zeros_20261210.md), an off-line nonreal zero would survive the fixed filter and prevent the eventual nonpositive sign. The usual integer-to-real comparison applies because the derivative is O(X⁻²). There is no movable c-switch in this gate.

## The entire noncentral budget is below .433

Put σ=3/2 and d_j=2^(−σ−j). On that line the factor from the three tail cancellations, normalized at σ, is bounded by (using d_j≤.354,.177,.089)

    ∏_(j=0)^2 (1+d_j)/(1−d_j) < 3.6.

At the first positive ordinate γ_1 the bound improves to 2.5. Indeed 6.648<γ_1<6.649 and .693<log 2<.694 give cos(γ_1 log 2)>−1/8 by comparison with 3π/2. Hence the three numerator moduli are at most (1+d_j²+d_j/4)^(1/2), and using respectively 1.103,1.038,1.016 as upper bounds on those numerators gives the claim. The three factors of the normalized beta multiplier contribute exactly

    (105/8) / sqrt((γ²+9/4)(γ²+25/4)(γ²+49/4)).

The [certified conductor-five ordinates](https://www.lmfdb.org/L/1/5/5.4/r0/0/0) and [precision statement](https://www.lmfdb.org/L/1/5/5.4/r0/0/0/Reliability) show 24 positive zeros below 55 and the 25th above it. Using only the lower thousandths of the first 24 in the beta denominator, the integer replay below bounds the contribution of these 48 signed ordinates by .418.

For t≥T=55 apply [Bennett–Martin–O'Bryant–Rechnitzer, Theorem 1.1](https://arxiv.org/abs/2005.02989), counting both signs with multiplicity. Its parameter ℓ=log(5(t+2)/(2π)) satisfies 3<ℓ<log t; then 2log(1+ℓ)≤ℓ. Thus

    N(t) ≤ (t/π)(log t−1) + 1.23 log t.

Partial summation with N(55)=48 gives

    Σ_(|γ|>55) |γ|^(−3)
      ≤ 3/(2π·55²)(log55−1/2)
         + [1.23(log55+1/3)−48]/55³
      < .0003.

The last inequality simply uses log55<4.01 and 1/π<.319. The normalized tail contributes less than 3.6·(105/8)·.0003=.014175. The total normalized oscillatory budget is therefore less than .433. Under GRH the prime-square term in the linked compact explicit formula has coefficient −1/2 and there is no central zero. The margin .06 is left after the fixed-filter little-oh error, on the common scale M(σ) X^(−3/2)/log X. This completes the forward implication without any extra dilation.

## Exact replay (Node.js)

For lower ordinate g/D, each beta denominator factor has numerator 4g²+m²D² for m=3,5,7 and denominator 4D². Squaring the entire positive rational bound reduces rounding to a binary search over integers; no floating-point trigonometry or roots are needed.

```js
const g=[6648,9831,11958,16033,17566,19540,22227,24588,26776,28461,29707,33000,34728,35868,38129,39560,41842,44031,45427,46492,48345,51087,52125,53830];
const S=10n**9n,D=1000n;
let upper=0n;
for(let i=0;i<g.length;i++){
 const t=BigInt(g[i]), den=[3n,5n,7n].reduce((u,m)=>u*(4n*t*t+m*m*D*D),1n);
 const [a,b]=i===0?[5n,1n]:[36n,5n];
 const target=(a*105n*D**3n*S)**2n;
 let l=0n,h=S;
 while(h-l>1n){const m=(h+l)/2n;if(m*m*b*b*den>=target)h=m;else l=m;}
 if(h*h*b*b*den<target)throw Error('root');
 upper+=h;
}
if(upper>=418n*S/1000n)throw Error('finite part');
const T=55n;
const n1=3n*319n*351n,d1=2n*1000n*100n*T*T;
const n2=123n*(401n*3n+100n)-48n*100n*300n,d2=100n*300n*T**3n;
if(10000n*(n1*d2+n2*d1)>=3n*d1*d2)throw Error('tail');
console.log(upper.toString(), 'finite part < .418; inverse-cubic tail < .0003');
```
