# Distinct supports lower the universal Gaussian coefficient to about 1.71756

[Hadamard's total-energy bound](https://github.com/eliottcassidy2000/abstract-structures/blob/e68955a2dd3c02ef2cf0a62cb91b51ece72605d1/research/parity-gaussian-entropy-energy-linear-upper-bound.md) gives leading coefficient about 2.24867 for a universal independent-Gaussian bound. Paying the energy of **distinct support products jointly** lowers it to

    log(2)/(2 c(1/2)) ≈ 1.71756,
    c(v)=min_(x>0) [g(x)+v x],    g(x)=D(exp(−x)),
    D(z)=((atanh z)^2+log(1−z²))/2.

More precisely, minimum dependency size at least [log(2)/(2 c(1/2))] r+O(1) suffices as rank r grows. It is the uniform guarantee over all physical weights and frozen signs in the abstract binary sign model. It does not estimate deterministic Liouville.

## A quadratic minorant for the cost of a column

The power series of D has strictly positive coefficients and starts at z⁴/12. Thus g is strictly decreasing and convex with g'''<0, being a positive sum of exponentials in x. At the unique minimizer x(v), g'(x(v))=−v and c'(v)=x(v). Consequently

    c'''(v) = −g'''(x(v))/(g''(x(v)))^3 > 0   (v>0),   c(0)=0.

Let A=c'(1/2)>0 and B=4(c(1/2)−A/2)=4g(x(1/2))>0. The quadratic q(v)=A v+B v(1−v) interpolates c at zero and touches c at 1/2. The three-node Hermite remainder has sign that of v(v−1/2)^2 c'''(ξ), so

    c(v) ≥ A v+B v(1−v)   for 0≤v≤1.

For a direct treatment of the endpoint, use the first interpolation node ε>0, apply the usual interior remainder at any fixed v>ε, and pass to ε↓0. Continuity at zero follows from c≥0 and choosing a sufficiently large fixed x.

## Distinct products share one energy bill

Put s=Σ_i D(z_i), p_a=∏_(i∈supp a)z_i, and q_a=e^(−s)p_a for each nonzero dependency word a. Fix k distinct such words. Let v_i be the fraction of these words using row i. Then

    Σ_i v_i ≥ d,            Σ_i v_i(1−v_i) ≥ (k−1)d/(2k).

The first inequality is the minimum support size. The second counts pairwise distances: at row i, exactly k² v_i(1−v_i) unordered pairs differ, and each difference is itself a nonzero dependency of length at least d. Thus

    ∏_(a chosen) q_a ≤ exp(−k Σ_i c(v_i))
                     ≤ exp(−k d [A+B(k−1)/(2k)]).

Zero z_i do not cause a problem: any chosen support meeting one gives product zero; at an unused row use its nonnegative deficit.

Let Q=Σ_a q_a and q_max=max q_a≤exp(−c(1)d) from the single-support bound. If Q>(k−1)q_max, the sum over ordered distinct k-tuples of ∏ q_a is at least (Q−(k−1)q_max)^k: at each selection at most (k−1)q_max of mass can have been removed. The bound per tuple and the count ≤2^(rk) therefore give, in all cases,

    Q ≤ (k−1) exp(−c(1)d) + 2^r exp(−d[A+B(k−1)/(2k)]).

Take k=r. Then A+B/2=2c(1/2) and the loss B/(2r) costs only a bounded multiplicative constant in the linear regime. For d≥[log(2)/(2c(1/2))]r+C and C sufficiently large, Q≤1−exp(−1). (Increase in d only makes the displayed upper bound smaller.) This handles s≥1 because it implies Σ p_a≤exp(s)−1. For 0<s≤1 use the previous small-energy estimate: D≥z^4/12 and AM–GM on a support of size ℓ≥d≥12 give p_a≤(12s/ℓ)^(ℓ/4)≤s(12/d)^(d/4); after at most 2^r terms that is ≤s for large r. At s=0 all products vanish.

The positive Fourier expansion of the exponential moment is bounded by the product of coshes times 1+Σ p_a, irrespective of the frozen signs, so the comparison proves the result. The denominator improvement is genuinely from **distinct** words: repeating a word would make its pair distance zero, and those terms are precisely what the separate q_max allowance removes.

## Rational weaker constant

For a simple exact bound, c(1/2)>1/5, so the leading coefficient is strictly below (5/2)log 2<1.733. Verify the minimum by putting u=z² and using the positive 14-term truncations of D and −log u/4. On each interval of width 1/1024 evaluate D at the left endpoint and the logarithm series in 1−u at the right. All 1,024 lower bounds are strictly >1/5.

```js
const Q=1024n,J=14;
const den=Array.from({length:J-1},(_,i)=>BigInt(3+2*i)).reduce((a,b)=>a*b,1n)
 * Array.from({length:J},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n)*4n;
const H=[];let a=0n;const o=Array.from({length:J-1},(_,i)=>BigInt(3+2*i)).reduce((a,b)=>a*b,1n);
for(let j=2;j<=J;j++){a+=o/BigInt(2*j-1);H[j]=a*(den/(o*BigInt(2*j)));}
const c=den*Q**BigInt(J);
for(let i=0n;i<Q;i++){
 let lo=0n;
 for(let j=2;j<=J;j++)lo+=H[j]*i**BigInt(j)*Q**BigInt(J-j);
 for(let j=1;j<=J;j++)lo+=(den/BigInt(4*j))*(Q-i-1n)**BigInt(j)*Q**BigInt(J-j);
 if(5n*lo<=c)throw Error(String(i));
}
console.log(Number(Q));
```

## Archive routes

- [Four-point rooted Chowla energy](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) separates repeated arithmetic sites from the genuinely new cross terms. Here diagonal support repetitions also receive their own budget.
- [The 3137 Pell relay](https://github.com/eliottcassidy2000/math/blob/0ee1973baf8d56c3099f7652f3f236d6030daf99/research/collatz-pell-3137-relays-first-live-523-digit.md) carries an exact phase only after fixing a common branch. Here the common cost per named row is paid once and multiplies across the jointly retained supports.
- [The mod-210 delayed Gilbreath swap](https://github.com/eliottcassidy2000/math/blob/4e1d012d5e56b3802063722d100256f1a516f531/research/gilbreath-mod-210-wheel-unbounded-histogram-swap.md) preserves coarse counts but separates the actual tapes. Here equal marginal support weight would miss the pairwise separation that buys the stronger bound.
