# The cubic Ferrers shoulder has every harmonic and an exact occupation density

Take the [cubic clipping phase law](https://github.com/eliottcassidy2000/math/blob/992533f496001f09fef870fa4bfc5e418805e3b2/research/weil-ferrers-full-phase-cubic-clipping-empirical-law.md). Its periodic coefficient has **no missing Fourier mode**, with sharp order 1/(1+|k|). Its empirical log-value law is absolutely continuous: its density is the number of upward jump intervals covering the queried level, divided by **3 log 8**. These are distinct from the smoother integrated [quadratic wrap](https://github.com/eliottcassidy2000/math/blob/ccad9297d9085a640716e867debe2e65bb43a1c7/research/cauchy-ferrers-quadratic-wrap-no-missing-harmonics.md) and the [single-quantile crossing density](https://github.com/eliottcassidy2000/math/blob/8d45d0ef03e8c00cc0ecd294935299330bef23fb/research/hadamard-ferrers-crossing-log-law-integer-density.md).

Use t=7θ/12 and ignore the overall positive constant: the normalized profile is
```
U(t) = [Q(t)^3 − Q(t/8)^3] / t^(3β),     β=log_3 8.
```
Multiplicative 3-periodicity lets us use t in [1/3,1), with the wrap counted once at 1. Under the substitution, the original coefficient is (7/12)^(3β) U(t)/64, and θ log-uniform gives one log-uniform period in t.

## Matching jumps before subtracting

A jump of Q(t/8) requires t/8 to be a reduced ternary rational with denominator 3^k. Multiplying by 8 cannot remove a factor of 3 from that denominator, so Q(t) jumps at the **same depth** with the same raw jump size. On this band Q(t)>Q(t/8). For equal positive increments, cubing makes the increment at the larger starting height bigger. Hence the difference of cubes has only **upward** jumps: right-only jumps are positive, and synchronized jumps retain a positive difference. Its variation is purely atomic, since both cubed quantiles have purely atomic variation.

On log phase x=log_3 t, the continuous derivative of U is −3 log(8) U dx. Thus μ=(D+3 log 8)U is a positive atomic measure. At the wrap, Q(t/8) stays continuous through t=1, and the Q(t) one-sided heights are 2/9 and 7/9. The seam atom of μ is **335/729**. All other atoms sum to less than **1/4**, as follows. Dropping the left-quantile subtraction can only increase them. On each of the six ternary cells [j/9,(j+1)/9), j=3,...,8, upper bound the normalized weight t^(−3β) by (j/9)^(−6). The cubed jump increments telescope between the right edge of the preceding cell and the upper endpoint of the current cell, excluding the wrap from the first cell.

Here is an exact check using the upper bounds 75,54,18,67,7,4 thousandths for the six cells:
```js
const U = j => 7n * (8n*BigInt(Math.floor(j/3)) + BigInt(j%3));
const caps = [75n,54n,18n,67n,7n,4n];
for(let j=3;j<9;j++){
 const upper=U(j)+2n, lower=j===3?U(3):U(j-1)+2n;
 const n=(upper**3n-lower**3n)*9n**6n;
 const d=576n**3n*BigInt(j)**6n;
 if(1000n*n>=caps[j-3]*d)throw Error(j);
}
if(caps.reduce((a,b)=>a+b,0n)>=250n || 20n*335n<=9n*729n)
 throw Error("dominance margin");
```
Indeed Q(j/9+)=U(j)/576, and each cell hull has length 2/576. The seam thus beats the rest by more than 1/5. For every integer k, |μ̂(k)|>1/5, by the reverse triangle inequality. Dividing by 3 log 8+2πik gives the sharp Fourier claim and Sobolev regularity precisely H^s for s<1/2. This coefficient is discontinuous at the seam; the quadratic profile integrates once and the first endpoint profile integrates twice.

## The log-value density

For Y=log U(t), the continuous part of the log-phase derivative is the constant −3 log 8, since U stays bounded away from zero. Every jump of Y is upward, and their lengths sum to 3 log 8 by periodicity. For a continuous test ψ, integrate the BV chain rule for a primitive of ψ around the period: the continuous term is −3 log 8 times the average of ψ(Y), and a jump from a_j to b_j adds ∫_(a_j)^(b_j) ψ(y)dy. Thus the density in log value is
```
ρ(y) = #{j : a_j < y < b_j} / (3 log 8).
```
Intervals overlap and add; the wrap is one interval. Rescaling U to the original cubic coefficient translates the log argument. In ordinary value z the resulting density is the translated log density at log z divided by z. It is not the single-quantile density: the linked left/right jumps have been compared before counting.

Three checks on what is retained: [Cauchy's quadratic wrap](https://github.com/eliottcassidy2000/math/blob/ccad9297d9085a640716e867debe2e65bb43a1c7/research/cauchy-ferrers-quadratic-wrap-no-missing-harmonics.md) needs a different dominance bound because it integrates Q²; [Hadamard's occupation formula](https://github.com/eliottcassidy2000/math/blob/8d45d0ef03e8c00cc0ecd294935299330bef23fb/research/hadamard-ferrers-crossing-log-law-integer-density.md) supplies the log-drift mechanism but cannot tell the simultaneous jump sign; [the signed elliptic sector charts](https://github.com/eliottcassidy2000/abstract-structures/blob/18dc439a792bd1fbbca6af7dc232dc63f7956928/abstract-concepts/elliptic-signed-sector-chart-query-transfer.md) likewise distinguish a preserved summary from the coordinate registration needed to compare named operations. Synthetic Ferrers model only.
