# Three address thresholds catch a four-view source XOR star

Building on the [two-bit threshold and noise analyses](https://github.com/eliottcassidy2000/math/blob/9e3e1bc3225ca4fe7fb461648478c4623a220568/research/riemann-two-bit-xor-sharp-robust-thresholds.md) and the [six-view exact median obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/11cae61268c5f0956f95c350bba6135f4c4b9062/sources/heraclitus-project-zeros-xor-median-only-seven-path-witness.md), allowing more reads of the address reduces the required number of views. **On a three-bit address, four median views and three address thresholds suffice; no fewer than four views work even at full address resolution, and four views with at most two address thresholds always fit.** This is a finite conditional deduction from the source's pair reports, not a contradiction of its axioms.

## Exact threshold design by lattice secants

Kaczynski independently posted the [fixed-partition criterion and asymptotic frontier](https://github.com/eliottcassidy2000/math/blob/27c1d536cd0dba6ae7d585276071e0bef832c6cb/research/absolute-shtuka-xor-address-quantization-median-read-frontier.md) during this pass. The additional steps here are the finite line-selection rule and the exact three-bit threshold budget.

Keep m fair sign variables for the distinct nonzero views of an r-bit source address. The original M64137 entropy paths and M17294 transport, Gaussian and disjoint-product declarations are pinned in the linked median audit. Normalize the address to a standard normal T. Its source conditional view-sign mean is f(T)=2Φ(T/√(r−1))−1, by the two-dimensional Gaussian law. In an address bin B the required conditional mean of every sign is μ_B=E[f(T)|B]. All view pairs demand zero sign correlation.

Let L_m be the convex polygon interpolating x² at S∈{−m,−m+2,…,m}. A scalar sign law exists for a fixed address partition exactly when
```
 Σ_B P(B) L_m(m μ_B) ≤ m .
```
Necessity: the required second moment of the sum is m, and its minimum at each mean is that polygon. For sufficiency use the two adjacent allowed sum values to achieve the minimum, or the endpoint values ±m to achieve m²; both have the correct mean. Interpolate until the total second moment is m, then choose the word uniform at each fixed sum. Exchangeability makes the pair correlations all zero, the source bin data are exact, and the global marginals fair. Take an actual T in each bin with its source truncated-normal law, independent of the chosen word within that bin. The same construction is measurable for full address resolution.

For **at most k bins**, the sharp worst lower second moment is
```
 max_{A : |A|≤k} E max_{a∈A} a(m f(T)),
```
where A is chosen among the affine secant pieces of L_m. Each given partition selects one maximizing line at each bin mean, whence it cannot exceed the best pointwise envelope. Conversely each chosen set of lines has increasing active slopes as f(T) increases, so its maximizing cells are at most k intervals. These yield exactly its envelope expectation. This is an exact finite selection rule, not a search over real thresholds. With a uniform error η on conditional means, soft-thresholding μ toward zero gives the minimum binwise polygon cost: its supporting lines are 2jmμ+1−j²−2|j|mη, plus the horizontal minimum m mod 2. For a **reflection-symmetric** partition this preserves exact unary fairness, and if all view-pair correlations may move by η the same feasible-law proof replaces the cutoff m by m+m(m−1)η (0≤η≤1). For an asymmetric partition with exact unary fairness, enforce Σ_B P(B)ν_B=0 in addition to |ν_B−μ_B|≤η before minimizing the polygon cost; unconstrained soft-thresholding is only a lower bound there.

## Exact three-bit cutoff

Write ρ=E|f(T)|=(2/π)asin(1/√3), and v=E[f(T)²]=(2/π)asin(1/3). The latter follows by taking two conditionally independent Gaussian projections with shared T; they have correlation 1/3. The trigonometric identity gives v=1−2ρ. Also v<2/9; for example sin(π/9)>1/3 by the first two terms of the sine series with 3.14<π<22/7. Let U=|f(T)|.

**Three views fail to witness even at full resolution.** The pointwise bound L_3(3μ)=max(1,12|μ|−3)≤1+9μ² gives EL_3≤1+9v<3. Fewer views follow by restriction.

**With four views and at most two address thresholds, all fits exist.** There are four secant lines with midpoint parameters −3,−1,1,3. The full envelope at μ is 8|μ|+16(|μ|−1/2)_+. A three-line choice misses either an extreme or an interior line; reflection reduces to one case of each. Missing an extreme line gives expectation 8ρ+8E(U−1/2)_+<8ρ+4v=4, since (u−1/2)_+≤u²/2 strictly for 0<u<1. Missing an interior line gives expectation E[16(U−1/4)_++8(U−1/2)_+]≤18v<4; the pointwise bound by 18u² follows on the three intervals cut by 1/4 and 1/2 (on the last interval the difference is 2(3u−2)²).

**Three thresholds suffice, and simple explicit ones work.** Use standardized address thresholds −1,0,1, i.e. original thresholds −√(3log2),0,√(3log2). Read the inner secant on |T|<1 and the outer secant on |T|≥1 in both signs. The second-moment lower bound for those four bins is at least 8ρ+16J with J=E[(U−1/2)1_{|T|≥1}]. The rational certificate below gives J>1/18>v/4, hence 8ρ+16J>4. All six view-pair reports and the four views against the three address thresholds yield the obstruction in this family. No statement about minimum pair-relation counts after allowing the thresholds or leaf medians to move is needed.

## Exact integral certificate

For t≥1, f(t)=erf(t/2)≥1/2 (the first two terms at t=1 already prove it). Over [1,4] sum 48 lower rectangles, using the left monotone value of f(t)−1/2 and the right value of exp(−t²/2). Bound the prefactors by 1128/1000<2/√π and 797/1000<√(2/π), by π<22/7. Truncate both series at odd index, integrating the exponential polynomial in the error-function series. The alternating Taylor remainder for e^(−x) at x≥0 has positive sign after odd order, so both truncations are lower bounds. The rectangle sum is greater than 0.055893 and in particular 1/18. The positive omitted tail only helps.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const R=(n,d=1n)=>{let g=gcd(n,d);return [n/g,d/g];};
const add=([p,q],[r,s])=>R(p*s+q*r,q*s);
const mul=([p,q],[r,s])=>R(p*r,q*s);
const neg=([p,q])=>[-p,q];
const gt=([p,q],[r,s])=>p*s>r*q;
function erfLower(x){
 const xx=neg(mul(x,x));let t=x,sum=R(0n);
 for(let j=0n;j<=25n;j++){sum=add(sum,mul(t,R(1n,2n*j+1n)));t=mul(t,mul(xx,R(1n,j+1n)));}
 return mul(R(1128n,1000n),sum);
}
function expLower(x){
 let t=R(1n),sum=R(0n);for(let j=0n;j<=47n;j++){sum=add(sum,t);t=mul(t,mul(neg(x),R(1n,j+1n)));}return sum;
}
let J=R(0n);
for(let i=16n;i<64n;i++){
 const a=add(erfLower(R(i,32n)),R(-1n,2n)), b=expLower(R((i+1n)**2n,512n));
 if(!gt(a,R(0n))||!gt(b,R(0n)))throw Error(i);
 J=add(J,mul(mul(a,b),R(797n,16000n)));
}
if(!gt(J,R(1n,18n)))throw Error("lower bound");
if(J[0]*1000000n/J[1]!==55893n)throw Error('receipt');
```
