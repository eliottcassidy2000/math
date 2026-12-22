# Two Ridout charts close a signed half-cone and a very quadratic cone of the dyadic cubic

December 22, 2026. Extend [Gauss's balanced positive theorem](https://github.com/eliottcassidy2000/math/blob/7086bbb072e9fc2cdc9d87d26abbf67048987144/research/gauss-fermat-balanced-positive-all-scale-subpower-ridout.md). We allow independently chosen dyadic coefficients in
```
A s³ + σ C s² + b s − 1 = 2^k,   A=2^u, C=2^v, σ=±1, b≥2,s≥1.
```
These are dyadic candidate hits, not necessarily Fermat divisors. All constants below are ineffective where Ridout is used.

**Theorem A (signed half-cone).** For 0≤v≤u, both signs, after removing two explicit s=1 negative cancellation families below, the number of tuples (u,v,σ,b,s,k) with b≤X is O_ε(X^ε) for every ε>0. Along nonexceptional hits limsup k/log₂b≤3. This recovers the balanced positive case but allows an arbitrarily growing gap u−v and either sign of the quadratic term.

**Theorem B (positive very-quadratic cone).** For σ=+1 and C>A with C/A≥s^(2+δ) for any fixed δ>0, the same subpower tuple count holds. Moreover limsup k/log₂b≤1+2/(2+δ). This is a different cone: the inequality does not cover all C>A, and the transition between the two cones remains open.

## 1. Restricted-denominator input and exceptional exact roots

Use [Ridout 1957, Mathematika 4, 125–131](https://www.cambridge.org/core/journals/mathematika/article/abs/rational-approximations-to-algebraic-numbers/9B22B10EFDE4FFC405FCAAFB12C67D3C) and [Ridout 1958, Mathematika 5, 40–48](https://www.cambridge.org/core/journals/mathematika/article/abs/padic-generalization-of-the-thuesiegelroth-theorem/184D2F54BF73AA6628E3066DE70172A3). For a fixed algebraic irrational α, η>0, and power-of-two denominator 2^h, the error of a rational approximation is ≥c(α,η)2^(-(1+η)h), including after reduction. For unequal rational α with fixed bounded denominator the stronger elementary bound applies. Only fixed targets {1, cubert2, cubert4} and their triples, or {1, sqrt2}, will appear.

For σ=−1,s=1,u=v, the cubic/quadratic cancel exactly, so b−1=2^k and u=v arbitrary. For σ=−1,s=1,u>v, a second infinite family is b−1=2^v and k=u, with arbitrarily large u. Remove these exact families, not just large scales. In the remainder of the half-cone k≥u: for s≥2 the cubic plus signed quadratic is at least A(s³−s²)≥4A; for σ=+1 obvious; for σ=−1,s=1,u>v the value exceeds A/2, so a power of two is at least A. Throughout the remaining chart the unshifted cubic rational target cannot coincide: Y=s would give s(σ C s+b)=1, so s=1 and precisely the second cancellation (or impossible positive sign).

## 2. Two complementary approximations eliminate the scale-gap freedom

Put w=u−v≥0, k−u=3j+c, c∈{0,1,2}, Y=2^j 2^(c/3), Z=s+σ2^(-w)/3. Both positive; s≤2^(1/3)Y for s≥2 (and the s=1 case also satisfies this because Y≥1). From the two exact identities
```
Y³−s³ = σ2^(-w)s² + (b/A)s − 1/A
Y³−Z³ = (b/A−2^(-2w)/3)s − 1/A − σ2^(-3w)/27
```
dividing by the respective quadratic difference-of-cubes factor gives, with absolute constants,
```
|2^(c/3)−s/2^j| ≪ 2^(-w-j) + (b/A) 2^(-2j)
|3·2^(c/3)−(3·2^w s+σ)/2^(j+w)| ≪ (1+b/A) 2^(-2j).
```
The completed target is never equal when c=0, because its putative numerator is ±1 modulo 3. Applying the same finite algebraic target bank to both inequalities gives
```
1 ≪_η 2^(ηj−w) + (b/A)2^(-(1−η)j),
2^((1−η)j) ≪_η (1+b/A)2^((1+η)w).
```
At least one summand of the first inequality has a fixed positive lower bound. If the second does, j≤(log₂(1+b/A)+O_η(1))/(1−η). Otherwise w≤ηj+O_η(1). Substituting this into the second inequality gives
```
γ j ≤ log₂(1+b/A)+O_η(1),   γ=1−2η−η²>0.
```
This holds in both cases for small η>0. The key is to keep the unshifted chart even though it individually has the weaker approximation: its error budget forces the denominator cost of the shifted chart to be small.

If A≤b then k=u+3j+c≤(3/γ)log₂b+(1−3/γ)u+O_η(1). If A>b, j is bounded. If A≫_η b the second summand of the first inequality is too small, so w is bounded as well. The congruence 2^v|bs−1 and s≤2^(1/3)Y now imply A=2^w·2^v≪_η b. (If A is not much larger than b this same bound is automatic.) Thus every remaining tuple has both u,v=O(log b) and k≤(3/γ)log₂b+O_η(1). Send η to zero for the exponent ceiling.

## 3. Complementary very-quadratic cone

Assume σ=+1 and C>A, C/A≥s^(2+δ). Then k≥v, and C and A each divide the appropriate residual:
```
A | bs−1,    C | A s³+bs−1.
```
If C≤b, then s≤b^(1/(2+δ)) and 2^k≤3 b s², giving the claimed height exponent directly.

If C>b put k−v=2j+c, c=0 or 1, Y=2^j 2^(c/2). Then
```
Y²−s² = (A/C)s³+(b/C)s−1/C,
s≤Y≤√3·s,
|Y−s|≪s^(−δ)+b/C.
```
The rational equality Y=s is impossible since A s³+bs−1>0. The fixed square-root target and Ridout now give s^(-η)≪_η s^(−δ)+b/C. For η<δ and s sufficiently large the first summand can be absorbed; thus C≪_η b s^η and C≥s^(2+δ), so s≪_η b^(1/(2+δ−η)). This yields k≤[1+(2+η)/(2+δ−η)]log₂b+O_η(1). When s is bounded, the exact two divisibilities above give A≪b then C≪b separately. In all cases u,v,k=O(log b). Let η decrease to zero for the announced limiting exponent.

## 4. Subpower count

Fix a sufficiently small η>0 separately for each cone. The established bounds leave O(log³X) triples (u,v,k). Each s is a positive divisor of 2^k+1=O(X^constant). The elementary divisor bound gives O_ε(X^(ε/2)) possibilities for each triple; for each s and sign, b is uniquely recovered. Absorb the logarithms. This count says nothing about the two explicitly removed infinite families; it is essential to retain and name both.

## 5. Three freshly read structural parallels

- [Complementary checkerboard shift denominator] (atlas below): two shifted cubes request opposite padding faces; the common corner is counted once. Our charts share one target bank but their approximation budgets are complementary, not independent losses. The scale gap is charged only once after the unshifted constraint bounds it.
- [Witt coefficient valuation pays backward Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/shifted-witt-coefficient-valuation-pays-frobenius.md): a coordinate shift is legal only if its valuation pays the inverse step; here the extra w denominator digits are paid by a second approximation rather than granted for free.
- [Mondrian power-axis geometric frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/cards/power-axes-from-irrational-approximation-to-geometric-frontier.md): separate the irrational approximation exponent from the geometric resource. Here the scale parameter's logarithmic cost is separated before optimizing k.

[Complementary checkerboard source](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/complementary-checkerboard-shifts-sharp-dyadic-denominator.md). Numerical echo: the independent [March trace decomposition](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/05-knowledge/results/tr_A5_lambda_formula.out) records tr(A^7)=448 as one of three values sharing a marked multiset; here 448 is the finite unbalanced negative nonexceptional census below. No correspondence is asserted.

## 6. Exact finite replay of half-cone

For u≤14, v≤u, s≤255, 2≤b≤5000, reconstruct b directly from each power in the permitted interval. Counts: negative balanced exception 195, negative balanced nonexception 52, positive balanced 111, negative unbalanced exception 104, negative unbalanced nonexception 448, positive unbalanced 445. In particular the negative unbalanced chart has real s>1 solutions, for example A=8,C=1,b=10,s=5,k=10. This is finite replay of the exact classes, not evidence for an effective bound.

```js
const out={};
for(let u=0;u<=14;u++)for(let v=0;v<=u;v++)for(let sig of [-1,1])for(let s=1;s<=255;s++){
 let A=1n<<BigInt(u),C=1n<<BigInt(v),x=BigInt(s),base=A*x*x*x+BigInt(sig)*C*x*x;
 let lo=base+2n*x-1n,hi=base+5000n*x-1n;if(hi<1n)continue;
 let k=Math.max(0,lo.toString(2).length-1);let pow=1n<<BigInt(k);
 while(pow<lo){k++;pow*=2n}
 for(;pow<=hi;k++,pow*=2n){
  let z=pow+1n-base;if(z%x)continue;let b=Number(z/x);
  if(b<2||b>5000)throw Error("b");
  let exc=s===1&&sig===-1&&(u===v||b===Number(C)+1);
  let key=[sig,u===v?"balanced":"unbalanced",exc?"exception":"nonexception"].join(",");
  out[key]=(out[key]??0)+1;if(!exc&&k<u)throw Error("scale");
 }
}
console.log(out);
```
