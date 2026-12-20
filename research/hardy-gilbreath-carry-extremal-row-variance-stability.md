# Alternating rows maximize the leading dyadic carry variance

[Erdős's typical-row theorem](https://github.com/eliottcassidy2000/math/blob/5a85a7aaee3471f362410260c5403a6082a8ccfb/research/erdos-gilbreath-carry-clock-quenched-row-variance.md) gives within-row variance scale k/2. The extremal scale is **2k/3**, and the deficit has an exact stability measure. For M with intrinsic bit length k≥1, let C=v_2(binomial(M,J)), J uniform on 0,…,M, and let B be the number of equal adjacent bits of M. Then
```
2k/3 − Var(C) = Θ(B) + O(1),
```
in the two-sided sense that the left side is bounded below by cB−K and above by CB+K for absolute c,C,K>0. Thus alternating rows attain 2k/3+O(1); any sequence within o(k) of that leading maximum has o(k) repeats. This does not identify the exact finite maximizing row, and uses intrinsic length, not an arbitrary padded width.

## Conditioning costs only bounded variance

In the free subtraction chain use c_i for the borrow after i bits, p_i=E c_i, so p_(i+1)=(1−m_i+p_i)/2. Erdős's free covariance formula gives Var(Σ c_i)=3Σ p_i(1−p_i)+O(1), uniformly. To pass uniformly to the true row, let w_i(u)=Pr(c_k=0 | c_i=u). For i≤k−1 both values are in [1/2,1] because the top digit is 1. Their difference has magnitude 2^(i−k). Thus conditioning changes E c_i by O(2^(i−k)); the effect on its variance is bounded by the same quantity.

For i<j<k, the free probability of c_j=1 as a function of c_i=u has difference 2^(i−j) across the two inputs. Conditioning on c_k=0 changes this difference by multiplication by
```
w_j(0)w_j(1) / [w_i(0)w_i(1)] = 1 + O(2^(j−k)).
```
Indeed Bayes replaces a probability q by w_j(1)q/[w_j(0)(1−q)+w_j(1)q], whose difference on the two inputs has exactly that factor. The multiplicative estimate follows since each w_i value is a convex combination of the two w_j values. Consequently the covariance error is O(2^(i−j)2^(j−k)), summable over i<j<k with a universal bound. The final borrow is zero after conditioning and its omitted free covariances sum to O(1) too. Hence the actual row variance is 3Σ p_i(1−p_i)+O(1).

## The repeat penalty

Let y_i=|p_i−1/2|, and e_i be 1 if bits m_(i−1),m_i agree, 0 otherwise. The center distance obeys
```
y_(i+1) = 1/4 + (2e_i−1)y_i/2.
```
Indeed p_i is on the side determined by the preceding bit, and a repeated bit sends it to the same side (a tie causes no ambiguity). Summing y_i+2y_(i+1)=1/2+2e_i y_i gives Σ(y_i−1/6)=(2/3)Σ e_i y_i+O(1). Rearranging the variance expression gives
```
2k/3 − Var(C) = 3Σ (y_i−1/6)^2 + (2/3)Σ e_i y_i + O(1).
```
At a repeat, 3(y−1/6)^2+(2/3)y≥2/27, proving the lower bound. Between repeats |y−1/6| halves at every step; the initial transient and each restart contribute a bounded sum of squares, and y≤1/2 bounds the second sum by B/3. This proves the upper bound. No actual prime-gap distribution is inferred.

## Direct check

For every positive row below 2^10, enumerate the exact integer carry values by the digit-sum formula and compare their moments with the conditioned covariance expressions.

```js
const abs=Math.abs;
function pc(x){let s=0;for(;x;x&=x-1)s++;return s;}
function pred(M){
 const k=32-Math.clz32(M), p=[0],w=Array(k+1);
 w[k]=[1,0];
 for(let i=k-1;i>=0;i--){
  const b=(M>>i)&1;
  w[i]=[0,1].map(c=>{const q=(1-b+c)/2;return (1-q)*w[i+1][0]+q*w[i+1][1]});
 }
 let varc=0,mean=0,kern=0;
 for(let i=1;i<=k;i++){
  p[i]=(1-((M>>(i-1))&1)+p[i-1])/2;
  const z=p[i]*w[i][1]/w[0][0],v=z*(1-z);varc+=v;mean+=z;kern+=3*p[i]*(1-p[i]);
  for(let j=i+1;j<k;j++)varc+=2*2**(i-j)*w[j][0]*w[j][1]/(w[i][0]*w[i][1])*v;
 }
 return [mean,varc,kern];
}
let peaks=[];
for(let k=1;k<=10;k++){
 let b=-1,B=0;
 for(let M=2**(k-1);M<2**k;M++){
  let s=0,t=0;
  for(let i=0;i<=M;i++){const w=pc(i)+pc(M-i)-pc(M);s+=w;t+=w*w;}
  const m=s/(M+1),v=t/(M+1)-m*m,[x,y,z]=pred(M);
  if(abs(m-x)>1e-9||abs(v-y)>1e-9||abs(y-z)>12)throw Error('moments');
  if(v>b){b=v;B=M}
 }
 peaks.push([k,B,b]);
}
console.log(peaks);
```
