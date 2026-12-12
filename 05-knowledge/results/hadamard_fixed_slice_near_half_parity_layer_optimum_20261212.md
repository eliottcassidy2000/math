# Exact parity-layer optimizers just off the half slice

[Shannon's exact half-slice theorem](shannon_complete_layer_parity_exact_half_slice_optimum_20261212.md) gives pairs plus one reservoir. Fix a number r>=2 of layers and an integer offset c. On n even ports choose exactly k=n/2+c active, with k congruent to r mod 2 (otherwise no design succeeds). For all sufficiently large n, the exact optimizers for all layers having odd occupancy are
```
b singleton layers, r−1−b paired layers, one reservoir of width n−2(r−1)+b,
b in {clamp(2c−1,0,r−1), clamp(2c,0,r−1)}.
```
Thus c<=0 gives only pairs plus the reservoir, c=1 gives one or two singletons (when r permits), and additional off-center offsets replace two more pairs at a time. When two listed designs are distinct they tie **exactly**, not just asymptotically.

## Uniform first-order comparison over all widths

For a chosen a-subset of ports, let phi(a) be the expected parity character of the sample on it. Equivalently multiply a exchangeable signs from a list of k minus and n−k plus signs. Then phi(1)=−2c/n and
```
phi(2) = (4c²−n)/(n(n−1)) = −1/n + O_c(n^(-2)).
```
Uniformly for 3<=a<=n/2, phi(a)=O_c(n^(-2)). To prove this last assertion, randomly place d=2|c| exceptional signs of the majority type and fill the remaining N=n−d slots with a uniformly randomized perfectly balanced list. For j balanced signs, the parity expectation is zero at odd j and otherwise (−1)^(j/2) binomial(N/2,j/2)/binomial(N,j), by extracting coefficients of (1−z²)^(N/2). Its magnitude for 4<=j<=N−4 is at most 3/[(N−1)(N−3)]: the consecutive even ratio is (j+1)/(N−j−1), and use complement symmetry. If a>d+3 and a<=n/2, the balanced contribution always lies in this range for large n. If 3<=a<=d+3, the chance of exactly e exceptional slots is O_c(n^(-e)); the balanced count a−e contributes O_c(n^(-(a−e)/2)) when even and zero otherwise. Every nonzero case is O_c(n^(-2)). The complementary range follows from phi(n−a)=(−1)^k phi(a).

Fourier-expand the indicator that all r layer counts are odd. It is 2^(-r) times a sum of parity characters for each union of layers, with sign (−1)^(number of layers in the union). The empty and full unions give 2, and complementary subsets contribute equally because k≡r. The only first-order terms come from 1- and 2-site unions and their complements. If the number of widths 1 and 2 is b1,b2, the success probability is therefore
```
2^(1−r) [1 + (2c b1 + b2 − binomial(b1,2))/n + O_(r,c)(n^(-2))].
```
This error is uniform even if widths grow at different rates. For n>2r one layer must be larger than two, so for each b1 the score is maximized by b2=r−1−b1. The adjacent score difference is 2c−1−b1, giving exactly the candidate set above. Because the leading scores are integers, every other pattern loses for sufficiently large n.

For the candidate pattern with b singletons, the exact number of successful samples is
```
2^(r−1−b) binomial(n−2(r−1)+b, k−r+1).
```
Taking a ratio at b and b+1 gives 1 precisely when b+1=2c; in particular the first-order ties are genuine exact ties. At c=0 this argument confirms the eventual optimum and Shannon's result supplies the stronger finite range there.

## Macroscopic fixed slices

There is also a uniform eventual description away from the transition on the dense side. For k/n in any fixed compact subinterval of (1/2,1) and k≡r, the unique optimal width pattern, up to order, is eventually r−1 singleton layers and one reservoir. For any fixed limiting sample density p<1/2 in (0,1), every optimal width tends to infinity.

To see this, pass to a subsequence with fixed small widths and all other widths tending to infinity. Selection on the fixed widths converges to independent Bernoulli p. The large-layer parity vector becomes uniform subject to the total parity: any nontrivial parity character unions some but not all large layers. Pair sites across that partition; whenever a pair is singly occupied, exchanging its two positions cancels the character. For any fixed number of disjoint cross pairs the occupancy law converges to the corresponding Bernoulli product, so the bias tends to zero by taking the number of pairs arbitrarily large. If there are s large layers the limiting success is 2^(1−s) times the product of the fixed small-layer odd probabilities. For p>1/2 a fixed small layer attains at most p, only at width one, and each additional large layer costs a factor 1/2<p. For p<1/2 every finite width has success less than 1/2, while balanced growing widths attain 2^(1−r) in the limit. These strict comparisons prove the claims by subsequence contradiction.

This is about fixed-size activation of complete layers, not independent activation, nor about arbitrary incomplete link matrices. The two-bit pairs at exact half and the staircase of singleton replacements near it are caused by the finite-population correction.

## Exact replay

The Fourier/binomial replay compares all 418,292 width partitions of its 36 admissible cases, through 200 ports. Eventual optimality matters: some small boards away from the center have other optimizers.
```js
let cases=0,partitions=0;
for(const n of [120,160,200])for(const r of [2,3,4])for(let c=-3;c<=4;c++){
 const k=n/2+c;if((k-r)&1)continue;
 const C=Array.from({length:n+1},(_,i)=>Array(i+1).fill(1n));
 for(let i=2;i<=n;i++)for(let j=1;j<i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];
 const B=(a,b)=>b<0||b>a?0n:C[a][b];
 const V=Array.from({length:n+1},(_,a)=>{let f=0n;for(let j=0;j<=a;j++)f+=(j&1?-1n:1n)*B(a,j)*B(n-a,k-j);return f;});
 const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
 let best=-1n,winners=[];
 function gen(A,left,s){
  if(A.length<r-1){for(let a=s;a<=Math.floor(left/(r-A.length));a++)gen(A.concat(a),left-a,a);return;}
  const w=A.concat(left),N=1<<r,agg=Array(N).fill(0);let out=0n;
  for(let m=0;m<N;m++){
   if(m){const b=m&-m;agg[m]=agg[m^b]+w[31-Math.clz32(b)];}
   out+=(pop(m)&1?-1n:1n)*V[agg[m]];
  }
  if(out>best){best=out;winners=[];}if(out===best)winners.push(w.join(","));partitions++;
 }
 gen([],n,1);
 const candidates=new Set;
 for(const x of [Math.max(0,Math.min(r-1,2*c-1)),Math.max(0,Math.min(r-1,2*c))]){
  const t=r-1-x;
  candidates.add([...Array(x).fill(1),...Array(t).fill(2),n-x-2*t].join(","));
 }
 if(winners.length!==candidates.size||winners.some(w=>!candidates.has(w)))throw Error(JSON.stringify({n,r,c,winners,candidates:[...candidates]}));
 cases++;
}
console.log({cases,partitions});
```
