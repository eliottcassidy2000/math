# Exact quota conditioning when the shared board develops rare bridges

The fixed-board [quota law](https://github.com/eliottcassidy2000/math/blob/84fa8823e921486a1276757b3cbf98cc13a8051a/research/riemann-fractional-height-transport-exact-count-asymptotic.md) uses a Gaussian for every undetermined column direction. If the board changes with the repeat count, rare bridges between formerly separate column groups need a different price.

## Model

Start with finitely many marked rows i. Row i has an internal categorical distribution p_i supported on columns in one block c(i). In each block the graph connecting columns that appear together in a row is connected; deterministic one-column blocks are allowed. Repeat every row m times independently. At each occurrence of row i, instead of the internal choice take a named rare arrow to column j in a different block with probability λ_ij/m^β. Otherwise draw from p_i, unchanged. All λ_ij≥0 are fixed, and β≥1.

Use integer target counts k_m=m·τ+O(1), where τ_j=Σ_i p_i(j) is the internal mean. Assume the vector of block deviations b (target block total minus its deterministic internal total) is a fixed integer vector summing to zero. The rare arrows must have net flow b, in the convention inflow minus outflow. In each block discard one column coordinate and let Σ be the reduced covariance of the internal counts in a single board. It is positive definite on the remaining r=(number of used columns)−(number of blocks) coordinates; take determinant one for r=0. Set C=(2π)^(-r/2)(det Σ)^(-1/2).

## Two exact asymptotic regimes

At **β=1**, let Y_ij be independent Poisson variables of means λ_ij, and B(Y) their net block flow. If the Poisson probability is positive, the exact quota probability is
```
Pr(quotas) ~ C m^(-r/2) Pr(B(Y)=b).
```
At **β>1**, let K be the minimum number of unit arrows on positive-rate edges realizing b. If K is finite, then
```
Pr(quotas) ~ C m^(-r/2-(β−1)K)
             · Σ_{B(y)=b, Σ y_ij=K} Π_ij λ_ij^(y_ij)/y_ij! .
```
If the given flow is impossible, the quota probability is zero. At β=1 the separate interblock price is therefore the negative log of a Poisson flow probability; at β>1 it contributes exactly (β−1)K log m to the leading log-price. Connectivity of the nominal nonzero support does not itself specify the price.

## Proof

Condition on the rare counts y_ij. The target can be met only when B(y)=b. Conditional on these counts, in each internal row i there are m−Σ_j y_ij independent draws from p_i, and the nonrare column targets differ from their means by O(1+Σ y_ij). If Σ y_ij≤log m, the conditional probability of meeting the internal target is C·m^(-r/2)(1+o(1)), uniformly in y.

For that uniform statement, Fourier invert on the r retained integer coordinates. The only modulus-one phase on their torus is zero: equality in the triangle inequality for every row forces the same phase at all its supported columns, and the overlap graph connects each block to its discarded column whose phase is zero. Away from a small neighborhood of zero, there is exponential decay uniformly, since each internal row still has at least m−log m samples. Near zero the centered quadratic term is mΣ+O(log m), the cubic remainder is O(m|θ|³), and the target phase offset is O(log m · |θ|). Rescale θ by m^(-1/2) and apply Gaussian domination; all stated errors vanish on that scale. Positivity of Σ follows from the same overlap-graph argument applied to real variances.

The total rare count has bounded mean for every β≥1, so its tail above log m is smaller than every fixed inverse power of m by the exponential Markov bound for Bernoulli sums. In the critical case the rare vector converges to the independent Poisson vector by its multinomial generating functions. In the sparser case each fixed y has leading probability m^(-(β−1)Σ y_ij)Π λ_ij^(y_ij)/y_ij!. Counts greater than K cost an additional inverse power, by a factorial-moment bound for the total rare count of mean O(m^(1−β)). Combine these with the uniform internal estimate. The components of Σ are reduced weighted overlap-graph Laplacians, so the same spanning-tree determinant constant as the fixed-board theorem survives *inside* each block.

## A four-column check

Take two internal rows uniform on {1,2} and {3,4}, respectively. Add only the arrow from the first row to column 3 at rate λ/m^β. For even m demand (m/2−1,m/2,m/2+1,m/2); this asks for precisely one arrow. The exact probability is
```
m (λ/m^β)(1−λ/m^β)^(m−1)
   · 2^(-(2m−1)) binom(m−1,m/2) binom(m,m/2).
```
The Gaussian constant is 2/π, times λe^(−λ) in the critical case and λ m^(1−β) in the sparser case, in both cases with the within-block factor m^(-1).

```js
function choose(n,k){
 if(k<0||k>n)return 0n;
 let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;
}
for(let m=2;m<=8;m+=2)for(const beta of [1,2]){
 // Integer row weights: [(m^beta−1),(m^beta−1),2] over 2 m^beta.
 const M=BigInt(m)**BigInt(beta), goal=[m/2-1,m/2,m/2+1,m/2];
 let D=new Map([["0,0,0,0",1n]]);
 for(let row=0;row<2*m;row++){
  const Q=new Map(), sites=row<m?[[0,M-1n],[1,M-1n],[2,2n]]:[[2,1n],[3,1n]];
  for(const [key,v] of D)for(const [j,w] of sites){
   let a=key.split(',').map(Number);a[j]++;
   if(a[j]>goal[j])continue;
   const k=a.join(',');Q.set(k,(Q.get(k)??0n)+v*w);
  }
  D=Q;
 }
 const exact=BigInt(m)*2n*(M-1n)**BigInt(m-1)*choose(m-1,m/2)*choose(m,m/2);
 if(D.get(goal.join(','))!==exact)throw Error("one rare arrow");
}
```

For weights obtained from optimal transport scaling with the target quotas, the [exact entropy identity](https://github.com/eliottcassidy2000/math/blob/92b2ea27d233b96200028872b2bdedd40642e1bc/research/hardy-source-transport-capacity-quota-entropy-gap.md) interprets this probability as the conditioning loss. The theorem itself concerns marked categorical boards and does not supply a cross-prime law, a determinant sign bound, or the arithmetic axiom.
