# Exact finite-depth bias of the dyadic Pollock joint count

For the shared five-index **zero-norm** congruence chart, [Hadamard](https://github.com/eliottcassidy2000/math/blob/3a3b89387baf09f841b9f500eddcc9d7aa6091bc/research/hadamard-pollock-shared-zero-norm-dyadic-ternary-counts.md) obtained the dyadic limiting joint proportion 2/15, allowing the extra binary digit of the shared sum. Here is the exact excess above that limit. If the two target coordinates are specified mod 2^k, k≥4, put m=k−3, J=ceil(m/3), δ=3J−m. Then
```
density − 2/15 = ((15·2^δ−8)/60)·16^(−J).
```
It is positive and of sharp order 2^(−4k/3), with three different normalized coefficients. This adds a finite-depth formula, not an assertion about exact height.

For an odd marked sum there is no excess: the shifted cubic already gives the full even cylinder. For an even marked sum of valuation v, Hadamard's residual image (before its factor 4 and extra marked digit) has all values of exact valuation 3j, j<v, followed by all values divisible by 2^(3v+1). The first type has binary mass 2^(−3j−1); the last type has mass 2^(−3v−1). Passing to mod 2^m preserves those cylinders exactly if 3v<m. Otherwise all unresolved strata collapse to one residue, zero. The mass of that zero residue at finite depth is 2^(-m). In the limiting image its contribution for a given v≥J is sum[2^(−3j−1): J≤j≤v]. No other contribution changes. The sum of h and target measures includes the factor 2·2^(k−3)/2^k=1/4 from the extra sum digit for even h.

Summing over h valuations with Haar mass Pr(v≥j)=2^(−j) gives
```
excess = (1/4)·[2^(−m−J) − Σ_(j≥J) 2^(−3j−1)·2^(−j)]
       = 2^(−m−J−2) − (2/15)·16^(−J).
```
For k=1,2,3 the joint fractions are 3/4, 3/8, 3/16 as in the original census. This is the same scale as the [sharp zero-boundary convergence at 7 for averaged center ratios](https://github.com/eliottcassidy2000/math/blob/9ca2b3564cc04b3919968603dc0a7b5eae94949f/research/heraclitus-pollock-average-center-ratio-and-sharp-poundary-convergence.md): one unresolved marked-sum digit per three cubic output digits gives the extra exponent 1/3. The two averages are not interchangeable.

```js
function G(m,v){
 let n=0n;
 for(let j=0;j<v&&3*j<m;j++) n+=1n<<BigInt(m-3*j-1);
 return n+(1n<<BigInt(Math.max(0,m-3*v-1)));
}
for(let k=4;k<=80;k++){
 const m=k-3,J=Math.ceil(m/3),delta=3*J-m;
 const N=1n<<BigInt(k);
 let total=(N/2n)*(1n<<BigInt(k-3));
 for(let v=1;v<=k;v++) total+=2n*G(m,v)*(v===k?1n:1n<<BigInt(k-v-1));
 if(4n*(15n*total-2n*N*N)*(16n**BigInt(J))!==(15n*2n**BigInt(delta)-8n)*N*N)
   throw Error(k);
}
```
