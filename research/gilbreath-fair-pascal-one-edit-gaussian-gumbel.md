# Gaussian drift and Gumbel residual for one adaptive Pascal edit

The [sharp constant at a fair dyadic endpoint](https://github.com/eliottcassidy2000/math/blob/fa99cfa20adb048848847117fddccfbe1d433bb4/research/gilbreath-fair-pascal-one-edit-sharp-endpoint-discrepancy.md) is sqrt(3) for the maximum signed count normalized by sqrt(n log k), n=2^k. We refine it to two different fluctuation scales and a joint law for the two signs. The calculation assumes independent fair raw bits at a *single* endpoint.

Let T₊ be the largest signed sum after at most one raw flip and T₋ the largest negative signed sum. Let S be the signed sum with no flip, m=binom(k,2), σ=sqrt(3n)/2, and b=b_m>0 solve m·P(Z>b)=1 for a standard normal Z. Then

    ( S/sqrt(n), b[(T₊−S/2)/σ−b], b[(T₋+S/2)/σ−b] )
      converges jointly in distribution to (Z,G₊,G₋),

where all three limits are independent, and each G has distribution P(G≤x)=exp(−exp(−x)). In particular if T_abs=max(T₊,T₋),

    (T_abs−σb)/sqrt(n)  converges to |Z|/2,
    b[(T_abs−|S|/2)/σ−b]  converges to G,

with the latter limit independent of Z. For discrepancies of counts of a specified letter from n/2, signed sums must be divided by two.

## Why two-bit edit addresses suffice at both scales

The fair Pascal transform is invertible, so the output signs ε_x indexed by the Boolean cube are independent fair signs. For a mask J of degree d, let I_J(x) be the indicator that its bits are all set; its edited sum is (1−2p)S+Y_J, with p=2^(−d) and Y_J=−2Σ_x (I_J(x)−p)ε_x. The degree-specific cosh/union estimate in the pinned fixed-constant proof has squared threshold 8d p(1−p). The maximum outside d=2 is 21/8 (at d=3); degrees 0 and no-edit contribute only O_P(sqrt(n)). Thus for a fixed c strictly between sqrt(21/8) and sqrt(3), all the other degrees are below c sqrt(n log k) in absolute value with probability tending to one. The common term bounded by |S| is negligible on this separating scale.

For the pair J={i,j}, write χ_i(x)=(−1)^x_i and W_A = n^(−1/2)Σ ε_x χ_A(x) for Walsh masks A of degrees 0,1,2. The exact expansion is

    T_{ij} = S/2 + sqrt(n)(W_i+W_j−W_{ij})/2,
    W_∅ = S/sqrt(n).

The entire Walsh vector has dimension D=1+k+m and identity covariance. Its independent summands each have length sqrt(D/n). [Bentkus's convex-set bound](https://doi.org/10.1137/S0040585X97981123) gives an error O(D^(7/4)/sqrt(n)) compared with independent standard normals, uniform over convex sets. In particular a joint CDF of the two centered maxima and W_∅ is an intersection of half-spaces, so this comparison applies even at the moving extreme thresholds. The Walsh vector is not claimed to have independent coordinates before this approximation.

## Critical-pair dependence goes to zero

In the Gaussian comparison model let H_ij=(Z_i+Z_j−Z_ij)/sqrt(3), with all named Z coordinates independent. Disjoint index pairs are independent as families; pairs sharing a bit have correlation 1/3. Let a_+=b+x/b and a_-=b+y/b. Use the indicators of H_ij>a_+ and −H_ij>a_-, with a dependency graph joining signed pairs with any common base index. Its degree is O(k). Mills' ratio gives limiting expected counts exp(−x) and exp(−y), and individual probabilities O(k^−2). The sum of the products of probabilities over neighborhoods is O(k^−1).

For distinct intersecting pairs the two signed variables have correlation ρ=±1/3. With t=min(a_+,a_-), their joint tail is at most C t^−2 exp(−t²/(1+ρ)). To see the polynomial prefactor, integrate the Gaussian density over (t+u,t+v), u,v≥0. The exponent is at least t²/(1+ρ)+t(u+v)/(1+ρ), since the remaining quadratic form is nonnegative. The two linear integrals each contribute O(t^−1). Opposite exceedances of the identical pair cannot co-occur. Since b²=2 log m−log log m−log(4π)+o(1), the sum of joint probabilities over all O(k³) intersecting pairs is at most

    O(k³ b^−2 exp(−3b²/4)) = O((log k)^−1/4) = o(1).

The [Arratia–Goldstein–Gordon local-dependence Poisson bound](https://doi.org/10.1214/aop/1176991491) for the total number of positive or negative exceedances now gives probability exp(−exp(−x)−exp(−y))+o(1) of no exceedance. This is the desired joint CDF of independent Gumbels. The zero Walsh mode is independent of all the H in the Gaussian model, and the convex-set transfer gives the claimed joint limit for the exact Rademacher model. The Gaussian center is asymptotic to sqrt(3n log k), so the earlier separation shows that replacing the two-bit maxima by the full maxima changes the law by o(1).

The centered extreme fluctuations are O_P(sqrt(n)/b). Thus the maximizing sign for T_abs agrees with sign(S) with probability tending to one: the residual extremes are tight on their smaller scale, and S/sqrt(n) converges to a continuous normal at zero. Subtracting |S|/2 selects a Gumbel of that sign, independent of the sign choice in the limit.

The key to a genuine fluctuation law is the bivariate prefactor, not just the exponential tail. A shared-bit neighborhood here is the line graph of the complete graph on bit positions. This Walsh state must not be confused with [deterministic Pascal shell-edit distance](https://github.com/eliottcassidy2000/math/blob/63f302cdf58278e1a62a3788c9c997287d28fb53/research/gilbreath-valuation-shell-exact-raw-edit-distance.md); that distance has no fair-sign assumption and probes a different observable. Neither statement gives this law for the Granville model or for actual prime gaps.

## Finite identity replay

The finite check verifies Walsh orthogonality and the edit identity in 29,692 address/output triples; the asymptotic limits rest on the proof above.

```js
console.log((()=>{
let checked=0;
for(let k=2;k<=9;k++){
 const n=1<<k,words=[0,...Array.from({length:k},(_,i)=>1<<i)];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)words.push((1<<i)|(1<<j));
 const walsh=(x,v)=>{let b=x&v,s=1;while(b){s=-s;b&=b-1}return s};
 for(let i=0;i<words.length;i++)for(let j=i;j<words.length;j++){
  let sum=0;for(let x=0;x<n;x++)sum+=walsh(x,words[i])*walsh(x,words[j]);
  if(sum!==(i===j?n:0))throw Error("orthogonality");
 }
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)for(let x=0;x<n;x++){
  const a=walsh(x,1<<i),b=walsh(x,1<<j),I=(a===-1&&b===-1)?1:0;
  if(2*(1-2*I)!==1+a+b-a*b)throw Error("mask identity");
  checked++;
 }
}
return checked;
})())
```
