# Optimal Rule 126 five-depth banks against one bad reading

[Euler's five-reading threshold](https://github.com/eliottcassidy2000/math/blob/49e96e5360c5cb50e5e9c03b6087f488835dee12/research/euler-rule126-five-depth-one-bad-reading.md) and the [weighted three-depth calculation](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/research/rule126-three-depth-optimal-weighted-spacing.md) combine through a worst *shared* triple, not a best clean triple. With maximum depth N and good-read envelope εr^(−k) at depth k, where r=ρ/θ is the uniform Rule 126 envelope base, exactly two five-depth banks minimize the local worst-case amplification for all sufficiently large N:

    {N−8,N−4,N−2,N−1,N},  {N−9,N−4,N−2,N−1,N}.

In both banks the active triple is the three deepest readings. The normalized leading constant is (r+1)^2/2 = 3.463816553…, compared with r²(r+1)^2/2 = 9.226061256… for the consecutive bank. The latter loses because the worst shared triple there consists of the *three shallowest* reads. This is an optimal placement theorem for the advertised envelope, not a statement that a particular physical read causes the worst perturbation.

## Exact reduction to overlap

Consider a base law f(k)=w+d/(k+b) in the interior of the parameter class (d>0, b bounded, all observations beyond the pole). For a given data vector let the feasible interval be the hull of all possible limiting values w from laws fitting at least four of the five readings within the stated envelopes. The midpoint has worst-case error at most half the diameter; any estimator has worst-case error at least half the diameter at that vector. Any two feasible laws share at least three good reads. There is also an exact converse: if two laws differ by at most twice the envelope on a particular triple, report their average there, and report one remaining value from each law at its own separate site. Both explanations fit four readings.

For two such laws write their difference as a quadratic numerator divided by (k+b₁)(k+b₂); the coefficient of k² in the numerator is their limit difference. Lagrange interpolation on the shared triple bounds that difference by twice the sum of the three weighted absolute interpolation coefficients. In the local model at the base law, the normalized worst-case radius equals the maximum over all triples T of

    Σ_{k∈T} (k+b)^2 r^(N−k) / [N² |Π_{u∈T,u≠k}(k−u)|].

Sharpness holds by selecting a maximizing triple, taking on it two perturbations with opposite signs matching the interpolation coefficients, and using the local three-read inverse on each before constructing the common data vector above. For each fixed offset bank, with exponentially small errors this is also the leading nonlinear minimax constant, uniformly over compact interior parameter sets. The quadratic upper bound gives the same leading constant even if b₁ and b₂ differ by a bounded amount; for the lower bound the perturbed triple laws stay in the interior by the inverse stability estimate. No identification of the corrupt site is needed.

The same maximum-over-triples formula applies with e bad reads at the sharp budget 2e+3: two explanations share at least three reads, and any designated triple can be made the common part by assigning disjoint sets of e further reads to the two explanations.

## Minimax placement certificate

For three offsets i>j>k≥0 measured backward from N, the limiting contribution is

    G(i,j,k)= r^i/[(i−j)(i−k)] + r^j/[(i−j)(j−k)] + r^k/[(i−k)(j−k)].

If the largest offset s is at least 14, a triple containing it has cost at least r^s/s²≥1.632^14/196>4.85. For the finite-depth local cost, the same bounded-offset reduction applies as with three reads: if s→∞ and s≤N/2, the deepest normalized prefactor of the *shallowest* read is bounded below by a positive constant; when s>N/2 use its shifted depth ≥1 to obtain a bound r^(N/2)/N⁴ instead. Thus only bounded offsets can compete eventually. For the remaining 715 banks compare rational lower and upper bounds using 1.632<r<1.633. The check below certifies that each losing bank has some triple strictly above G(2,1,0). In the two winning banks every other triple is strictly below G(2,1,0). Their finite-depth active triple is literally identical, so the eventual tie is exact for the local cost, not an artifact of taking limits.

~~~js
const r0=1632n,r1=1633n,B=1000n;
function z(i,j,k,r) {
 i=BigInt(i);j=BigInt(j);k=BigInt(k);const a=i-j,b=j-k,c=i-k;
 return [b*r**i+a*r**k*B**(i-k)+c*r**j*B**(i-j),a*b*c*B**i];
}
const gt=([a,b],[c,d])=>a*d>b*c;
const lows=z(2,1,0,r0),ups=z(2,1,0,r1);
for(let i=4;i<=13;i++)for(let j=3;j<i;j++)for(let k=2;k<j;k++)for(let l=1;l<k;l++){
 const x=[i,j,k,l,0], win=(i===8||i===9)&&j===4&&k===2&&l===1;
 let beats=false;
 for(let p=0;p<3;p++)for(let q=p+1;q<4;q++)for(let h=q+1;h<5;h++){
  if(win&&p!==2&&!gt(lows,z(x[p],x[q],x[h],r1)))throw Error("winner");
  if(gt(z(x[p],x[q],x[h],r0),ups))beats=true;
 }
 if(!win&&!beats)throw Error("unseparated");
}
~~~

Archive comparisons: the [matched directed cut](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) makes a common shore rather than a favored separate bank decisive; the [first-hit mask seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) keeps physical read identities across changing masks; the [joint shadow surplus](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07ed7/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) prices overlap before dropping the labels. Here the physical depths, not just the number of usable observations, determine the sharp amplification. This is not a Rule 30 or actual-prime result.
