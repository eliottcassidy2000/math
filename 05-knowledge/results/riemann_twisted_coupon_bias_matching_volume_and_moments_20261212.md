# Matching crossover volume exponents for biased signed orbits

2026-12-12. [Littlewood's biased carrier argument](https://github.com/eliottcassidy2000/math/commit/da61c50b3952ca15a04d96cbcdfa83a911d109d3) gave a polynomial volume upper bound for exponentially many linearly separated orbits. The exponent is sharp for every fixed positive moment of the volume, and exponentially many separated words realize it to arbitrary fixed exponent accuracy. The matching lower bound uses many nearly independent phases near one large carrier endpoint, not a single ball.

Use the signed shift T on m signs. For the central radius let A=m−2r with v=P(S_m>=A)~κ/m², so D=√(m log m) and A/D→2. Let W have iid signs of mean b, 0<=b<1 fixed, let X have independent fair signs, and set

    U(W)=P_X(max_s <X,T^s W> >= A),
    sigma²=1−b².

Define
     
    F_b(y)=y²/2 + [((2−by)_+)²/(2 sigma²)−1]_+,   y>=0.
    theta_b=min_y F_b(y)
           = 1                                        (b<=1/√2),
           = ((2−√(2(1−b²)))/b)²/2                   (b>1/√2).

Then for every fixed positive integer j,

    E_b[U(W)^j] = m^(−j theta_b+o(1)).

For any fixed epsilon>0 and q=(1−b)/2, there are exp(m H(q)−o(m)) distinct full orbits with U between m^(−theta_b−epsilon) and m^(−theta_b+epsilon), and their distinct phases are separated by at least ((1−b²)/2−o(1))m. Hence linear phase separation and full period cannot replace the spectral hypothesis of [the Fourier trim](riemann_twisted_coupon_fourier_energy_trims_internal_exceptions_20261212.md). This is a statement about individual volumes and their annealed moments, not about the probability a common bank misses one of these orbits.

## Lower bound: a long block of tests near one endpoint

Condition on the fair test word X. For any fixed y>=0 and eta>0, with probability m^(−y²/2+o(1)) we have all of:

1. The endpoint sum of X is at least yD.
2. Every prefix sum of length <=m/log⁴m has magnitude <=eta D/2.
3. All normalized nontrivial signed shift correlations of X, excluding its antipode, have magnitude O(log m/√m).

The first assertion is the binomial moderate-tail rate (bounded positive probability at y=0). The second fails with superpolynomially small probability by Hoeffding and a union over the short prefixes. The third also fails with superpolynomially small probability by bounded differences in the independent coordinates. Thus the last two costs remain negligible after conditioning on the first. Reverse the shift direction if needed so its flipped segment is a prefix. Every phase s in a block of K=floor(m/log⁴m) shifts then has carrier score <X,T^s 1> >= (y−eta)D.

For each of those phases write
     
    <X,T^s W> = b<X,T^s 1> + Y_s,
    Y_s = <T^(−s)X,W−b 1>.

Choose y equal to a minimizing point of F_b (thus 2−by is strictly positive when b<1), and fix t>2−b(y−eta) close to that bound. A residual score Y_s>=tD suffices for a hit for large m. Put alpha=t²/(2 sigma²). Uniformly for the conditioned X and these s, the chance of this residual event is m^(−alpha+o(1)). To see the lower bound, tilt the independent bounded summands by (tD+C√m)/(m sigma²). The tilted mean is tD+C√m+O(log m), the variance is O(m), and Chebyshev with fixed large C gives positive mass on an interval of width O(√m) above tD. Undoing the tilt on that interval gives the stated exponent. The log-mgf of a residual sum at u=O(√(log m/m)) is m sigma² u²/2+O(m |u|³), uniformly over the fair-word coefficients. For two distinct s in the block the covariance is sigma² m times their shift correlation, which is o(m) on this event. Tilting both in Chernoff gives an upper bound m^(−2alpha+o(1)) for a double residual hit. These estimates need no uniform relative normal approximation.

If Z counts successes in the block, then E Z=m^(1−alpha+o(1)) and E Z²<=E Z+m^(2−2alpha+o(1)). Cauchy–Schwarz gives P(Z>0)>=m^(−[alpha−1]_+−o(1)). Multiply by the carrier endpoint probability and let t decrease to 2−by and eta decrease to zero. This gives E U>=m^(−theta_b−o(1)); Jensen gives the required lower bound for every j.

## Upper bound for several independent carrier paths

For U^j use j independent fair test words X_i, but use the same W in all of them. Except on a superpolynomially small event in the X_i, *every* signed shift of one test word has normalized correlation O(log m/√m) with every signed shift of a different test word. Each inner product is a fair sign sum for distinct words, and there are only O_j(m²) choices. We do not condition the W distribution on a carrier event.

Put C_i=max_s <X_i,T^s 1>. The exact [constant-orbit image identity](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3) gives P(C_i>=yD)<=m^(−y²/2+o(1)) for every fixed y>0; its image prefactor contributes only m^o(1). Cut C_i/D into bins of small fixed mesh on [0,M]. The part above M is negligible for the j-th moment if M²/2 exceeds j theta_b+1. For a bin with upper endpoint h_i let alpha_i=((2−b h_i)_+)²/(2 sigma²). For each i with alpha_i>1, any hit forces a residual score above (2−b h_i+o(1))D. Ignore the constraints with alpha_i<=1. For a specified choice of phases at the remaining coordinates, the joint mgf over W has diagonal quadratic form sigma² m plus off-diagonal coefficients o(m), uniformly in the phases; the cubic sum is o(1) at tilts O(√(log m/m)), since j is fixed. The resulting joint Chernoff bound is m^(−∑ alpha_i+o(1)) over these coordinates. The phase union pays one factor 2m for each, leaving m^(−∑[alpha_i−1]_++o(1)). The carrier bins themselves cost m^(−∑ l_i²/2+o(1)), where l_i are their lower endpoints, by independence of the X_i. Summation over the finite bins and then sending the mesh to zero gives the upper exponent j theta_b.

For the minimization, on the branch where the bracket is active the derivative is (y−2b)/sigma². The switch to zero occurs when 2−by=√(2 sigma²), and on the zero branch y²/2 increases. Thus the optimizer is 2b while b<=1/√2, and the switch point otherwise. The b=0 formula follows directly.

## From moments to exponentially many sharp orbits

Applying Paley–Zygmund to U using j=1,2 gives probability at least m^(−o(1)) that U>=E U/2. Markov gives probability at most m^(−epsilon+o(1)) that U exceeds m^(−theta_b+epsilon). The excluded probabilities in the separation and entropy count are also superpolynomially small: apply bounded differences uniformly over all shifts with error √m log m in the unnormalized correlations, and Hoeffding with the same tolerance in the word's weight. The mean nontrivial correlation is at most b² except for a complement phase, whose distance is m. Thus the intersection surviving these conditions still has probability m^(−o(1)) under the biased law, and all its point masses are exp(−mH(q)+o(m)). Dividing by at most 2m per signed orbit gives the claimed exponential count. This argument does not assert that the lower volume bound holds with probability tending to one under the biased word law.

Archive connections:
- [Syracuse delay-height bridge](https://github.com/eliottcassidy2000/math/commit/c3f698b7dfa275dea5f8eaf7c459d327101ff5a4): separating a carrier endpoint from its local bridge suggests keeping many shifts near the same endpoint rather than merely charging its maximum.
- [MRB angular sampling](https://github.com/eliottcassidy2000/math/commit/5053df26463d8a51193093234acb35d4f9df4443): the transition from many attempted reads to at least one success has a saturation threshold. Here saturation yields the positive-part exponent rather than a circular gap formula.
- [Petersen branch stress fibres](https://github.com/eliottcassidy2000/math/commit/258f42a381fbc99d7f40fac86f7b3a48bcd0bbe6): a marked carrier and the degrees of freedom left on that carrier should be kept separate. Here the remaining freedom is the centered biased score, not a geometric stress fibre.

The finite replay sanity-checks the scalar saddle on 100 biases; the probabilistic estimates are analytic.

```js
function checkSaddle() {
  const a=b=>1-b*b;let error=0, above=0;
  for(let i=0;i<100;++i){
    const b=i/100,s=a(b);
    const f=y=>y*y/2+Math.max(0,Math.max(0,2-b*y)**2/(2*s)-1);
    const y0=b<=1/Math.sqrt(2)?2*b:(2-Math.sqrt(2*s))/b;
    const exact=f(y0);
    let grid=Infinity;
    for(let j=0;j<=30000;++j)grid=Math.min(grid,f(j/10000));
    error=Math.max(error,Math.abs(exact-grid));
    above+=exact>1+1e-10;
    if(grid+1e-10<exact || grid-exact>2e-4)throw Error(b);
  }
  return {biases:100,above,error};
}
console.log(checkSaddle());
```
