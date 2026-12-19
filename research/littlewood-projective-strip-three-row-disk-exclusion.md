# The half-disk beats unrestricted horizontal spread in the first three primitive rows

For N distinct primitive projective directions, write
`C_N = (2/N²) sum_{i<j} log|det(v_i,v_j)| - log N`.
If an integral unimodular chart puts the representatives in rows q=1,2,3, then **liminf C_N > -1.631**. This is strictly larger than the [primitive half-disk coefficient](./absolute-shtuka-projective-primitive-disk-second-order-upper.md), log(π/6)-1 < -1.647. The integer-chart change may vary with N. There is no bound on the numerators, even for exceptional outliers. This extends the [two-row calculation](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md) by a certified simplex minimization, not by assuming a compact planar limit.

## From an unbounded strip to three masses

At row q give each direction (a,q) slope t=a/(Nq). The normalized pair determinant is qq'|t-t'|. Each block [j/N,(j+1)/N) of slopes contains exactly d_q=φ(q) available locations. Replace a selected point's mass 1/N by density d_q on its own one of d_q consecutive equal-length subintervals of that block, matching available positions in order. This moves mass at most 1/N and gives 0≤f_q≤d_q.

This smoothing changes the normalized pair objective by O(log N/N), uniformly in the numerators for the fixed rows. Distinct slopes have distance at least 1/(9N); for each point and each other row there are O(1) candidates at distance ≤4/N and O(2^j) at scaled distance from 2^j/N to 2^(j+1)/N. For the close pairs rescale by N: the mean log of interval differences, excluding no set beyond the zero-measure diagonal, differs from the original log by a uniformly bounded amount. For the other pairs use an error O(1/(N|t-t'|)); dyadic shells up to distance 1 contribute O(log N) per point, and all distances above 1 contribute O(1) per point. The added diagonal interval interactions cost O(log N/N). The exact incident charges for the resulting probability measure are 2 Σ p_q log q with p_q=∫f_q, up to the same error from self terms and the normalization. In particular, this comparison does not discard pairs spanning huge horizontal gaps.

Keep the masses p_q. Symmetric decreasing rearrangement makes every pair energy ∫∫log|t-u| f_q(t)f_r(u) smaller or equal: apply [Riesz rearrangement](https://annals.math.princeton.edu/articles/13260) to the kernel (log K−log|t|)_+ with K exceeding the supports' diameters and cross-distances. This includes the pairs q=r. Next tighten each profile to its cap on a centered interval. For every centered decreasing kernel and other centered decreasing profile their convolution is centered decreasing, so placing mass closest to zero maximizes the integral. Replace the two factors successively for each pair, including q=r; hence these same cap-filled intervals minimize all the pair terms simultaneously. They are asymptotically attainable by selecting all reduced numerators in their windows and adjusting O(1) endpoints.

Set a_q=p_q/(2d_q) and F(t)=t²(log|t|/2−3/4), F(0)=0. Integrating twice, since F''(t)=log|t|, gives the simplex objective
```
G(p) = 2 Σ_q p_q log q
     + 2 Σ_(q,r) d_q d_r [F(a_q+a_r)−F(a_q−a_r)].
```

## Certified three-row inequality

On the simplex d=(1,1,2), each argument of F has absolute value ≤1, including along segments between simplex points. Thus |F'|≤1 and |∂G/∂p_q|≤4Σ d_r+2log 3<19. A 1/K mesh of the simplex approximates every point within 3/K in ℓ¹ by rounding the coordinates and distributing the leftover units. For K=4096 the mesh certificate below gives G≥−1.61664 (including its numerical enclosure). Thus throughout the simplex G≥−1.61664−57/4096>−1.631. The sampled minimizer is at (1975,1006,1115)/4096; its value about −1.61662108 is an upper approximation to the strip optimum, not a claimed exact minimum.

The mesh evaluator uses fixed-point integers, with no library logarithms. For x in [1,2], log x = 2 Σ y^(2j+1)/(2j+1), y=(x−1)/(x+1)≤1/3. Beyond exponent 31 the tail is below 10^−15. The grid uses at most 14 doublings; rounding the input, products and divisions gives error below 100 units of 10^−10 per series evaluation (iteration contracts by at most 1/9). This yields <2×10^−7 in each rescaled F entry and <10^−5 in G; the latter follows by summing the absolute coefficients (at most 64, or 52 using the expanded mesh expression and its cancellation on the diagonal together with the tighter per-entry bound 10^−7 from the factor 1/2 in F). More explicitly, 15 series errors × 100 × 10^−10, halved in F, plus fixed-point truncation, give <8×10^−8 per F entry; 64 such errors plus the incident terms stay below 10^−5. The Number arithmetic after the BigInt table uses exact integers below 2^53 or dyadics from division by 4096.

```js
const K=4096,S=10000000000n;
function series(y){let t=y,z=0n;for(let n=1n;n<=31n;n+=2n){z+=t/n;t=t*y/S*y/S}return 2n*z}
const l2=series(S/3n),l3=l2+series(S/5n), B=BigInt(4*K);
let T=[];for(let i=0;i<=4*K;i++){if(!i){T.push(0);continue}let t=BigInt(i), k=0n;while(t<B){t*=2n;k++}let L=series(S*(t-B)/(t+B))-k*l2;T.push(Number(BigInt(i)**2n*(2n*L-3n*S)/(4n*B*B)))}
const L2=Number(l2),L3=Number(l3);
let min=Infinity,loc;
for(let i=0;i<=K;i++)for(let j=0;j<=K-i;j++){let k=K-i-j,a=2*i,b=2*j,c=k;let v=2*T[2*a]+2*T[2*b]+8*T[2*c]+4*(T[a+b]-T[Math.abs(a-b)])+8*(T[a+c]-T[Math.abs(a-c)]+T[b+c]-T[Math.abs(b-c)])+2*(j*L2+k*L3)/K;if(v<min){min=v;loc=[i,j,k]}}
if(min < -16166300000) throw Error("grid threshold failed");
console.log({min:min/Number(S),loc});
```

The remaining bounded-row question is whether every fixed q≤Q has a coefficient at least the half-disk's, uniformly in how the chart stretches. This certifies Q=3 only. Larger row sets, multiscale escape and unrestricted minimization are separate. No original absolute-shtuka identification follows.
