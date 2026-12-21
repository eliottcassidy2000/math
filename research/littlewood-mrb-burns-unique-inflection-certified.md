# The Burns family has exactly one inflection

For [Burns's real MRB parameter family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM), extended to a≥0, the curvature changes sign exactly once, at
    0.089472 < a_* < 0.089473.
This combines the archive's [smooth periodic endpoint](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md) and [concavity on a≥1](littlewood-mrb-burns-family-strict-concavity.md) with a compact interval certificate. In particular C'''<0 on [0,1/2] and C''<0 on [1/2,1].

## A uniform interpolation remainder from Burns's contour

For k≥1 let
    g_k(a,z) = (z−1)^k (1/z)_(fall,k) (1+a(z−1))^(1/z−k).
For a>0, C^(k) is its alternating sum at positive integers. The n=1 term is zero. The paired holomorphic argument in the preceding proof justifies the differentiated series locally at every a>0, and the already-proved right smoothness gives the endpoint by a limit.

For k=4,5 and 0<a≤1 use alternating Abel–Plana from n=2. Its absolute value is bounded by
    |g_k(a,2)|/2 + ∫₀∞ |Im g_k(a,2+it)|/sinh(πt) dt .
This is the same kernel as [Burns's odd-mode paper](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version), with a nonzero endpoint term allowed. For fixed a>0 the vertical and positive-real growth conditions follow directly from the displayed g_k.

For t≥1, |g_k(a,2+it)|≤3·5!·(1+t)^4: use |z−1|≤|z|, |(1/z)_(fall,k)|≤k!/|z| and |(1+a(z−1))^(1/z−k)|≤exp(π/4)<3. Since 1/sinh(πt)≤3e^(−3t) there and ∫₀∞(1+t)^4e^(−3t)dt<2, this part costs at most 2160. For 0≤t≤1 the disk of radius 1/2 around 2+it has Re z≥3/2 and |z−1|<2. The same estimates with |1/z|≤2/3 and exp(π/3)<3 give |g_k|≤7680 on the disk and |∂_z g_k|≤15360 on the segment by Cauchy's estimate. The imaginary numerator is thus ≤15360t, and the integral over [0,1] costs less than 5120. The endpoint term is at most 180. In particular |C^(4)| and |C^(5)| are both bounded by 10000 on [0,1], by continuity at 0. Linear interpolation therefore costs at most 10000/(8·500²)=0.005 per grid cell for C'' or C'''.

## Exact signs of the grid values and the root bracket

At each grid point use n=2,…,63 directly and 24 Euler steps on the alternating tail starting at 64. With Δb_n=b_n−b_(n+1), the contribution from that positive-sign start is Σ_(j=0)^23 2^(−j−1)Δ^j g_k(a,64), plus a tail of absolute value at most 2^(−24)Σ_(n≥64)|Δ^24 g_k(a,n)|. This holds initially for a>0.

For k=2,3, on a disk of radius n/2 around a real x≥n≥64, the crude bound 10·2^k k! x^(k−1) works (use the disk centered at x with radius x/2). Cauchy's estimate and the unit-cube integral for Δ^24 give, after multiplying by 2^(−24), a tail bound
    10·2^k k!·24!·(64^(k−25) + 64^(k−24)/(24−k)).
It is less than 10^(−12) for both k's. Uniformity and right smoothness justify the same finite approximant at zero by taking a↓0.

The integer replay below puts grid values of C''' on [0,1/2] and C'' on [1/2,1] below −0.01, already including the Euler error. The interpolation error cannot change their signs. For a≥1 use the cited concavity proof. On [0,1/2], C'' is strictly decreasing and crosses zero between the indicated rational endpoints, whose signs are checked separately. This proves uniqueness and the bracket, without assuming an analytic germ at zero.

```js
const S=10n**12n,R=24,N=64,W=1n<<24n;
function choose(j,i){let z=1n;for(let t=1;t<=i;t++)z=z*BigInt(j-t+1)/BigInt(t);return z}
function calc(k,j,D){
 let lo=0n,hi=0n;for(let n=2;n<N+R-1;n++){
  const p=BigInt(n),a=BigInt(D),b=a+BigInt(j)*(p-1n);
  let r=BigInt(Math.floor(Number(S)*(Number(b)/D)**(1/n)));const z=b*S**p;
  while(a*r**p>z)r--;while(a*(r+1n)**p<=z)r++;
  let fac=(p-1n)**BigInt(k)*a**BigInt(k);
  for(let l=1;l<k;l++)fac*=BigInt(l)*p-1n;
  const den=(p*b)**BigInt(k), L=fac*r/den,H=(fac*(r+1n)+den-1n)/den;
  let w;if(n<N)w=(n%2?-W:W);else{let i=n-N;w=0n;for(let l=i;l<R;l++)w+=choose(l,i)*(1n<<BigInt(R-1-l));if(i%2)w=-w;}
  if(k%2===0)w=-w;
  lo+=w*(w<0n?H:L);hi+=w*(w<0n?L:H);
 }
 return [lo-W,hi+W];
}
let max3=-W*S,max2=-W*S;for(let j=0;j<=500;j++){if(j<=250){const v=calc(3,j,500)[1];if(v>max3)max3=v;}if(j>=250){const v=calc(2,j,500)[1];if(v>max2)max2=v;}}
if(100n*max3>=-W*S||100n*max2>=-W*S)throw Error("grid");
let a=89450,b=89500;while(b-a>1){let m=(a+b)>>1;const [l,h]=calc(2,m,1000000);if(l>0n)a=m;else if(h<0n)b=m;else throw Error("undecided");}
if(calc(2,a,1000000)[0]<=0n||calc(2,b,1000000)[1]>=0n)throw Error("bracket");
console.log([String(max3),String(max2),a,b]);
```

The output is `["-332701679524376186","-313080809641675784",89472,89473]`. The first two integers are the respective largest upper numerators at scale 2^24·10^12; only their signs with the stated margin are used. The power estimate used to initialize the integer root search is not used as an enclosure.
