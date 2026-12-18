# The balanced two-block Mersenne law has a rank-one error in its Gaussian window

Let q=2^L−1. For an exact weight W on two binary blocks of length L, write F_W(t)=q times the probability of residue t modulo q. Inner products below use uniform measure on that wheel. Let a=(W−L)/√L and b=(V−L)/√L. Uniformly for a,b in any fixed bounded range,
```
⟨F_W−1, F_V−1⟩ = (1−2a²)(1−2b²)/(12L) + O(L^(-2)).
```
In particular,
```
‖F_W−1−(1−2a²)(F_L−1)‖_2 = O(L^(-1)).
```
This says the leading error of **all** central-window histograms points in one direction, with its sign reversing as the weight passes the two values L±√(L/2). At the nearest integer weights to either of those values the chi-squared discrepancy is O(L⁻²) and total variation is O(L⁻¹). This improves the [balanced total-variation bound](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md) at those two off-center weights, and recovers [Riemann's balanced collision constant](https://github.com/eliottcassidy2000/math/blob/2b722d70d9a3d43d6111c8c88ac4360243a477ac/research/riemann-mersenne-balanced-two-block-sharp-collision-constant.md) at a=b=0.

## Mixed transfer expansion

Use the same three-state matrix M(x,y) as in the balanced result, with entry
```
M_st = Σ_(A−B=2t−s) binom(2,A) binom(2,B) x^A y^B,     s,t∈{−1,0,1}.
```
Now the mixed collision count is [x^W y^V] tr(M^L). The only omitted cyclic carries would be constant ±2, which force extreme weights 0 and 2L, outside the central window. The strict spectral gap off the trivial torus point is the same as for equal weights: the self-loops with (0,0),(1,1),(1,0) force both phases to be trivial if equality in triangle-inequality majorization holds.

Put x=e^u, y=e^v, z=(u+v)/2, w=(u−v)/2. Normalize the Perron eigenvalue by λ=e^(u+v) T. Its characteristic equation becomes
```
(T²−P T+D)(T−C)−P T+2D=0,
P=8 cosh(z) cosh(w),   D=16 cosh²(z),   C=2+4 cosh²(z).
```
At zero T=8 is simple. Substitution through degree four gives
```
T = 8 + 4(z²+w²) + z⁴+w⁴+(2/3)z²w² + O((|z|+|w|)^6).
```
The characteristic equation is even in z and w individually, so there are no odd-order terms. Taking logs gives
```
log λ = log 8 + u+v +(u²+v²)/4 − (u²−v²)²/96 + O((|u|+|v|)^6).
```
Compare with the separable reference λ_0=(1+x)²(1+y)²/2, whose coefficient gives exactly 2^(−L) binom(2L,W) binom(2L,V). The mixed difference of their logarithms is u²v²/48 to fourth order.

## Why the shifts change the sign

In the Fourier integral this correction contributes L θ² φ²/48, with Gaussian kernel exp(−L(θ²+φ²)/4) and phases exp(−i√L(aθ+bφ)). The tilted second Gaussian moment divided by its zeroth moment is (2−4a²)/L in the first variable and (2−4b²)/L in the second. For example, this follows by differentiating ∫ exp(−t²/4−iat) dt with respect to a twice. Thus the mixed term relative to the separable coefficient is (1−2a²)(1−2b²)/(12L).

For completeness, use the same symmetric torus box of width L^(−2/5) as in the balanced argument. The degree-six log remainder contributes relative O(L⁻²), as does the square of the quartic correction. Replacing the separable kernel within the mixed term by its Gaussian approximation costs another O(L⁻²). All these estimates are uniform for bounded a,b: the two leading Gaussian transforms are bounded away from zero after the common scale is factored out. The rest of the torus and the non-Perron eigenvalues give exponentially smaller terms. Multiplying the collision count by q and dividing by the two binomial totals now gives the displayed inner product. The L² assertion follows by expanding the norm using the three mixed inner products with weight L.

## The next coefficient at the two cancellation weights

On the subsequence L=2h² the special weights W_+=L+h and W_−=L−h are integral with no rounding. Then
```
L² ⟨F_(W_+)−1,F_(W_+)−1⟩ → 161/72,
L² ⟨F_(W_−)−1,F_(W_−)−1⟩ → 161/72,
L² ⟨F_(W_+)−1,F_(W_−)−1⟩ → −53/24.
```
So the remaining leading fluctuations are mostly opposite. This is a different second-order coefficient from the [centered-weight calculation](https://github.com/eliottcassidy2000/math/blob/0cde8bf488718364b08276dc36e6dd3e9febe729/research/littlewood-mersenne-central-collision-second-coefficient.md).

For a verification, continue the same characteristic equation one step: the homogeneous degree-six part of log λ after the centered variables z,w are used is
```
z⁶/120 − z⁴w²/8 + 7z²w⁴/24 − 47w⁶/360.
```
In u,v the mixed degree-six part of log(λ/λ_0) is consequently
```
−(u⁴v²+u²v⁴)/32 + 5u³v³/72.
```
Under the tilted Gaussian integrals, the normalized moment of (it)^j is the physicists' Hermite polynomial H_j(a), defined by H_j(a)=(-1)^j e^(a²)(d/da)^j e^(-a²). At a=±1/√2, H_2=0, H_3=−8a, H_4=−8. At coefficient order L⁻², both the even sixth-order mixed term and the product of the fourth-order mixed term with a separable quartic contain an H_2 factor and vanish. The contribution of u³v³ is (5/72)H_3(a)H_3(b), and half the square of the fourth-order mixed term contributes H_4(a)H_4(b)/(2·48²). These give ±20/9+1/72 as stated. The Gaussian expansion has one further uniform order by analyticity and even parity, just as for centered weights. In particular finite harmonic effects at order L⁻² do not vanish merely because the leading rank-one mode cancels.

## A consequence for a fixed repunit wheel

The [balanced-fiber full-wheel sieve](https://github.com/eliottcassidy2000/math/blob/9b36400c4b784961ef0effd71a912e4e074fd63a/research/hardy-mersenne-balanced-fiber-full-repunit-sieve.md) uses the L² discrepancy to control the event that both candidate integers pass every prime factor of q. At the two off-center weights above, this relative error improves to **O(log L/L)**: the uniform survival fraction is at least a constant times (log L)^(-2), and Cauchy–Schwarz bounds the relative error by ‖F_W−1‖_2 divided by the square root of that fraction. Any fixed suffix induces an invertible affine map on this odd wheel, which leaves the estimate unchanged. This only prices local residue exclusions, not actual primes. The [strong repunit obstructions for biased histograms](https://github.com/eliottcassidy2000/math/blob/7d350299a7fc0c3b8649aa212a5d841ad20e9ec7/research/heraclitus-hardy-littlewood-histogram-crt-sharp-repunit-barrier.md) concern a different range of weight and block count.

An independent exact mixed-trace replay checked 54 low-length mixed coefficients against all binary words. At L=128, the mixed covariance for W=L, V=L+11 is approximately −0.000696865 (the leading expression is negative); the theorem is asymptotic, not a claim that the finite wheel is exactly uniform at the two special weights.

## Exact coefficient audit

~~~js
function count(L,W,V=W){
const N=V+1,C=[1n,2n,1n], E=[[],[],[]];for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a-b===2*j-i-1)E[i].push([j,a,b,C[a]*C[b]]);
let total=0n;
for(let s=0;s<3;s++){
 let A=Array.from({length:3},()=>Array((W+1)*N).fill(0n));A[s][0]=1n;
 for(let i=0;i<L;i++){
  const B=Array.from({length:3},()=>Array((W+1)*N).fill(0n)),m=Math.min(2*i,W),l=Math.max(0,W-2*(L-i)),m2=Math.min(2*i,V),l2=Math.max(0,V-2*(L-i));
  for(let z=0;z<3;z++)for(let a=l;a<=m;a++)for(let b=l2;b<=m2;b++){const w=A[z][a*N+b];if(w)for(const [v,d,e,c] of E[z])if(a+d<=W&&b+e<=V)B[v][(a+d)*N+b+e]+=w*c;}A=B;
 }total+=A[s][W*N+V];
}
function choose(k){let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(2*L+1-i)/BigInt(i);return c;}
const den=choose(W)*choose(V),num=((1n<<BigInt(L))-1n)*total-den;
return {L,W,V,total:String(total),chi:Number(num)/Number(den)};
}
function brute(L,W,V){
 const q=(1<<L)-1,A=Array(q).fill(0n),B=A.slice();
 for(let n=0;n<(1<<(2*L));n++){let x=n,w=0;while(x){w++;x&=x-1;}if(w===W)A[n%q]++;if(w===V)B[n%q]++;}
 return A.reduce((s,x,i)=>s+x*B[i],0n);
}
let c=0;
for(let L=2;L<=7;L++)for(let a=L-1;a<=L+1;a++)for(let b=L-1;b<=L+1;b++){
 if(BigInt(count(L,a,b).total)!==brute(L,a,b))throw Error([L,a,b]);c++;
}
if(c!==54)throw Error(c);
~~~
