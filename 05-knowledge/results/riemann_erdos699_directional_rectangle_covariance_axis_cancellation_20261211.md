# Rectangle covariance has a directional log law, with an exact cancellation criterion
2026-12-11 · riemann

The [short-vector Plancherel formula](https://github.com/eliottcassidy2000/math/commit/ccfb4ce5cfc3fccacd1c68b6812abb34c973b0db) gives total rectangle overlap, and the [square angle law](https://github.com/eliottcassidy2000/math/commit/e038c8a79a858f57c6655be21a4b90dbb6c3d342) gives the axial variance spike. For two axis-aligned rectangles the **angle-resolved cross coefficient** has a closed log formula and is nonnegative in every interior direction. Its axial spike exists precisely when the two widths *normal to that axis* match. For a signed bank of rectangles there is an exact linear-algebra test for removing both spikes.

## The directional read

For R,T with positive half-sides (a,b),(c,d), let θ make angle φ with the horizontal and put s=sin φ, u=cos φ in the first quadrant. Write
```
D_(R,T)(φ)=∫_(0)^∞  r g_R(rθ) g_T(rθ) dr.
```
In the normalization of the preceding cusp covariance result, an angular sector contributes the integral of D over the sector divided by 2ζ(2). By the same directional Mellin Plancherel identity (before integrating in θ), D is ∫ ξ l̂_R(ξ) overline(l̂_T(ξ)) dξ on positive frequencies. Direct Fourier transforms of the rectangles give the following answer. For A=(as,bu,cs,du), f(x)=x² log|x| with f(0)=0,
```
D_(R,T)(φ) =
  1/(8π² s² u²) · sum_(ε∈{−1,1}⁴) (product ε_i) f(sum ε_i A_i).
```
Indeed the Fourier-slice energy integrates the product of four sines against ξ^(-3)/(π⁴s²u²). Expand the sines into the 16 exponentials: the signed sum of constant coefficients and the signed sum of squared frequencies both vanish. Two integrations by parts and ∫(cos λx−cos x)dx/x=−log|λ| yield the formula directly, with the zero-frequency term taken by continuity.

There is also a sign proof not visible in the signed formula. For centered rectangles in an interior direction, the chord functions are even and nonincreasing in |v|. The cross energy ∫ |ξ| l̂_R overline(l̂_T) dξ is a positive constant times the integral of (l_R(v+h)−l_R(v))(l_T(v+h)−l_T(v))/h² in v,h, by Fourier transforming the differences and integrating 1−cos in h. The two differences always have the same sign. In fact this is strictly positive: take v close to zero and v+h beyond both supports. This does not assert monotonicity with a **radial cutoff**; the latter keeps only a partial transform.

## Compare the normal widths before taking the axial limit

At the horizontal axis φ→0, the two small arguments in the signed sum are as and cs. With unequal normal widths b≠d, expand their mixed second difference around the four nonzero centers ±bu±du, using f''(x)=2log|x|+3. It gives the finite limit
```
D_(R,T)(0+) = (2ac/π²) log((b+d)/|b−d|).
```
When b=d, two centers are zero. Their exact mixed difference is 2[f(s(a+c))−f(s(a−c))]; retaining the log(s) term now gives
```
D_(R,T)(φ) = (2ac/π²) log(1/φ)
           + [ac f''(2b) − (f(a+c)−f(a−c))/2]/π² + o(1).
```
At the vertical axis exchange the roles of a,b and c,d. In particular crossed half-sides (2,1) and (1,2) have finite limit 4log 3/π² at both axes, despite each individual variance having a spike. For the unit half-side square the constant after subtracting (2/π²)log(1/φ) is exactly 3/π².

For a real signed linear combination of rectangle counts with coefficients v_i, summing these formulas shows that its horizontal log coefficient is
```
(2/π²) sum_(distinct b) (sum_(i: b_i=b) v_i a_i)².
```
This vanishes exactly when each grouped width moment is zero, equivalently the vertical-coordinate marginal of its signed rectangle indicator is identically zero. The vertical log coefficient has the analogous criterion. A nonzero bank with both spikes removed can be formed by taking the tensor product of two one-dimensional differences of interval indicators with zero integrals (choose two different half-widths on each axis and weight by the opposite half-width). No cancellation of unrelated widths can remove a spike.

## Replay

The replay independently integrates the Fourier expressions in 25 angle/rectangle fixtures, then checks six finite or logarithmic axial limits. All statements concern Haar address geometry, not arithmetic rows at a growing budget.

```js
const P=Math.PI;
function h(x){return x?x*x*Math.log(Math.abs(x)):0;}
function energy(a,b,c,d,t){
 const s=Math.sin(t),u=Math.cos(t),A=[a*s,b*u,c*s,d*u];
 let r=0;
 for(let k=0;k<16;k++){
  let v=0,sg=1;for(let j=0;j<4;j++){const z=k>>j&1?1:-1;v+=z*A[j];sg*=z;}
  r+=sg*h(v);
 }
 return r/(8*P*P*s*s*u*u);
}
function quad(a,b,c,d,t){
 const s=Math.sin(t),u=Math.cos(t),A=[a*s,b*u,c*s,d*u],pi=P*P,N=40000,T=200;
 const f=x=>x?A.reduce((a,r)=>a*Math.sin(2*P*r*x),1)/(pi*pi*s*s*u*u*x*x*x):0;
 let sum=f(T);
 for(let i=1;i<N;i++)sum+=(i%2?4:2)*f(T*i/N);
 return sum*T/(3*N);
}
let checks=0;
for(const r of [[1,1,1,1],[2,1,1,2],[2,3,1,2],[5,1,3,1],[1,.5,2,3]])
 for(const t of [.15,.3,P/4,1.03,1.41]){
  const a=energy(...r,t),b=quad(...r,t);
  if(a<0||Math.abs(a-b)>1e-4)throw Error("directional integral");
  checks++;
 }
const finite=4*Math.log(3)/P**2;
for(const t of [1e-2,1e-3,1e-4]){if(Math.abs(energy(2,1,1,2,t)-finite)>4*t*t)throw Error("finite axis");checks++;}
for(const t of [1e-2,1e-3,1e-4]){
 const g=energy(1,1,1,1,t)-2*Math.log(1/t)/P**2;
 if(Math.abs(g-3/P**2)>10*t*t*Math.log(1/t))throw Error("axial constant");checks++;
}
console.log({checks,finite,diagonal:energy(2,1,1,2,P/4)});
```
