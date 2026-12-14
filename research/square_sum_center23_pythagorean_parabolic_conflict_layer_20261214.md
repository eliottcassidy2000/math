# The 3-4-5 shadow of actual square-sum conflicts at center 23

[Kaczynski's center-23 palette](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) is optimal among congruence certificates, not necessarily in the integer graph. This note isolates a sharp geometric slice of the actual integer conflicts. Its axes are the same primitive 3–4 tangent as the x=3t Gilbreath staircase after taking ancestor-endpoint coordinates, but the conic equations below do not transfer Gilbreath dynamics.

Ports have labels a²−C and b²−C. An actual conflict has a²+b²−z²=2C with positive integers a,b,z and distinct ports. Rotate the root coordinates towards the (3,4,5) direction:
```
S=3a+4b, V=4a−3b, L=5z−S.
V²=50C+2SL+L².
```
More generally replace (3,4,5) by any rational Pythagorean direction (u,v,w): with S=ua+vb, V=va−ub, L=wz−S, the constant is 2Cw². This follows by summing S²+V²=w²(a²+b²). This elementary orthogonal coordinate calculation uses the familiar [Pythagorean cone](https://mathe2.uni-bayreuth.de/stoll/lecture-notes/IntroductoryNumberTheory.pdf#page=31), but applies to its nonzero level sets.

## At center 23, the tangent is missing and the nearest layer is a parabola

At C=23, L=0 would require V²=1150, impossible. For S>1150, also L<0 is impossible: z>0 gives 0<−L<S, so 2S|L|−L²≥S, making V² negative. It follows that every actual conflict with S>1150 lies outside the strict parabolic strip V²<2S+1151. The boundary of that strip is attained by infinitely many actual conflicts; it is exactly L=1.

To get all points on this boundary, write S=(V²−1151)/2 and invert the rotation:
```
a=(3S+4V)/25, b=(4S−3V)/25, z=(S+1)/5.
```
Integrality of S requires V odd; integrality of the roots requires S≡7V mod 25; integrality of z then requires V≡2 mod 5. Conversely V≡7 mod 10 gives S−7V=((V−7)²−1200)/2, divisible by 25, so all conditions hold. Taking V=10n+7 gives
```
a=6n²+10n−65, b=8n²+10n−89, z=10n²+14n−110.
```
Retain positive labels, z>0, and a≠b. Both tails are infinite. For 1≤a,b≤M the ordered conflict count in this one marked layer is √(M/2)+O(1): b eventually dominates a and has leading coefficient 8 on each tail. In label coordinates the count through height H is therefore H^(1/4)/√2+O(1). More generally any fixed bounded collection of nonzero L layers contributes O(√M), since the formula bounds |V| by O(√M) at fixed L and then determines S.

## Precisely when a straight integer family replaces it

If an affine rational line lies on a²+b²−z²=2C, its direction is null by the quadratic coefficient, and its base point is orthogonal to that direction by the linear coefficient. The null direction has w≠0. In the corresponding Pythagorean axes the entire line has L=0, so 2C=(V/w)². Conversely, for positive integer C with 2C square, write C=2d². A rational line is (2d,t,t); even in the nondegenerate (3,4,5) direction one can solve 4a−3b=10d in integers, which makes 3a+4b divisible by 5, and then translate by (3,4,5) to get infinitely many positive integer conflicts. Thus a straight family in the integer port graph is a special center phenomenon, not just a good slope approximation.

This is a sharp description of a geometric slice, not an estimate of the full integer independence density. It gives a test for any proposed improvement built around near-3:4 root pairs.

### Finite replay

The following checks every ordered pair of admissible roots through 4000 in the L=1 slice and verifies equality with the parameterization (38 pairs).
```js
const M=4000, predicted=new Set(), observed=new Set();
for(let n=-M;n<=M;n++){
 const a=6*n*n+10*n-65,b=8*n*n+10*n-89,z=10*n*n+14*n-110;
 if(a>=5&&a<=M&&b>=5&&b<=M&&a!==b&&z>0){
  if(a*a+b*b-z*z!==46||5*z-3*a-4*b!==1)throw Error(n);
  predicted.add(a+":"+b);
 }
}
for(let a=5;a<=M;a++)for(let b=5;b<=M;b++)if(a!==b&&(1+3*a+4*b)%5===0){
 const z=(1+3*a+4*b)/5;
 if(a*a+b*b-z*z===46)observed.add(a+":"+b);
}
if(predicted.size!==38||observed.size!==38||[...predicted].some(x=>!observed.has(x)))throw Error("mismatch");
```
