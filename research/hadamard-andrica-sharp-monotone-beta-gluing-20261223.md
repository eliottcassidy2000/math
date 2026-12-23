# Sharp monotonicity threshold for the quadratic–beta Andrica kernel
23 Dec 2026. Combines the [exact beta-mixture derivative certificate](https://github.com/eliottcassidy2000/math/commit/2b8d7de13bee31a90f92f1113fe58164f9c04bf2) with the [monotone one-sided quadratic kernel](https://github.com/eliottcassidy2000/math/commit/642f2e3d85635f503c1e0655b626b86706f99bba). The two formerly separate methods can be glued at their exact threshold. The costly rising sign is removed while keeping almost the two-sided cancellation constant.

Write q(x)=3(1−|x|)^2/2 on |x|<=1, b=(f_2+2f_4)/3 with f_m normalized (1−x²)^m as before. Let Q(t)=6(t−sin t)/t³, B(t)=(F_2(t)+2F_4(t))/3. For mixture (r q+b)/(1+r), r>=0, **the Fourier transform is monotonically decreasing iff r>=5/6**. Proof below. The minimal peak in this family subject to monotonicity is therefore at r=5/6:
    f=(5q+2f_2+4f_4)/11,
    f(0)=915/704,
    J=∫ t|F'|dt = π f(0) =915π/704 <4.084.
The last identity holds by integration by parts and Fourier inversion since F is decreasing to 0, hence nonnegative.

### Exact threshold
Necessity: at t=(2n+1)π, −Q'(t)=6/t³, while B'(t)=5/t³+O(t^-5). If r<5/6, then rQ'+B'>0 for large n. Thus merely mixing more of the cheap beta profile spoils monotonicity somewhere. For sufficiency use r=5/6; larger r adds monotone Q.

For t<=3, all physical densities supported [-1,1] have −F'(t)>=0 from x sin(tx)>=0. Multiply −(rQ'+B') by t^10. At r=5/6, the expression is
    A(t)+C(t)cos t+D(t)sin t,
    A=10t^7,
    C=10t^7−705t^5+66150t³−595350t,
    D=−45t⁶+9525t⁴−264600t²+595350.
For t>=10, direct expansion
    (A²−C²−D²)/t^12 =
      12075−962775/t²−9361125/t⁴−121054500/t⁶
      −2589772500/t⁸−39382402500/t^10−354441622500/t^12
is >= its value at t=10, which exceeds 1359. Thus A>sqrt(C²+D²) and the expression is strictly positive.

For 3<=t<=10 the following executed fixed-integer midpoint certificate resolves all points. The derivative of A+C cos+D sin is bounded in absolute value by 700,000,000 on this interval (sum the absolute term bounds on A',C',C,D',D at 10). For spacing .00002, every point lies within .00001 of a midpoint, costing at most 7000. The minimum midpoint is >22020; fixed-point error is <1. The proof then gives strict positivity throughout this last interval.

```js
const S=10n**40n,D=100000n;
function sincos(x){
 let s=x,c=S,t=x,u=S;
 for(let k=1n;k<=40n;k++){
  t=-t*x*x/(S*S*(2n*k)*(2n*k+1n));s+=t;
  u=-u*x*x/(S*S*(2n*k-1n)*(2n*k));c+=u;
 }return [s,c];
}
let [s,c]=sincos(300001n*S/D),[sd,cd]=sincos(2n*S/D),min=null,at=null;
for(let i=0;i<350000;i++){
 let x=300001n+2n*BigInt(i),A=10n*x**7n,
 B=A-705n*x**5n*D**2n+66150n*x**3n*D**4n-595350n*x*D**6n,
 C=-45n*x**6n*D+9525n*x**4n*D**3n-264600n*x*x*D**5n+595350n*D**7n,
 N=A*S+B*c+C*s;
 if(min===null||N<min){min=N;at=x}
 [s,c]=[(s*cd+c*sd)/S,(c*cd-s*sd)/S];
}
if(at!==300001n||min!==22020952643042980959998342518981287198071049426847664063705279880872253411903010n)
 throw Error("midpoint");
```
Divide min by S D^7: 22020.952643... exactly rational. Taylor degree81/80 at initial angle <3.001 has remainders <1/S; term recurrence can amplify first rounding by at most a factor two before contracting (successive ratio <=3.001²/6 then falls), so initial vector error <1000/S. For increment .00002 Taylor/rounding error <100/S, approximate rotation plus two truncations incurs <200/S per step, and exact rotation is isometric; total error <10^-31 in each coordinate over 350000 steps. Multiply by |C|+|D|<5e8, giving <1 error conservatively. Hence the integer certificate rigorously completes the threshold.

### Andrica consequence
Use pure one-sided gate of the prior monotone proof: RH plus ONLY
    Re S(Y,T)<=.1222 T
for p>=2^64, Y=p+sqrt p, and T in [sqrt(Y)/log³Y,sqrt(Y)log⁴Y]. Here J=915π/704 and zero loss <=2*.1222*J. The same low/high tail+endpoint budget 2/L²+38/L³ from the quadratic proof applies to this mixture (indeed its high tail is even smaller: |F(u)|<=6.01/u² for u>=1000, and peak <3/2). At L>=44 the total, including .000003 prime powers/trivial zeros, is <.999411; main>.99999. Thus positive prime weight in the exact Andrica interval. Visser's verified prefix https://arxiv.org/abs/1812.02762 gives full conjecture under this unproved condition. Existing mesh T→min(T_+,T(1+.002/log T)) suffices with only Re S<=.1212 T at its checkpoints. No lower-real, imaginary or derivative sign-change reads. This is almost the .1252 two-sided gate, with a strictly one-sided real register. We do not assert the arithmetic hypothesis.

Three source-first archive ideas:
* [Monotone shell mesh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-jump-witness-collisions-monotone-shell-mesh.md): do not replace boundary behavior by a pooled norm. Here the infinite phase boundary fixes the exact 5/6 blend, while a finite shell audit closes sufficiency.
* [Common prime height blocker](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md): local budget and common witness are distinct; the monotone blend pays only the necessary sign budget across all spectral heights.
* [Gilbreath monotone valuation sublists](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/consecutive-prime-cones-copy-monotone-valuation-profiles.md): retaining order, not only norm, makes a recursive comparison exact. Here transform monotonicity replaces all derivative sign reads.
