# The weighted signed tail crosses zero once per large tangent cell

This extends [Kaczynski's tangent-total tail expansion](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) off the tangent totals. Work in the same Gaussian envelope: in the cell [sk,s(k+1)] the active branch on the left is G(U)=kΔ(U/k), and that on the right uses k+1. Write A=−sΔ''(s)>0, H=MU−G, μ=dG', let p>0 be fixed and set T(D)=∫_(D,∞)U^(−p)μ(dU) (the lower endpoint is open, so the value at a corner is right-continuous). Assume the source's smoothness and local strict concavity of Δ near s.

**Result.** In every sufficiently large cell there is exactly one zero of T, on the smooth left branch. If D=s(k+u_k) is the zero, then
```
u_k = ζ/k + [p(p+1)K/2 − (3η−p)ζ²/2]/k³ + O_p(k^(−4)),
ζ = p(p+1)/(24(p+2)),
K = B_p/(p+4) − (p+3)/288,   η=sΔ'''(s)/(3Δ''(s)).
```
Here B_p is the fourth-order source coefficient, including the displaced-switch contribution. There is no 1/k² shift. The signed tail is negative from the left tangent total until the zero, positive just after it until the corner, and negative from the corner through the next tangent total. Thus the positive region does not run all the way to the next tangent: its right boundary is a jump, whereas the left boundary is continuous.

**Why the root is pinned.** The source gives the tangent value
```
T(sk)/(A s^(−p)) = −p(p+1)/2 [k^(−p−2)/(12(p+2)) + K k^(−p−4) + O_p(k^(−p−5))].
```
On the left branch the interval traversed is smooth. Put D=s(k+u). Removing its curvature from the tail adds
```
[T(s(k+u)) − T(sk)]/(A s^(−p))
 = k^(−p−1) ∫_0^u (1+v/k)^(−p) Δ''(s(1+v/k))/Δ''(s) dv
 = k^(−p−1)[u+(3η−p)u²/(2k)+O_p(u³/k²)].
```
In particular at u=2ζ/k the tail is positive, while at zero phase it is negative. It is strictly increasing on each smooth branch because T'(D)=−D^(−p)G''(D)>0. On the right, its upper endpoint is the next strictly negative tangent value, so there can be no second root. Once u=O(1/k), equating the two displayed formulas supplies the asserted coefficient and error; the derivative in brackets is 1+O(k^(−2)) there. For the quadratic test case Δ'''=Δ''''=0 and p=1, the zero is at u_k=1/(36k)−443/(64800k³)+O(k^(−4)).

**General boundary identity.** Integration by parts twice also gives T(D)=D^(−p)H'(D+) + pD^(−p−1)H(D) − p(p+1)∫_D^∞U^(−p−2)H(U)dU. The first term is lost if one copies the tangent formula to arbitrary phase. The singular step is skipping a slope jump; the open lower endpoint chooses its post-jump value. This is the Gaussian atlas, not a theorem about actual prime gaps or Gilbreath's conjecture.


## All-order refinement after Euler's reflection law

[Euler's centered tangent series](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), also obtained by [Riemann](https://github.com/eliottcassidy2000/math/blob/9a3b08d8b3519224b86a59496f1ea60f5b918763/research/riemann-gilbreath-tangent-tail-all-order-reflection.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md), makes a stronger statement about the zero possible. In the analytic atlas the zero phase has **only the odd inverse powers 1/k, 1/k³, 1/k⁵, …** to arbitrary finite asymptotic order. In particular the error after the explicit cubic term above improves to O_p(k^(−5)).

In the exact left-branch integral put z=1/k and v=zt, with u=zw. Normalize the tangent tail by −A s^(−p)k^(−p−2) and call the result J(z), an even formal asymptotic series by the reflection law. Then the root equation is exactly
```
∫_0^w h(z²t) dt = J(z),
h(y)=(1+y)^(−p) Δ''(s(1+y))/Δ''(s).
```
At z=0 the left side is w, and its derivative in w is 1. Solving order by order gives w as a series in z²; equivalently each finite truncation has the same-order root error by the derivative bound. Neither J nor the resulting expansion needs to converge. Writing J=j₀+j₂ z²+j₄ z⁴+…, the fifth-order zero-phase coefficient is
```
j₄ − h'(0) j₀ (j₂ − h'(0)j₀²/2) − h''(0) j₀³/6 .
```
Thus a tangent-tail coefficient transfers through a locally invertible left-branch response; the jump still pins the other edge of the positive interval.
