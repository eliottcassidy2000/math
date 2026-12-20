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
