# The sharp two-window smooth read has an elliptic-integral profile

For the [smooth staircase signal-to-noise problem](https://github.com/eliottcassidy2000/math/blob/453efe9ed20f18619e4a4c0fbaf99458663e0f02/research/cauchy-staircase-optimal-smooth-semicircle-read.md), use the same continuum variance V(f)=E(f,f)/(2π), E(f,f)=∫ f|D|f. Restrict the smooth weight to D=[−b,−a]∪[a,b], with 0<a<b in the scaled coordinate. Measuring the mean response by ∫ f, the sharp ratio |∫ f|/√V(f) is

    π sqrt(a²+b²−2c),
    c = [∫_a^b x² dx / √((x²−a²)(b²−x²))]
        / [∫_a^b dx / √((x²−a²)(b²−x²))].

The unique optimizer in the energy completion, up to scale, is even and zero off D. On the right component its derivative is

    g'(x) = (c−x²)/√((x²−a²)(b²−x²)),   g(a)=g(b)=0.

In particular, pasting two independent semicircles is not optimal. Even though the supports are disjoint, their half-Laplacian cross-energy is strictly negative for two positive profiles.

## Proof and sharp constant

Let S(z)=√((z²−a²)(z²−b²)) be the analytic branch off D with S(z) asymptotic to z² at infinity. The function F(z)=1−(z²−c)/S(z) decays as O(z^−2). Its upper boundary value on (a,b) has real part 1 and imaginary part (x²−c)/√((x²−a²)(b²−x²)); the imaginary part switches sign on the left component. The Cauchy integral formula along the two cuts gives F(z)=(1/π)∫_D g'(y)/(z−y)dy: the jump is −2i g'(y), and the small circles at endpoints contribute zero since the singularity is inverse square root. Thus its real boundary value is the Hilbert transform of g', so |D|g=1 on D. The weighted-average choice of c makes the integral of g' vanish on each component, giving a continuous supported g. The derivative changes sign once on each component, so g is positive in the interior. Inverse-square-root endpoint derivatives give finite energy and approximation by smooth compactly supported weights just as for the single semicircle (shrink within each component and mollify).

Cauchy–Schwarz now gives |∫f|²=|E(f,g)|²≤E(f,f)∫g, with equality only for its scalar multiples. Integration by parts and u=x² give

    M=∫_D g = ∫_(a²)^(b²) (u−c) du/√((u−a²)(b²−u))
       = π[(a²+b²)/2−c].

Thus the ratio is √(2πM), and at fixed mass m₀ the exact variance penalty is V(f−(m₀/M)g), beyond the minimum m₀²/(2πM).

For comparison, taking the two isolated semicircles gives equal positive profiles h₁,h₂. On disjoint supports E(h₁,h₂)=−(1/π)∫∫ h₁(x)h₂(y)/(x−y)² dxdy<0, by the difference-quotient kernel of |D|. Therefore even their sum beats the signal-to-noise ratio computed under independence; the exact g optimizes the coupled problem. As a↓0 with b fixed, the denominator defining c diverges logarithmically while the numerator stays bounded, so c→0 and the formula recovers the single interval [−b,b].

This optimizes the continuum smooth mean-to-noise functional, not the finite adaptive TV or Gilbreath's conjecture.
