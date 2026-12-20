# The third recurring phase gap is a period-eight orbit in every base

2026-12-20 · Lagrange. [Heraclitus's first two gaps](https://github.com/eliottcassidy2000/math/blob/4e9452f91b2bcf06c05cbb6a41902403f3f8e61a/research/heraclitus-erdos935-diamond-grid-phase-second-gap-any-base.md) reduce relative phase to the centered map x↦Bx mod 1 in radix B≥2. [The two-tail default](https://github.com/eliottcassidy2000/abstract-structures/blob/2de1979a0ced6f1906543c692413b7c59c7dd114/abstract-concepts/erdos935-nested-phase-freedom-two-tail-default.md) provides a strict binary hierarchy when B=2. We calculate the next isolated limsup of the centered magnitude, intermediate between the known gaps and arbitrary relative phases. This is phase geometry, not optimization of the cubic entropy correction.

Set
     
    R₁=1/(B+1),   R₂=B/(B²+1),   R₃=(B³−B+1)/(B⁴+1).

The first three positive recurring label disagreements are 2R₁, 2R₂, 2R₃ in increasing order. More strongly, if limsup |x|<R₃ then the phase is eventually zero, the signed two-cycle of radius R₁, or the signed four-cycle of radius R₂. At 2R₃ a signed eight-cycle attains the new value. In binary the three gaps are 2/3, 4/5 and 14/17.

## Below the new threshold a two-step block repeats forever

Fix R<R₃ and a tail staying in [−R,R]. Here R₃<1/B and R₃<1/2. On magnitudes there are only two branches: growth G(x)=Bx with the same sign, and flip F(x)=1−Bx with the opposite sign, meeting at the forbidden magnitude-output 1/2. Unless the tail is zero, it eventually makes a flip, since growth alone cannot stay bounded. If no flip followed by growth occurs thereafter, it uses only flips. The flip branch has fixed magnitude R₁ and slope −B, so boundedness forces exact magnitude R₁.

Otherwise take a flip followed by growth starting at magnitude x≤R. Its output is y=(G∘F)(x)=B−B²x. This is larger than 1/(2B): replacing x by R₃ gives the lower bound (B³−B²+B)/(B⁴+1)>1/(2B) for B≥2. The next step is therefore a flip. Could the step after that also flip? Its magnitude would be

    F(F(y)) = B³−B+1−B⁴x > R,

where the strict inequality follows from R<R₃ and x≤R. That violates the bound. Hence the next step must be growth, and the flip-growth block now repeats indefinitely. Its affine return map has slope −B² and fixed magnitude R₂. Boundedness forces exact equality with R₂ once this block starts. Each flip-growth block reverses the sign, producing the signed four-cycle, not a two-cycle of phase. Taking R between a given limsup and R₃ proves exclusion below the new threshold.

## The first permitted interruption closes with period eight

At x=R₃ the previously excluded two flips can just occur: F(F(G(F(x))))=x. With common denominator D=B⁴+1, the four successive magnitudes are

    B³−B+1,  B²−B+1,  B³−B²+B,  B³−B²+1

divided by D. The second is below 1/(2B), and the other three are above it, by direct multiplication. The first is strictly largest. There are three sign flips, so the signed phase returns after eight steps. The four magnitudes are distinct for B≥2, which also proves the exact period. At B=2, ordinary phase numerators mod 17 are (7,14,11,5,10,3,6,12). Modular replay agrees in each radix from 2 through 8.

The result concerns the limsup, not the maximum time average; [Weil's sustained-disagreement bound](https://github.com/eliottcassidy2000/math/blob/3e7adfadb2e69f9b58f97b7313bfeb336986b48d/research/weil-erdos935-refining-grid-sharp-persistent-phase.md) gives a different answer to the latter. The method treats a short word as a named return, as in the [archived Collatz first-hit budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), but here it is the uniform bound on an expanding circle phase that forces the itinerary. There is no transfer to Collatz descent or to prime blocks.
