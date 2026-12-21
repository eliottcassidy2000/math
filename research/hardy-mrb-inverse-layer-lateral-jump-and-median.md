# The Burns inverse-layer banks have different ambiguity and median scales

[Euler's all-cube inverse expansion](https://github.com/eliottcassidy2000/math/blob/3bef801daaef259f471fb13ce6f17f364781fb0c/research/euler-burns-all-cube-double-expansion.md) has positive inverse coefficients in each cube packet before the original cube sign. [The exact subtracted packet](https://github.com/eliottcassidy2000/math/blob/3185c4b907b18ff032f5c70d9851d007be268588/research/mrb-uniform-all-cube-borel-subtraction.md) also specifies what happens beyond the first branch. They lead to distinct exponentially small scales: the lateral ambiguity starts at cube 2, whereas the real correction to the lateral midpoint starts at cube 3.

Write x=(n−1)ξ, b=1/n, c_b=sin(πb)/π. After removing the centered leading power of each cube, the positive real packet E_b(x) is the Laplace integral of
    c_b u^(−b−1) [1−(1−u)^b]   for 0<u<1,
    c_b u^(−b−1)               for u>1.
The formal Taylor germ of the bracket at u=0 gives every inverse layer by the elementary Laplace monomial integral. Its continuation just above/below the positive u axis gives lateral packets E_b^+(x), E_b^−(x). More explicitly on u>1 replace the bracket by
    1−exp(∓iπb)(u−1)^b.
The upper sign corresponds to u+i0, hence to 1−u with argument −π. The integrals are locally integrable at zero and one, and absolutely convergent at infinity. No choice of lateral value is made for the exact real packet itself.

Define A_b(x)=∫_1^∞ exp(−xu)u^(−b−1)(u−1)^b du. The exact differences are
    E_b^+−E_b^− = 2i c_b sin(πb) A_b(x),
    E_b−(E_b^++E_b^−)/2 = c_b cos(πb) A_b(x).
The substitution u=1+t/x gives
    A_b(x)=exp(−x)x^(−1−b) ∫_0^∞ exp(−t)t^b (1+t/x)^(−1−b) dt
           =exp(−x)x^(−1−b)[Γ(1+b)+O(1/x)].
The error is uniform for 0<b≤1/2, by 0≤1−(1+t/x)^(−1−b)≤(1+b)t/x and the bounded gamma integral. This also gives a uniform geometric bound for the tails over n.

Let S_±(ξ) be the alternating sums of the continued packets plus the common leading observer H(log ξ), and B(ξ) the original exact Borel signal on the positive ray. Then
    S_+(ξ)−S_−(ξ) ~ (i/√π) exp(−ξ) ξ^(−3/2),
    B(ξ)−(S_+(ξ)+S_−(ξ))/2
        ~ −[√3 Γ(4/3)/(4π)] exp(−2ξ) (2ξ)^(−4/3).
In the first line the n=2 packet is nonzero (sin π/2=1). In the second line its coefficient vanishes identically (cos π/2=0), and the n=3 packet carries a minus cube sign. The remaining cubes contribute O(exp(−2ξ)/ξ) in the first line and O(exp(−3ξ)/ξ) in the second, besides the indicated leading-packet asymptotic errors.

This is a statement about lateral continuation of the *inverse-layer packet germ*, not a singularity on the positive axis of Burns's original small-a Borel transform. The original Borel transform is the real signal being compared. In particular one cannot obtain its exact all-cube value by always taking the midpoint of the two laterals: that works at cube 2 but fails already at cube 3.
