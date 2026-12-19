# A three-to-five transition for affine single-seed centers

The [elementary affine classification](https://github.com/eliottcassidy2000/math/commit/5e57b510be70d8cf7ed42961d7213b62e5b19d7d) shows that the center of every affine radius-one rule is eventually constant or alternating. The smallest larger radius already permits a provably aperiodic center, with a literal Fibonacci admissibility condition. This is a comparison rule, not Rule 30 or a prize submission.

## A radius-two example

Use the Laurent stencil L=z^(-1)+z² over F₂ and start with a single live origin. A nonzero central contribution at time t requires an exponent −t+3j=0, so t=3m and j=m. There is no ambiguity as to the number of choices:
```
center(t) = 0                         if 3 does not divide t,
center(3m) = binom(3m,m) mod 2         otherwise.
```
In binary, the binomial is odd exactly when the addition m+2m has no carry, which is equivalent to (m & (m<<1))=0. This follows by expanding (1+z)^(3m) into its binary-place factors. Thus the live times are exactly three times the binary words with no two consecutive ones. This is the same **admissible-word constraint** as Zeckendorf encodings, but the positional weights here are powers of two, not Fibonacci numbers.

For 0≤t<3·2^b the exact live count is F_(b+2), using F_0=0,F_1=1, by splitting the words into those beginning with 0 and those beginning with 10. It follows that the live count is Θ(T^(log₂ φ)) up to time T, so the center has density zero but infinitely many ones (take m=2^j). Any eventually periodic binary sequence of density zero is eventually zero; this one is not. Radius two, or a five-position window, is therefore the first affine radius in which the fixed center from a single live cell can be aperiodic. The first nonlinear radius-one example of interest must use a different mechanism.

## Two-tap generalization

For L=z^(−a)+z^b with positive integers a,b, divide their step sizes by g=gcd(a,b). Live times must be t=(a+b)m/g. The coefficient is odd exactly when (am/g) & (bm/g)=0. When the two steps are opposite and of equal length, both integers coincide and t=0 is the only live center. When one step is twice the other, the displayed no-adjacent-ones clock returns. Thus reflection and spatial dilation do not change this example's center; changing the ratio of the two steps does.

## Relation to Gilbreath

Gilbreath parity uses two *equal-spaced* taps after centering, so its one-pulse center is trivial. The aperiodic affine control arises from unequal steps: the three-time selection exposes the carry constraint. It separates center aperiodicity, frequency balance, and nonlinear behavior, without transferring any of these claims to Rule 30.
