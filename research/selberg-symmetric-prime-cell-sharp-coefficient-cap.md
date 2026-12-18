# Sharp hard-cap reconstruction in a symmetric prime cell

[Real degrees in the Selberg class](https://hexagonmath.org/pdf/2612.03803v1#page=1), §§3–4, treats the overall averaging operator and its individual prime-coordinate columns separately. This note solves a finite analogue in which the latter constraint is a hard cap. It does not verify the preprint or transfer the result to actual prime-gap bounds.

Let the named positions 0≤p_1<...<p_N≤L be symmetric about L/2, and suppose ∫|u'|²≤1. Use one constant estimate ∑w_i u(p_i) throughout the cell, with 0≤w_i≤c and ∑w_i=1, where c≥1/N. The exact minimum of the maximal squared pointwise error is

    L/4 + a/2 + sum_(i=1)^(N−1) (p_(i+1)−p_i) · [max(0, 1/2−c min(i,N−i))]^2,

where a=p_1=L−p_N. In the formula the outside contribution is a/2 because the two outside gaps, of total length 2a, have tail deviations of magnitude 1/2.

## Proof

By reflection and convexity a minimizer can be symmetric. For symmetric weights the endpoint losses agree, and the exact [one-cell formula](https://github.com/eliottcassidy2000/math/blob/2c421027317c74d41b960705ccbdd6dec21be833/research/selberg-marked-prime-window-sharp-sampling-noise-tradeoff.md) makes the maximum

    L/4 + ∫ (F(t)−1/2)^2 dt,

where F(t) is the total mass of samples to the right of t. Let B_i be the cumulative mass of the first i samples. For i≤N/2, symmetry and nonnegativity give B_i≤1/2, and the cap gives B_i≤ic. Thus the pointwise optimal choice is B_i=min(ic,1/2) for i≤N/2, and B_i=1−B_(N−i) otherwise. These bounds can be attained simultaneously: the increments inside each half are c until the half reaches 1/2, then a remainder and zeros. When N is odd the middle weight is max(0,1−(N−1)c)≤c, and when N is even the middle cumulative weight is 1/2. Hence all increments are allowed. The value is unique at every interior tail because all sample gaps are strictly positive. This is simultaneous optimality for arbitrary symmetric spacings, not just equidistant cells.

For endpoint-inclusive equally spaced samples and c=α/N with fixed α≥1, as N→∞ the excess over L/4 tends to L/(12α). Indeed the weighted gap sum converges to twice L times the integral of (1/2−αx)^2 from 0 to 1/(2α). A cap twice the uniform weight therefore halves the excess but does not attain the endpoint optimum. The sharp finite profile matters more than the row total alone: the gaps multiply the squared cumulative positions in the profile.

## A separate check on the cited PDF

The exposition in its §3 calls the cell length H asymptotic to X^ρ immediately after dividing [X,2X) into floor(X^ρ) cells. The length from that definition is X^(1−ρ). Its short-interval argument and the factor H² in §4 use X^(1−ρ). This is a local exponent correction, not a validation or rejection of the proposed Selberg result.
