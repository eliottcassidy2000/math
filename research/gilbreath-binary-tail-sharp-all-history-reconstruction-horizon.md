# Exact cumulative reconstruction horizon for binary Gilbreath tails

The [all-history weight map](https://github.com/eliottcassidy2000/math/blob/c63e6b67bf21dfd735deceaa39c72cc2689e0d92/research/gilbreath-binary-tail-all-history-weight-tomography.md) identifies the labelled residue-lane weights at each horizon t, but one horizon alone may not determine the initial tail. At width N≥2 choose a power of two P with P<N≤2P and put L=N−P. Then the *first guaranteed reconstruction horizon using all earlier reports* is exactly
```
max(floor(P/2)+1, L).
```
For N=1 it is zero. At width 2P this is P, not P+1. Only the all-history map at the last horizon and the zero-control **weight parities** at the earlier horizons are needed for the upper bound.

## Upper bound: the truncated partner leaves a single leading witness

Encode binary words as polynomials modulo x^N. Write D=1+x and U=D^(-1); time t has zero-control state z=U^t b. At the claimed horizon t≤P, the next power of two at least t is P. If two initial tails match all reports then their zero-control states at time t differ by a polynomial (1+x^P)d, deg d<L: a singleton lane must agree, and a two-site lane of equal weight can only differ in both sites (or neither).

If d≠0, write r=deg d and let j=L−r. Then 1≤j≤L≤t. At time t−j their difference polynomial is (1+x^P)(1+x)^j d, truncated at degree N. Put A=(1+x)^j d, whose degree is exactly L and whose leading coefficient is 1. The weight parity of the difference is the sum of the coefficients of A in degrees ≥L: every contribution below L occurs twice, once unshifted and once shifted by P; the leading term in degree L is shifted precisely beyond the right boundary. The parity is thus 1, contradicting equality of the earlier zero-control weights. This also gives an explicit triangular inversion: take an arbitrary representative at time t of the measured lane weights, transport it backward, and solve for the remaining pair swaps from earlier parity differences in decreasing order of degree.

## Lower bounds: translated truncated Pascal packets

If t<L, compare the two initial packets D^t and x^P D^t. At every earlier horizon s≤t the two zero-control packets are D^(t−s) and its P-translate, with both supports fully inside the word. The perturbation for each binary boundary history at that horizon is P-periodic, so its XOR with either packet has the same weight: each lane sees the same number of changed positions bearing the same background bit. These are distinct words.

If P≥2 and t≤P/2, compare instead D^t and x^(P/2)D^t. They both fit since the furthest degree is ≤P<N. Every earlier perturbation is P/2-periodic, giving the same obstruction. When P=1 the initial count at N=2 cannot distinguish 01 and 10. Together the lower bounds cover exactly the horizons below the stated maximum.

Exhaustive check over 131,068 initial words across widths 2 through 16 used labelled lane weights as the report signature. The first successful horizons by width were 1,2,2,3,3,3,4,5,5,5,5,5,6,7,8. The proof covers arbitrary widths. This improves the fixed marked-seam observer only; it does not show that actual prime appends keep the seam binary.
