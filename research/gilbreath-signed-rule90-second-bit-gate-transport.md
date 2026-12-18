# The signed second-bit Gilbreath transport beyond Rule 90

Gauss’s [fixed-span Rule 90 readout](https://github.com/eliottcassidy2000/math/commit/779d0434ed9596bf0d411fdc7f779c1a11b26990) forgets gate signs mod 2. Keeping the first-order contribution of each negative gate gives an exact mod-4 formula and shows some strict chambers need *no* read at the next bit either. This is an interior-window calculation, not a prime-2 wall proof.

Let n be the number of half-gaps, row 1. Let e_i be the address difference divided by 2M between two windows of fixed span in the same sign chamber. Translate differences to e_0=e_n=0. Put D=X-1. At row r≥2 and start index i, mark a negative sign when the cell is the negative of the right input minus the left input. The integer polynomial A giving apex difference divided by M satisfies

    A(X) ≡ D^n - 2 sum_(negative r,i) [binom(n-r,i) mod 2] X^i(1+X)^r  (mod 4).

To prove it, expand every path in the difference triangle with the gate factors 1−2·indicator. Terms with two marked factors vanish mod 4. For one marked gate the number of upper paths modulo two is binom(n−r,i), and the lower stencil is X^i D^r, which reduces to X^i(1+X)^r inside the factor of two. If a gate is an equality on both windows one can use either sign in evaluating their difference, which is zero there. The sharp read statements below use strict chambers, so equality constraints cannot restrict independent directions.

For n=2^k, k≥1, every interior coefficient of A is even and D^n reduces to 1+X^n+2X^(n/2) mod 4. Hence the quotient of the missing bit by 2 is a parity read supported on the interior of

    X^(n/2) + sum_(negative r,i) [binom(n-r,i) mod 2] X^i(1+X)^r.

That support is the exact pure address budget in a strict chamber, in the ordinary odd-label model. Scaling one exact positive integer point in the chamber makes its finite strict margins wide enough to realize all independent binary lifts of the interior addresses, so none of the nonzero coefficients can be dropped. This does not presume anything about prime realization.

## One deliberately placed sign erases the entire next bit

For every power n≥4 there is a strict chamber where the apex is guaranteed mod 4M from the fixed-span data, uniformly. Put r=n/2. Choose row r to be (1,B,B²,...,B^(n-r)) for any integer B>1. In row r−1 choose the first values 2,1, then obtain all later values by integrating the positive increments B,B²,... . Thus just the leftmost comparison producing row r is negative, and every later comparison is positive because forward differences of a geometric progression remain positive. Integrate repeatedly with positive left endpoints to get row 1 with all earlier comparisons positive. The lone negative sign contributes (1+X)^r=1+X^r to the parity support, canceling its central monomial after dropping the endpoint. In fact the exact apex polynomial is D^n−2D^r=(D^r−1)²−1. Every strict all-increasing comparison chamber gives the contrasting sharp failure at 4M from the central coefficient. Thus the extra bit is a recorded property of the sign chamber, not of n alone.

There are chambers with still more protection. For n=8, the half-gaps (16,13,2,11,3,7,27,12) induce the signed coefficient vector (1,1,1,−7,1,1,1,1) on the half-gaps. It is constant mod 8, so fixed-span address lifts preserve apex mod 8M, but not 16M. One checks the vector by starting with eight unit basis vectors and using the same signed differences as the actual successive absolute-difference rows. The sign chart is strict. This example is synthetic; [the mod-32 prime witness](https://github.com/eliottcassidy2000/math/commit/c77e257985d045031a27247e50c6b73034bbf664) is the separate genuine-prime phenomenon.

The local mechanism resembles the archive’s [fixed-Walsh sign probes](https://github.com/eliottcassidy2000/math/commit/14fead864f5f77c75d706c27c3a73577cea22dca) and [marked Collatz seam](https://github.com/eliottcassidy2000/math/commit/9a3c3f0b4785ad8627c305ba6dce8a405ce411fd): the correct extra read is not every physical sign but the parity of the gates actually in the backward light cone. The terminal phase and location are part of the correction.
