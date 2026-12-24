# Exact all-height horizon for power-of-two smooth exponent shifts

Extends [the smooth two-start shift fence](https://github.com/eliottcassidy2000/math/blob/2ca8b02af5d51da654d022bba7415879e8970ca1/research/lagrange-plasma-smooth-fixed-shift-million-fence.md) and [Heraclitus's closing-bit classifier](https://github.com/eliottcassidy2000/each-problem/commit/c3b0a9d5af3e0a85081381b30a3626079e2501a8). Compare 9^(−M) and 9^(−M−h) on the plus {101,110} macro grammar. A closed pair has both endpoints odd. The exact maxima for h=2^j, over all M>=0, are:
    literal = floor(j/3)+1 + 1[j≡1 mod3];
    closed  = ceil(j/3).
Thus a single shift bit does not give a uniformly bounded horizon; its position sets the base horizon, and its post-split excess is at most one. The same formulas hold whenever h=2^j u with u≡1 or7 mod8 (and for all odd u when j≠1 mod3).

## Sixteen suffices after a long common prefix
Let A=9^h, r=9/8, and compare X=A Y + D. Since v₂(A−1)=j+3, both starts have the same literal prefix of length L=floor(j/3)+1 on every surviving length-L class; there exist such classes. On any such common prefix, D=(1−A)C/8^L with C the macro affine carry. C≡7 mod8 because the first letter is 101 and all later carry coefficients are multiples of eight. At that endpoint:
- j≡0: D is odd, so the next pair cannot start and the current pair cannot close. The preceding endpoint has even difference and can close.
- j≡2: D≡4 mod8, so the next pair cannot start, but the current pair can close.
- j=3m+1: D has valuation one. Therefore exactly one next pair works, with intercept difference −2 for D≡2 or +2 for D≡6.

For the last case put B=(A−1)/2^(j+3). Repeated squaring from (9²−1)/16=5 gives (9^(2^j)−1)/2^(j+3)≡5 mod8 for j>=1; raising to odd u multiplies this unit by u modulo 8. Hence D=−2BC≡10u mod16. The next offset is D'=(9D+c_X−A c_Y)/8 with A≡1 mod16. If u≡1,7 mod8 its numerator is 8 mod16, so D' is odd. That last literal pair is not closed and another macro cannot start. This proves the stated all-height formulas. For completeness, every claimed possible closed endpoint with even D can be obtained: replacing M by M+8^(L−1) changes 9^(−M) by valuation 3L, so its length-L word is preserved and its terminal parity toggles. The other endpoint toggles with it. At depth zero closure is automatic.

The other two odd-unit cases u≡3,5 produce *even* D' at the first split. They therefore cannot be excluded by this low precision test. Shifts 6 and 10 already demonstrate the longer continuation in those channels. A weight-two shift theorem or an excess bound for all u is not proved here. Direct intercept controls at j=0,...,15 give literal lengths 1,2,1,2,3,2,3,4,3,4,5,4,5,6,5,6 and close at the displayed ceiling.

## Random reading and methods that do not transfer
- [Plasma short intervals, lines 1–50](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/short_intervals.tex#L1-L50) distinguishes shared site/date/count from exceptional mass. Our exact two-start split is not their coalescence estimate for an interval of positive starts.
- [Two reset words](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session170_holonomy_homotopy_20261103/guards/NOTE.md): an endpoint transfer can compress a long word into a named register. Its Tribonacci reset does not predict the dyadic overshoot.
- [Protected update barrier](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/information/UPDATE_BARRIER.md): intermediate physical states can leave a promise while the coarse datum stays valid. Here odd endpoint difference invalidates closure even after a literal pair has passed.
- [Square-root word connectors](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/squares/NOTE.md): retain affine intercept and endpoints, not just existence of an unpointed route. Its isometric slope is different from 9/8.
