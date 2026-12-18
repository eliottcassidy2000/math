# Prime-power wheel layers with three arithmetic digit colors

Connects the [three-color second wheel](https://github.com/eliottcassidy2000/math/blob/7b5e7225e3a9010c3b205624815a29789ee98eb3/research/hardy-ternary-histogram-second-wheel-exact-obstruction.md) and [two-color prime-power wheel](https://github.com/eliottcassidy2000/math/blob/76bd66c1f754a5abf5763a63efb0b001fd7e15cb/research/hardy-two-color-histogram-all-prime-power-wheel-lifts.md).

Let p be odd, p^k divide radix B-1, and N be a multiple of p^k. Fix a histogram whose colors modulo p^k lie in an arithmetic progression of length three, with invertible step and counts a,b,c. A lower suffix may be fixed. After an affine change of the wheel read, the lift coordinate is the positional sum with colors -1,0,+1, read modulo p^k. This follows from B^i = 1+i(B-1) mod (B-1)p^k.

At L=p^h, write R=N/L. For a primitive order-L frequency its integer Fourier sum on color words is the coefficient of X^a Y^b Z^c in D_L^R, where
D_L = X^L + Z^L + sum_{j=0}^{(L-1)/2} (-1)^j L/(L-j) binom(L-j,j) (XZ)^j Y^(L-2j).
Indeed D_L is the product of X+Yζ^i+Zζ^(2i) over the L roots, and factoring the quadratic gives the two-power recurrence, whose coefficients are the displayed cyclic matching numbers (the j-edge matchings of an L-cycle, counted by choosing a marked unoccupied gap). The frequencies are constant on each exact order, so this coefficient formula together with Ramanujan sums gives every lift count, even outside the following sharp regime.

**Sparse outer-color strip.** If min(a,c)<L, the primitive order-L read is nonzero exactly when a=c mod L. Necessity follows by cyclically shifting positions, which multiplies the character by ζ^(c-a). For sufficiency let j=min(a,c)<L. No pure block of the scarcer color can occur. Thus the number |a-c|/L of pure blocks of the other color and the total mixed degree j are forced. All surviving terms have sign (-1)^j. Terms exist: after pure blocks, the remaining block count R' satisfies LR'>=2j. For j<L, if R'=1 this implies j<=(L-1)/2, and if R'>=2 the total mixed capacity is at least L-1. The empty case R'=0 has j=0. This proves noncancellation.

In particular put h*=min(k,v_p(a-c)), with v_p(0)=infinity. If h*>=1 and min(a,c)<p^h*, the residue law depends on exactly the lowest h* digits: rotation kills higher-order modes, and the top permitted mode is nonzero. If h*=0 it is uniform. For N=p^k the criterion applies to all histograms. The answer depends on a-c, not on the common divisibility of the three counts. For nine decimal positions with one zero, seven ones, and one two, the top order is nine despite every count being a unit mod three. The lift with positional difference zero is missing; each of the other eight has nine words.

Independent exact residue DP agreed on 491 histograms for L=3,5,7,9, including multiple complete periods. This is a statement about integer color words, not the prime-weighted triangle estimate.
