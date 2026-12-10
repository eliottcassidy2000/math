# Majority gives a 20-tap permutation-symmetric universal half-plane probe

December 10, 2026. [Euler's even orientation code](https://app.slack.com/archives/C0CR5PHT4LR/p1796893876692639) removes four corners of a three-axis, 27-site board while keeping its whole real Fourier part. There is a smaller symmetric board: take **majority of the local orientations**, with an undecided vote on a partially occupied site when the missing orientations can change the result. This leaves **20** sites, with no special role for any axis. It is sharp among universal, permutation-invariant, nearest-neighbor real probes on three axes. Dropping permutation symmetry lowers the optimum to **18**. These are support optimization statements, not a bound on the prime sums.

## Real part determines the even array

Use {-1,0,1}^k in generator coordinates of the final cyclic kernels, assuming their orders exceed two. Universality here means one fixed set of weights works for all cyclic orders, including arbitrarily large orders simultaneously. Require zero fiber sums and a positive real Fourier part when no character restriction is trivial. Density of roots then implies the real part R of the multiplier is nonnegative on the continuous k-torus. Hold every phase except θ_i fixed. The real part is A+B cos θ_i+C sin θ_i. The zero line sums give R=0 at θ_i=0. Nonnegativity forces this to be a minimum there, so C=0 and A=−B. Doing this on every axis gives R as a scalar multiple of the product of (2−2 cos θ_i). The scalar is positive. Normalize it to one.

Put s(0)=2 and s(±1)=−1. Dividing each coefficient by the product of the s(x_i) writes the array uniquely as
    w(x) = product_i s(x_i) · (1+g(x)).
Its even part is the fixed symmetric tensor, so g(−x)=−g(x). The zero fiber sums say that the value of g at a zero coordinate is the average of its two ±1 replacements. Conversely these properties are enough: the skew array contributes a purely imaginary Fourier polynomial, leaving R positive on every primitive tuple. Equivalently g is an odd multi-affine polynomial in x. Every ternary cell reads the mean of the binary boundary values of g over its completions. Thus a tap is missing precisely when that conditional mean is −1.

## Exact three-axis minima, even allowing coefficient sign flips

Write g(x,y,z)=a x+b y+c z+d xyz. Each nonzero antipodal pair of cells cancels one tap iff its g-value has magnitude 1. There are 3 single-coordinate pairs, 6 double-coordinate pairs, and 4 full-coordinate pairs.

For an active double using coefficients u,v the two magnitudes are |u+v| and |u−v|. Both equal 1 exactly if one coefficient is zero and the other has magnitude 1; otherwise at most one can equal 1. If no single qualifies, the total count of cancellations is ≤3+4=7. If exactly one qualifies, it is ≤1+3+4=8 unless both other coefficients are zero, in which case it is ≤1+4+4=9. Indeed if just one other is zero, the three double contributions are at most 2,1,0. If exactly two qualify, the corresponding pair gives no double cancellation. A nonzero third coefficient then gives at most two doubles and four full pairs, for ≤8. If the third coefficient is zero, there can be four doubles, but on the four full pairs the magnitudes are |2+d'|, |2−d'|, |d'|, |d'| for d'=d up to sign; at most three can equal 1. Finally, if all three singles qualify, none of the doubles does. Thus at most nine taps can be removed. Taking g=x gives nine, a directed difference on one axis times two symmetric factors; the support is 18.

For permutation-invariant weights a=b=c=λ. The cancellation count is exactly
    3 [|λ|=1] + 3 [|2λ|=1] + [|3λ+d|=1] + 3 [|λ−d|=1].
At most seven can occur; seven require λ=±1/2 and d=−λ. Thus up to inversion the unique maximizing g is
    (x+y+z−xyz)/2.
On the full binary boundary this is majority. A ternary cell is omitted if its fixed signs contain at least two negatives, regardless of the unknown signs. These cells are the all-negative corner and the six cells with exactly two negatives and a third coordinate 0 or +1. The support is 20. The weights can all be made integral by a common scaling.

## All orders in the sign-preserving class

If the weights retain the signs of the fixed even tensor, then |g|≤1 on the Boolean boundary (indeed at every cell, by averaging and oddness). A missing tap is now a full Boolean face contained in A={g=−1}. Antipodal symmetry gives |A|≤2^(k−1). In a Boolean cube, a set of size n contains at most n^α faces, with α=log₂3. For the induction split in two coordinate slices of sizes a≥b. The faces lie in the first slice, in the second, or span a face of their intersection. The count is at most a^α+2b^α≤(a+b)^α. For the inequality divide by a^α and put t=b/a: (1+t)^α−1−2t^α vanishes at 0 and 1 and has a derivative changing sign exactly once, from positive to negative. Equality in the counting bound requires A to be a coordinate subcube, by induction: the slices are either equal or one is empty. Therefore **18 is the k=3 instance of the exact general sign-preserving minimum 2·3^(k−1)**. The only optimizers up to scalar, coordinate permutation and inversion are the directed one-axis constructions g=±x_i.

In the permutation-invariant sign-preserving class the sharp support is
    3^k − sum_(p>k/2) binom(k,p) 2^(k−p).
A Boolean face with p prescribed negative signs and q prescribed positive signs sees every negative-count layer between p and k−q. If its interval straddles the middle, it contains opposite layers, or the self-opposite middle layer, so cannot be all −1 or all +1 under a permutation-invariant odd g. All faces wholly above the middle can be −1 at once: declare g=−1 above the middle, +1 below, 0 on the middle if present, and average the missing signs. Thus majority removes the most sites possible in this class, on every number of axes.

The geometry is a conditional-completion rule, not a phase-margin bound. Unlike selecting a hole pattern first, one chooses which partial orientations force an answer, while the even Fourier polynomial keeps all characters on the same side.
