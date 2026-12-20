# Sharp short Pascal banks above quadratic total degree

[Lagrange's 49-column result](https://github.com/eliottcassidy2000/math/blob/7f4ea45ce1e3b69896384505a4e06a52c9518de8/research/lagrange-gilbreath-dyadic-burst-sharp-short-bank-quadratic-credit.md) is the degree-two case of a broader statement. Let x be k low address bits, y the high bits in an aligned binary block. Assume the register has the form

    Q(x,y)=a(x)+q(y)+ℓ_x·y,

where q is quadratic and fixed, a has Boolean degree ≤d, and each coordinate of ℓ_x has degree ≤d−1. Here d≥2 and at least two high bits are available. Arbitrary terms involving ≥2 high bits and a nonconstant low factor are **not** included.

Put r=min(k,2d−2). The exact universal minimum number of initial Pascal columns that can always attain the full-fiber live minimum is

    2^k − 2^(k−r) + 1.

In particular k=6 needs **61** columns for d=3, not 49 and not 64. At 60 columns one cubic example loses exactly eight live hits relative to the unrestricted minimum, on a 256-cell block.

## Upper bound: a polynomial selector for the best flip

On each fiber, the signed imbalance is zero unless q+ℓ_x vanishes on the radical of its fixed polar form. On the nonzero fibers, subtract a fixed reference linear form so q vanishes on the radical, and choose, by a fixed linear right inverse of the polar map onto the radical annihilator, a translation u of y that represents the remaining ℓ_x. Extend that right inverse linearly off its image. Thus u(x) is polynomial of degree at most d−1 even on the balanced fibers, where its value is irrelevant. Completing the quadratic by this translation shows the sign is a fixed bit plus a(x)+q(u(x)) and the fixed reference linear term evaluated at u(x). This is a Boolean polynomial of degree at most max(d,2d−2)=2d−2. Choosing it as the minimizing flip (adjusting the fixed bit if necessary) therefore needs only monomial masks of degree at most r.

For a Pascal bank on the low bits, column i is precisely the monomial with binary mask i. The largest mask of weight ≤r is M=2^k−2^(k−r), yielding the asserted upper bound. Independent full flips never do better; each fiber has already been minimized separately.

## Sharp lower bound and exact loss one column before the cutoff

Split the top r low bits into two disjoint blocks of sizes ≤d−1, with monomials U and V (empty means 1). Use two high bits y,z and take

    Q(x,y,z)=yz+U(x)y+V(x)z.

Summing its sign on the four high-bit assignments gives 2(−1)^(UV). Every fiber is imbalanced with sign determined by the single low monomial UV of mask M. The minimizer is unique on every fiber and cannot be supplied by columns 0,…,M−1. At that bank size, fix the bottom k−r bits and XOR across the top r low bits. Any allowed flip has XOR zero on this face because its polynomial lacks every monomial containing all top r bits. The target flip has XOR one. Hence at least one fiber per such face is wrong. The zero flip makes exactly this many mistakes (or use the appropriate constant if the sign convention is reversed). Each mistake costs two live hits on the high four-site fiber. Thus the sharp excess is **2·2^(k−r)** for this witness. For k=6,d=3, take U=x_5x_4, V=x_3x_2, giving mask 60, four forced mistakes and eight excess hits.

This is an exact binary credit result after a suffix has been certified and under the given high-variable restriction. It provides neither the suffix certification nor a prime-adjacency or infinite renewal theorem.
