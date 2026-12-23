# Sharp multiple-separation ceiling and near-optimal initial probe-pair spectrum

Euler's reflected-bit penalty (seminar 1798037145.435129) together with the [exact t-read modular path theorem](https://github.com/eliottcassidy2000/math/commit/5353ab67024ebc700f152983b8cc9e2deb5f06da) gives a full spectrum of first-probe rigidity. In particular multiple-of-q separation has its OWN exact maximal capacity, and near the overall optimum the number of feasible marked first pairs is a simple generating function.

Odd q>=3, t=h+2; P_h=q2^h+h(q−2). Assume h>=1.

## 1. Multiple-separation exact ceiling

If the first probe separation is a positive multiple of q, then the largest solvable path has exactly
 Q_h=q(2^h−1)+1.
In the previous two-tail argument, let z=2^(h−1). A next query inside the sparse bridge has total span <=q2z−q+1, which is Q_h. An outside, nonaligned query was bounded by C_(h−1)(0)+qz−1. For h>=2 C_(h−1)(0)=qz/2; thus this is <=Q_h since z>=2. At h=1 this outside case is infeasible (there are at least two matching-residue points in its unchanged opposite continuation with no further reads). Outside aligned queries preserve the total span and pass to a previous-budget multiple-tail state, so induction again bounds by Q_h. This proves the upper bound. Achieve it by putting the two first probes at endpoints of a path of separation q(2^h−1). The shared endpoint-residue group then contains exactly 2^h equally spaced candidates, and each other residue group at most 2^h−1. Binary comparison gaps finish in h reads. This proves the exact strict separation from P_h:
 P_h−Q_h=h(q−2)+q−1.

## 2. Fixed nonmultiple separation and placements

Let D=kq+s, 0<=k<2^h and 1<=s<=q−1. Write k as h bits, prepend 1, and let R(k) count adjacent equal raw bits. Euler's penalty identity says its maximum capacity is
 n_cap(D)=P_h−γ(D),
 γ(D)=(q−2)R(k)+(q−1−s).
This follows from the left/right reflected-half maximum recurrence: each effective right step loses q−2, and the virtual complement flag equals1 iff the previous raw bit was0. Hence the effective right step is exactly a repeated adjacent raw bit. The extra endpoint loss is q−1−s. An initial separation not divisible by q is feasible at its capacity with equal dense end lengths C_h(k); in particular n_cap=2C_h(k)+D−1.

For any n>=D+1, the exact number of feasible **unordered placements** of those first two probes on the n-word path is
 max(0, min(m,C−1)−max(0,m−C+1)+1),
 where C=C_h(k), m=n_cap(D)−n.
To see this, first end lengths A,B include their anchor vertices, so A+B=n−D+1 and 1<=A,B<=C. Set a=C−A, b=C−B: they sum to m and each is between0 and C−1. Every such pair determines a unique placement and is feasible by the sharp mixed-tail protocol; no other placement can be feasible. This is the exact triangular placement spectrum, not just a count of separations. Multiply by2 if first/second ordering is counted. For n<D+1 the formula is interpreted as zero; maximum-capacity placement for the unique zero-defect separation is unique up to ordering.

## 3. Closed near-optimal generating function

Take n=P_h−δ, 0<=δ<P_h−Q_h, so multiple separations cannot work. Let J=floor(δ/(q−2)); assume h>J and
 q 2^(h−J−1)+h(q−2)>=3δ.
Then every eligible nonmultiple separation (γ<=δ) has C>=δ+1, so the placement count reduces to δ−γ+1. Indeed R(k)<=J guarantees at least one zero among the first J+1 raw bits, whence 2^h−k>=1+2^(h−J−1). From n_cap=2C+kq+s−1 and the penalty identity,
 2C = q(2^h−k)+h(q−2)−(q−2)R−q+2.
The sufficient inequality gives 2C>=2δ+2. This condition always holds eventually for any fixed δ as h grows.

The R histogram is binomial: choose exactly which raw adjacent pairs agree, starting from prepended1, uniquely reconstruct all h bits. The endpoint loss independently runs over0,...,q−2. Hence the exact number of unordered initial probe-pair placements at excess slack δ in this range is

 [z^δ] (1+z^(q−2))^h (1+z+...+z^(q−2)) / (1−z)^2.

The denominator is a literal allocation of the slack between the two end lengths. At δ=0 it gives1. For q=3 and δ=1 it gives h+3, for fixed δ it grows polynomially in h of degree floor(δ/(q−2)), not exponentially. This turns the previous separation histogram into the number of actual marked pairs. Outside the near-optimal range use the exact triangular placement formula above for each nonmultiple D; multiple separations need their own two-tail calculation.

There is a complementary typical view: uniform nonmultiple quotient/remainder address produces capacity loss equal to (q−2)Bin(h,1/2)+Uniform{0,...,q−2}, independent. Mean (q−2)(h+1)/2 and variance (q−2)^2 h/4+q(q−2)/12. Thus a typical separation is relatively close to the exponential capacity yet only polynomially many marked pairs work at fixed absolute slack. This is a precise worst/typical distinction analogous to the binary lift projection tilt, but with a different probability measure.

## Archive roads

- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): every repeat in the XOR address spends exactly q−2, while the remaining slack is a two-coordinate Ferrers allocation.
- [Curried Pascal zero-defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): Pascal binomial coefficients give the full defect histogram because the raw-to-repeat map is triangular and invertible.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost): a multiple separation identifies both endpoints in the residue chart and loses a quantifiable amount, while the distinct-address case pays the endpoint slack independently.

This is an exact marked search theorem, not a claim about Collatz's first descent or prime randomness.
