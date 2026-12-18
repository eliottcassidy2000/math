# Every maximum odd Mersenne progression clock leaves one rainbow cycle

Extend [Euler's 31-label rainbow-leave theorem](./tournament-31-maximal-progression-leaves-rainbow-pentagons.md) to the [odd Mersenne model](./tournament-mersenne-progression-clock-exact-capacity.md). Let m≥3 be odd, N=2^m−1, and use a unit distance's doubling clock on Z/N. **Every** maximum progression packing uses exactly (N−1)/3 triangles at each step and leaves a single rainbow m-cycle. This is a universal statement about maximum packings, not just the doubling-equivariant witness.

## Equality reduces the counts to adjacent defects

Rescale the unit distance to one. Let k_i be the step occupancies, x_i=k_i−(N−1)/3, and e_i=1−2x_i−x_(i−1) the number of uncovered distance-2^i edges. Indices are cyclic modulo m. Since a positive x_i forces x_(i−1)≤−x_i, the sum Σx_i can be zero only when every positive is exactly 1 and has predecessor −1, all remaining entries being zero. The adjacent pairs are disjoint. Here x_i≤1 follows from equality in the predecessor assignment and 2x_i+x_(i−1)≤1.

Suppose at least one defect pair is present. Set X=Σ_{x_i=-1}2^i. Modulo N one has Σ2^i x_i=X, because each adjacent (−1,+1) changes the sum by 2^i at its negative place even at the wrap. Then Σ2^i e_i≡−4X. The leave has even degree at each vertex: the original clock pair graph has degree 2m and any removed triangle removes degree two at each of its sites. Orient an Euler tour in each nonempty component. If f_i counts its negatively traversed distance-2^i edges, then 0≤f_i≤e_i and the net displacement is zero. Hence

    Σ2^i f_i ≡ −2X mod N.

The binary expansion w of W=N−(2X mod N) has zero bits exactly at the positive x_i, and ones everywhere else. (Cyclic shift of the negative mask by one is the positive mask.) Since some defect exists, 0<W<N.

## Why the carries cannot close

The congruence implies cyclic integer carries t_i satisfying

    f_i+t_(i−1)=w_i+2t_i.

For completeness, if F=Σ2^i f_i=W+kN then k≥0; start t_(m−1)=k and obtain the others recursively. Integrality follows because each partial sum of f−w plus k is divisible by the corresponding power of two. The recurrence gives nonnegative carries and a maximum of at most 3 since f_i≤3. At a positive x_i, both f_i and w_i are zero. At its negative predecessor, w=1 and f≤3, so that preceding carry is at most 2. Thus the carry leaving a positive is at most 1. Starting there and iterating the recurrence shows that **all** carries are at most 1: at every nonpositive site w=1 and f≤3, so an integral output from input ≤1 is again ≤1; at a positive site the claim is immediate. In fact every positive site now has both adjacent carries zero.

If a zero x_i immediately follows a positive, then e_i=0 but w_i=1 and the incoming carry is zero, a contradiction. A positive cannot be followed by another positive because every positive needs a negative predecessor. It must therefore be followed by a negative, which in turn is followed by its paired positive. That would force the whole cyclic sequence to alternate, impossible at odd m. Hence no defects exist.

## The leave is one cycle, not a union of cycles

Now each distance occurs exactly once in the leave. An oriented cycle on any proper subset of the distances would have signed sum of distinct powers of two of magnitude <N, and the highest power is greater than the sum of all smaller powers, so that sum is nonzero. It cannot close modulo N. Since the even-degree nonempty leave decomposes into cycles, it therefore consists of one cycle using all m distances. Its signed edges must in fact all point along the same chosen sign convention: N−2s≡0 mod N with 0≤s≤N forces s∈{0,N}. This also recovers the monotone binary-step description of every rainbow leave, though not every order of these steps is asserted to occur in a packing.
