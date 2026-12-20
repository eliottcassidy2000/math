# Shifted hyperbolas recover the full first mixed Witt defect window

[Euler's single hyperbola bit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6974ac214d9eaad19f0e3867a28d4492124dec2a/research/euler-project11-tame-hyperbola-one-bit.md) detects Tr(XY) just above the line-even threshold. Translating the hyperbola turns that bit into a full coefficient register. For q=2^g and invariant binary functions on K², **line parity together with all translated hyperbola parities characterizes degree ≤q−2 without a preliminary degree bound**. In the first band above q, the mixed quotient has an exact size: for q=32 it grows from one bit at degree 32 to **27 bits at degree 39**.

## The two complementary incidence tests

Line-even functions have reduced exponents a,b with a OR b≠q−1, by [the affine-line criterion](https://github.com/eliottcassidy2000/math/blob/a7d5ef287c63b3dfe07d2fb83fecbfe2132f5721/research/project11-tame-line-parity-exact-orbit-syndrome.md). In particular each exponent is ≤q−2. For z≠0 define the centered hyperbola syndrome at (s,t) by

    H(s,t,z)=f(s,t)+Σ_(x∈K×) f(s+x,t+z/x).

Expand a monomial in characteristic two using its set bits. The sum over x selects equal exponents on x and x⁻¹: their difference has absolute value below q−1. The zero exponent contribution cancels the center term. What remains is exactly

    H(s,t,z)=Σ_(a,b) c_(a,b) Σ_(0<j⊆bits(a AND b)) s^(a−j)t^(b−j)z^j.

Each parameter monomial determines (a,b,j) uniquely, so no other monomial masks it. The exponents in s,t are reduced and the degree in z is ≤q−2; vanishing at every nonzero z therefore forces the coefficient polynomial to vanish. Consequently, for a line-even function, all the centered hyperbola tests vanish iff every retained exponent pair has disjoint bits.

For a Frobenius-invariant binary f, an orbit with overlapping bits can be rotated to share the top bit, producing a term of degree at least q. Conversely disjoint bits and OR≠q−1 imply every term has degree ≤q−2. This proves the combined incidence test on the *whole* invariant space. Line and hyperbola tests are genuinely complementary: line-evenness alone misses the diagonal carry, whereas the line test still excludes disjoint pairs with OR=q−1.

## The exact first window

Take an integer C with 0≤C<min(q/2−1,2^ceil(g/2)), and restrict to line-even invariant binary f of degree ≤q+C. An exponent orbit cannot have two shared bit positions: among the two circular distances between them one is at most floor(g/2); rotating the forward endpoint to the highest bit puts the other at distance at most floor(g/2) below it. They contribute degree at least q+2^ceil(g/2). Thus a mixed orbit now has exactly one shared bit. Rotate it to the top and write the representative as

    (q/2+u, q/2+v),   u AND v=0,   u+v≤C.

Conversely every listed representative has degree ≤q+C throughout its orbit. Indeed rotate so that the original position i is the highest. If i was the shared bit the sum is q+u+v. Otherwise the bits up to and including that position can each contribute at most once, and the rotated shared bit exactly twice; together these contributions are at most q (if every earlier bit is present, that is equality). The single bits originally above i and below the shared bit wrap to smaller positions than their original ones, and contribute at most u+v. The OR is not full because C<q/2−1 and rotations preserve full support. Each mixed orbit has exactly one representative with the shared bit at the top and length g, so the quotient modulo degree ≤q−2 has independent binary coordinates ε_(u,v) for the displayed list. Its dimension is

    D(C)=Σ_(n=0)^C 2^popcount(n).

At C=2^h−1 in the window this is 3^h, since each low position can belong to neither side, the first side or the second side. For F32 and C=0,…,7 the dimensions are 1,3,5,9,11,15,19,27.

The hyperbola read has the simple form

    H(s,t,z)=Tr(z^(q/2) P(s,t)),
    P(s,t)=Σ_(u,v) ε_(u,v) s^u t^v.

The only eligible j in each mixed monomial is its single shared bit; the rotated terms give exactly the displayed field trace. Vary z over a Frobenius inverse image of a trace-dual basis to read P at any marked center (s,t), then interpolate to recover the bits. Thus these actual incidence reads span the entire mixed dual register, and a subset of exactly D(C) independent binary reads can be selected by row reduction. Fewer cannot determine an arbitrary D(C)-bit defect. Euler's one-bit test is the case C=0.

This theorem characterizes a finite comparison. It neither constructs a degree-30 F32 retraction nor asserts integral descent.
