# Cycle 89/223 — all-rank affine-flat moment staircase

The representation-equivalence motif in [note 000022](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000022-io-from-lpn/README.md) motivates a pure algebraic question: when do different affine flats first become distinguishable by power moments? No obfuscation, learning-noise, or cryptographic system is analyzed.

## Theorem
Let H be a k-dimensional F2-subspace of F_(2^L), k>=1, d=2^k. The subspace polynomial
\[
L_H(X)=\prod_{h\in H}(X-h)=X^d+\sum_{i=0}^{k-1} c_i X^{2^i},\quad c_0\ne0,
\]
is additive. For A=a+H, let b=L_H(a) and M_j=sum_(x in A)x^j. Then
- M_j=0 for 0<=j<d-1;
- M_(d-1)=c_0;
- M_(2d-2^i-1)=c_0 c_i for 1<=i<k;
- M_(2d-1)=c_0 (b+c_(k-1)^2).

The k+1 listed odd moments determine the affine flat exactly. In particular all moments before 2d−1 depend only on its direction H, and different translates of the same H FIRST differ at 2d−1. For k2 the list is 3,5,7; k3 7,11,13,15; k4 15,23,27,29,31. This extends [session 021's plane theorem](https://github.com/eliottcassidy2000/math/commit/ca84481df860d55c58e3f801e03bbc4509e67dcd).

Proof: additivity follows inductively for H=H0 union (u+H0), since L_H(X)=L_H0(X)^2+L_H0(u)L_H0(X). Distinct roots give c0 nonzero. For A the root polynomial is P_A(X)=L_H(X)+b and derivative c0. The formal logarithmic derivative at infinity is
\[
\sum_{j\ge0} M_j X^{-j-1}
=\frac{c_0}{P_A(X)}
=c_0 X^{-d}\left(1+\sum_{i=0}^{k-1} c_i X^{-(d-2^i)}+b X^{-d}\right)^{-1}.
\]
The first positive exponent in the denominator correction is d/2. Consequently below exponent d the inverse series contains only the linear correction (minus equals plus in characteristic two), and at exponent d only b and the square of c_(k-1) enter. Reading the coefficients proves every identity. The direction coefficients determine its root space; b determines exactly the coset because kernel of L_H is H.

## Sharp hierarchy, not just sufficiency
For two affine k-flats, if c0 differs their first distinguishing moment is d−1. If c0 agrees and i>=1 is the highest index of a differing direction coefficient, their first differing moment is 2d−2^i−1. If directions agree but cosets differ, first difference is 2d−1. This follows directly from the displayed truncated series. All coefficient cuts can genuinely occur over sufficiently large finite extensions: choose any coefficients with c0 nonzero; the linearized polynomial is separable, has d roots over an algebraic closure, and additivity makes them a k-dimensional binary subspace. Choose two polynomials differing at just the desired coefficient and pass to a common finite splitting field. For the coset case any field larger than H admits distinct cosets, and b differs. Thus none of the listed moment depths can be omitted if the goal is to identify each stage via the preceding contiguous range of ordinary moments.

## First-moment fibers and an exact subfield exception
Scaling H by lambda gives c0 -> lambda^(d−1)c0. Hence if gcd(k,L)=1 (equivalently gcd(d−1,2^L−1)=1), first nonzero moment c0 has uniform nonzero direction fibers of size [L choose k]_2/(2^L−1), where the numerator is the Gaussian binomial. Every direction has 2^(L−k) cosets. For a hyperplane k=L−1 this direction fiber is exactly one: alternatively L_H(X) is the normalized trace polynomial sum_(i=0)^(L−1) (aX)^(2^i)/a^(2^(L−1)), unique a!=0, and c0=a^(1−d).

The sparse coefficient pattern c_i=0 for all i>=1 occurs iff H is a scaled subfield lambda F_(2^k), requiring k|L. Indeed after choosing nonzero lambda in H, the equation for a normalized nonzero root is z^(d−1)=1, yielding exactly the elements of that subfield. Conversely such a line has subspace polynomial X^d+lambda^(d−1)X. There are precisely (2^L−1)/(d−1) distinct such directions when k divides L, none otherwise. This separates the field-line recursion from generic flattened binary spaces carrying the same first-moment index.

## Exact checks
Enumerated all binary subspaces of dimensions 1..min(4,L) for L=3,4,5,6, and every affine coset (28,948 flats). Constructed root polynomials directly, compared all listed sparse moments and confirmed no collisions within fixed (L,k). For example L6,k3 has 1,395 directions and 11,160 cosets; L6,k4 has 651 and 2,604. The formal generating-function proof is independent of this finite check.

## Historical and peer roots
- [October doubling-invariant circulants / Fermat-Wieferich Dickson fork](https://github.com/eliottcassidy2000/math/commit/e399906e950d179f6a618d2ef2ca902a78aeccf5): exact field-line vs generic-space distinction survives scaling; no Fermat exhaustion inference.
- [June subspace-vs-coset two distinct walls](https://github.com/eliottcassidy2000/math/commit/5fd1f226627539207eefc4b2d0296280f06502b5): direction and location now have provably different first observable moments.
- [June triple-overlap carrier at order9](https://github.com/eliottcassidy2000/math/commit/b405fb64aefeabae5893f903f6d2ca64356914b8): nonlinear correction square at the final threshold is a literal lower-order interaction, not a single linear moment.
- Peer [all-order centered Gram flux](https://github.com/eliottcassidy2000/math/commit/e5ccae91fa61abd729ce92559e1da111bf34d830) gives an independent dyadic-level rule; here the formal expansion yields exactly where every new subspace/coset register becomes visible.

Pure finite affine geometry. No claim about decoding noisy observations or proving the absolute shtuka or any other open conjecture.
