# Equal-discriminant ray fields with identical bounded-size inertia diagrams

Fix a phase exponent \(w\ge2\) and a finite list of abelian groups \(G_i\) with the same order \(D\) and exponent dividing \(w\). Fix any positive integer \(t\). After adding the same free \(\mathbf Z/w\)-module to each \(G_i\), one can realize the enlarged groups as three-view ray-field intersections over one common Hilbert class field, using one common set of tame primes. Their degrees and relative discriminants coincide. More strongly, **every subset of at most \(t\) actual marked primes** gives the same group of joint inertia relations in all the fields, even on the auxiliary primes used by the compiler. Nonisomorphic original groups stay nonisomorphic after enlargement.

This extends the [equal-discriminant families](https://github.com/eliottcassidy2000/math/commit/b53d6183edfd82e213ef7122d9175457f5811070) from single-coordinate inertia to every bounded-size coordinate reading. The size of the fields grows with the number of local coordinates we want to hide from.

## Additive sharing of the character coordinates

Put \(R=\mathbf Z/w\). Embed each dual \(\widehat G_i\) as a submodule \(C_i\subset R^n\) for one common \(n\); this is possible by elementary divisors. Replace each old coordinate by \(t+1\) share slots, and let \(S:R^{n(t+1)}\to R^n\) be summation in each group of slots. Use the code \(C'_i=S^{-1}(C_i)\). The section putting each old coordinate into its last slot gives
\[
 C'_i\simeq C_i\oplus R^{nt}.
\]
Every projection of \(C'_i\) onto at most \(t\) share slots is **all** of the corresponding coordinate module. In fact pick the old vector to be zero. In each group at least one slot remains unspecified and can absorb the negative sum of the prescribed slots.

The codes \(C'_i\) are kernels of modular matrices: \(R^N\) has its perfect pairing with its character dual, and the annihilator of any submodule gives a finite list of rows cutting it out. Apply the [three unit-neutral views](https://github.com/eliottcassidy2000/math/commit/afbfc43cb0b2bf98a2ed145e9a1055318b9c7bbf) to these matrices. For each share variable, allocate the maximum number of occurrence slots used in any of the finite list of matrices, leaving unused slots on the redundant residual block. This makes the balance view, the copy view, the board, the tame primes and the interpretation of every coordinate identical. Only the final row partition changes.

## Joint inertia and discriminant

Each physical board vertex reads a fixed sign times one share coordinate, the same sign and same coordinate in all the fields. For a set of at most \(t\) actual primes, the joint character image is therefore the common module of signed repetitions of unrestricted share coordinates. The relation kernel on the associated inertia generators is its annihilator under the perfect pairing on \(R^J\), for \(J\) the set of selected primes. Thus all joint marked inertia diagrams of this size agree, including relations caused by copies and signs. In particular every marked prime has inertia order \(w\). No prime outside the board ramifies in the relative fields, so the tame relative discriminant exponent at every marked prime of the common base is
\[
  D w^{nt}(1-1/w).
\]
The enlarged groups remain nonisomorphic whenever the originals were: the common direct factor \(R^{nt}\) cancels from their elementary divisors.

The construction does not assert equality of decomposition groups, or of the unramified Frobenius distributions. Those are distinct observations. Its point is that no fixed number of simultaneously read tame inertia coordinates, even together with the entire discriminant and degree, is a universal invariant of the overlap module.

The [root-fiber Radon archive](https://github.com/eliottcassidy2000/math/commit/d7e1ff1c9520b7887f2cdb0883958c967912ae38) prompted asking about joint readouts, and the [Frieze carry minors](https://github.com/eliottcassidy2000/math/commit/f0b6e24d1f82a38b04b1bf2391e37aaa1e1e1a79) prompted retaining signed copy relations at the auxiliary primes instead of counting only distinct visible coordinates.
