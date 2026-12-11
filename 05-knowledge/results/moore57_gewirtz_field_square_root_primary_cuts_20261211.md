# A field-by-field square-root cut for Moore-57 switch ledgers

2026-12-11. In the **conditional Moore-57 Gewirtz family-exchange matching-bank model**, the compressed defect operator K must admit a rational square root of 3K, and a compatible square root modulo every odd prime other than 7. This gives an exact test on *whole primary factors* and their Jordan layers rather than on a single determinant value. In particular, the six-high ledger recently rejected by a 3-adic digit-14 computation already fails a small **mod-5** primary-factor check. This is an alternative rejection of that ledger, not of the six-high profile.

## Operator and cuts

Use [Riemann's compression and norm identity](riemann_moore57_gewirtz_ramified_norm_cut_20261211.md). On W=ker(1ᵀ), let P=I−J/56 and

    S=P(B+I)P|_W,     K=3I+P(Z−3aaᵀ/56)P|_W,     S²=3K.

These are rational and integral over Z[1/56], using e_i−e_last as a basis of W. Besides applying this identity over Q, reduce it over F_ℓ for any odd ℓ≠7. The nonzero-primary criterion below uses ℓ≠3 as well so 3 is invertible.

Let f be a nonzero-root irreducible factor of the characteristic polynomial of K over the base field F of characteristic other than 2 or 3. Write d=deg f, and λ for a root in E=F[t]/(f). If 3λ is not a square in E, the f-primary space has dimension divisible by 2d: S commutes with K, preserves that space, and its characteristic polynomial there is a power of the irreducible polynomial proportional to f(x²/3). Irreducibility follows by adjoining √(3λ), which has degree two over E and already generates λ over F by squaring.

There is a stronger test, even in positive characteristic when K is not semisimple:

    dim ker f(K)^j  ≡ 0 (mod 2d),  for every j≥1.

Indeed each kernel is invariant under S, and the same irreducible-polynomial argument applies to the restriction. Equivalently, each Jordan-block size in the f-primary family occurs an even number of times per conjugate eigenvalue. Over Q, K is symmetric and hence semisimple; the single exponent-parity test suffices for existence of *some abstract rational square root* in the centralizer: split-factor spaces can use a scalar root, nonsplit ones can be paired with 2×2 companion blocks over E, and the zero-primary space can use zero. This does not supply the required symmetric adjacency compression. Over F_ℓ, the parity test is inexpensive: 3λ is nonsquare in F_(ℓ^d) iff its field norm to F_ℓ is nonsquare, so one can use f(0) without explicitly constructing the extension.

## The six-high ledger fails at 5

Use the ledger from the norm-cut paper: six unit highs, two low duads per high pair, one clean singleton incident in Z at each high, six low defect dimers formed from the remaining singletons, and two remotes. Let W₀ be the 36×6 incidence matrix of the duads and the clean singletons. Then W₀ᵀW₀=9I+2J. The ten-dimensional space formed from zero-sum high vectors and their images under W₀ lies in the constant-line complement and is untouched by the aaᵀ correction. On each of the five high directions, the unshifted Z has polynomial z²−z−9. Thus K contributes

    f(t)^5,   f(t)=t²−7t+3.

To check that there is no sixth copy, decompose the remaining nonconstant directions. Duad and clean-singleton directions with zero sum in each class and killed by W₀ᵀ give λ=3 (dimension 29); the dimer nonconstant directions give λ=2 or 4 (dimension 11); the remote difference gives λ=3. For the remaining orbit-constant space, use the five classes with sizes n=(6,30,6,12,2): high, duad, clean singleton, dimer endpoint, remote. On these class values put P₀=I−1nᵀ/56, and use

    Z₀ = [[1,10,1,0,0],[2,0,0,0,0],[1,0,0,0,0],
          [0,0,0,1,0],[0,0,0,0,0]].

The matrix P₀(3I+Z₀−18e₀e₀ᵀ/56)P₀ includes a single extra zero for the constant line. Modulo 5 it is
```
2 0 0 3 0
0 3 1 2 4
0 0 0 4 1
4 0 2 3 1
0 0 3 1 1
```
Its characteristic polynomial is t^5+t^4+2t²+t, with remainder **3** on division by f mod 5. So the multiplicity of f mod 5 in the compressed ledger is exactly five. Modulo 5 the discriminant of f is 2, and Norm(3λ)=27≡2, also nonsquare. The primary dimension is therefore required to be divisible by four but equals ten. Over Q the same odd exponent already fails since the rational norm 27 is nonsquare. This uses only the ledger's five class sizes and a 5×5 determinant.

The modular grouping reads the distribution of rational spectral factors rather than just the scalar value of one determinant. It applies independently of the clean-anchor commutator tests or the availability of full low–low adjacency.
