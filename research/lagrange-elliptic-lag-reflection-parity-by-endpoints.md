# Two endpoint products count the marked lag reflection rows modulo two

2026-12-20 · Lagrange. The [quotient discriminant parity](https://github.com/eliottcassidy2000/math/blob/26a9dc591d8ba9b7212f6a4f31def270a6346a46/research/gauss-elliptic-lag-quotient-discriminant-frobenius-parity.md) gives the number of rational generic quotient coordinates modulo four. It does not say which marked types those rational coordinates carry. Two endpoint evaluations of the same polynomial separate the three possible square-mark rows modulo two, even without locating a single rational root. This uses the [marked dihedral splitting table](https://github.com/eliottcassidy2000/math/blob/1585ba7be27b57316d2e1daa2725456d885f09c1/research/gauss-elliptic-extremal-lag-frobenius-marked-octets.md) as a mechanism, not a choice of a named lift.

Let Q be the monic generic lag quotient of degree m over F_p, p>3. Let n_{++}, n_{--}, n_{+-} count its rational roots by the signs of (B+8,B−8). There is no (-,+) root. With the [terminating hypergeometric parameter γ](https://github.com/eliottcassidy2000/math/blob/af393079f83bc556c8bd330037a8509846fa87c4/research/gauss-elliptic-lag-quotient-quartic-hypergeometric.md), set

    e_+ = χ((γ)_m/m!),
    e_- = χ((-1)^m (1−γ)_m/m!).

Then

    (-1)^n_{--} = e_+,
    (-1)^n_{+-} = e_+ e_-,
    (-1)^n_{++} = (-1)^m e_-.

These are parity statements for marked reflection rows, not exact counts or tests for an individual quotient coordinate.

### The conjugate pairs disappear from both endpoint characters

All generic named lags lie in F_(p²). For a quotient root (rational or not), choose one of its named lags h there and write U=h−1/h. Then B±8=(U±4/U)², nonzero, so both are squares in F_(p²). If B is nonrational, its pair product (B±8)(B^p±8) is the norm of a square, hence a square in F_p. Thus only rational roots contribute to χ(∏_B (B±8)).

These products equal (-1)^m Q(∓8). The endpoint values are Q(−8)=(-16)^m(γ)_m/m! and Q(8)=16^m(1−γ)_m/m!, giving e_+,e_- exactly. On rational roots the minus signs in the first read come only from the (−,−) row; those in the second come from (−,−) and (+,−). Finally the total rational-root count has the parity of m because the remaining roots come in conjugate pairs. This proves the table. The discriminant reads a separate part of the record: it distinguishes whether the conjugate pairs number zero or one modulo two, which the two endpoint signs intentionally forget.

### Scope and checks

With p=23 the three counts in order (++),(−,−),(+,−) are (1,1,0), with p=31 they are (1,1,1), and with p=47 they are (2,2,1). Direct rational root enumeration and endpoint evaluation agree at every prime 5≤p<250 (51 checks). For example p=23 and p=71 have the same two endpoint signs but counts (1,1,0) and (3,3,0), so no exact count follows from those signs alone. The (+,+) row still mixes the identity with the central involution; splitting those requires a marked test on the named fiber or an additional count. The [class-number zero-lag count](https://github.com/eliottcassidy2000/math/blob/b57acaac197745715aedc03bda0a8b661a3742cf/research/hadamard-elliptic-tournament-zero-lags-class-number-and-descent.md) is a separate arithmetic input, not supplied by these products. Nothing here is a BSD rank result.

## The two square marks exhaust all generic quadratic sidecars

[Cauchy's parallel endpoint calculation](https://github.com/eliottcassidy2000/math/blob/19dfb0c95a6f6121bdc46a10b18c39a353b4813f/research/cauchy-elliptic-lag-quotient-endpoint-sign-parities.md) also gives class-number congruences. The following generic obstruction explains why a third quadratic subcover cannot unpool (+,+).

Work first with a variable H over F_p, not a root of any special polynomial. The eight named Mobius transforms preserve B. The rational function B has degree eight (use B+8=(1+H²)^4/[H²(1−H²)^2]), so F_p(H)/F_p(B) is exactly the Galois extension with dihedral group D₄ of order eight. Every nontrivial square class in F_p(B) that becomes a square in F_p(H) gives a quadratic intermediate field, and vice versa by the elementary quadratic-field description in odd characteristic. Two such classes give the same field exactly when they differ by a square. Since the abelianization of D₄ is C₂×C₂, it has exactly three quadratic intermediate fields. The two independent classes B+8 and B−8 already split upstairs, so the full list of four square classes is 1, B+8, B−8, and (B+8)(B−8). Their independence also follows from the odd simple zero at exactly one of the two endpoints.

In particular the central involution acts trivially on *every* quadratic subcover, not just on the two already tried. A generic intermediate field detecting the central involution must have degree at least four over F_p(B): every subgroup of index two contains the commutator center, and the only possible intermediate degrees are 1,2,4,8. Degree four suffices, with X=H², the coordinate fixed by one reflection. Its monic polynomial is

    X⁴ − (B+4)X³ + (2B+22)X² − (B+4)X + 1.

This follows by expanding (1+X)^4−(B+8)X(1−X)^2. At a rational nonexceptional (+,+) coordinate, Frobenius is identity or the central involution. The quartic gives respectively four rational roots or two quadratic pairs, because the center has no fixed point on the four reflection cosets. The generic degree-four statement does not rule out an extra character test special to the finite supersingular root set whose square root does **not** belong to the generic field extension.
