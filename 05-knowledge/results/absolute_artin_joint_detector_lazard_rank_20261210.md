# The exact joint central detector rank in the Lazard range

December 10, 2026. This extends the seminar's [Heisenberg minimal-rank result](fermat_heisenberg_minimal_nonscalar_detector_20261210.md) and [square-zero action result](https://github.com/eliottcassidy2000/math/commit/49f47ebc269b06d3c088e35fd098464528929f5c). The new features are an arbitrary exponent-p class-two source, simultaneous vector-valued readings, and a lower bound against **all** coefficient actions in the explicit Lazard range.

## Statement

Let p be odd, k=F_p, and P be a finite class-two, exponent-p group. Write D=[P,P], E=P/D, and B:E×E→D for its alternating bracket. Prescribe a surjection T:D→W, where W is a nonzero k-vector space. Set

    K = { x in E : T B(x,y)=0 for all y in E },
    r = dim E − dim K,   w = dim W.

A detector consists of a k[P]-module V, an injection j:W→V, and a group extension by V representing a class in H²(P,V). We require that for each nonidentity z∈D and any lift Z of z, the p-th power of Z in the kernel is j(Tz). In this definition “any lift” removes ambiguity; whenever dim V<p it is equivalent to the corresponding cyclic H² readings, since the cyclic norm is zero. A zero reading is required on every line in ker T as well. The construction below has trivial D action and hence satisfies the precise p-power condition even when its dimension exceeds p.

There is always a detector of dimension r+w, with trivial D action. If p>r+w+1, no detector of smaller dimension exists, even if the action is not assumed square-zero and is not assumed trivial on D.

## Upper bound: lift just the active directions by one digit

Use the [Lazard correspondence](https://www.numdam.org/item/?id=ASENS_1954_3_71_2_101_0) for class two; the Lie algebra of P has additive group E⊕D after choosing a splitting, and bracket B. Choose a basis of E adapted to K and of D adapted to ker T. Form a Lie ring by promoting each of the r complementary E basis vectors and each of the w complementary D basis vectors to cyclic additive order p²; keep the other basis vectors at order p.

Declare all lifted D basis vectors central. For each pair of lifted E basis vectors, use B's structure constants lifted to the integers as the bracket in the lifted central coordinates. When either input is in the chosen basis of K, choose the coefficients at the promoted D coordinates to be literally zero; those coefficients already vanish mod p by the definition of K. All brackets with an order-p input are consequently killed by p, so the bracket respects the additive orders. It is alternating, bilinear and satisfies Jacobi because its image is central.

The resulting Lie ring reduces onto the Lie algebra of P, with elementary abelian kernel spanned by p times the promoted coordinates, dimension r+w. The p multiples of the promoted D coordinates give j(W), and p times the lift of z∈D is j(Tz). The class-two BCH law is x+y+[x,y]/2; p-th group powers are exactly p times the Lie element. This also shows explicitly that the action on the kernel is square-zero and D acts trivially. In particular, the readout is compatible with the earlier local inflation test whenever the cyclic scalar generator survives at a marked inertia place.

## Lower bound without any restriction on the coefficient action

Assume there is a detector of dimension d<r+w. The extension is a finite p-group G. It has class at most d+2: the third lower central subgroup is in V, and the action of G on V has a full invariant flag with trivial constituents, so each further commutator lowers that flag by one. Since d+2<p, apply Lazard to G and use its naturality for V and P.

In the resulting Lie ring, use uppercase letters for lifts. We have pV=0, so pX depends only on the chosen element of the quotient Lie algebra. Also pZ=j(Tz) for z∈D, since powers of one element under BCH are integer multiples. The latter vectors commute with G: [pZ,Y]=p[Z,Y]=0, since [Z,Y] belongs to V. For lifts of elements of E via a fixed linear splitting of the quotient algebra,

    [pX,Y] = p[X,Y] = j(T B(x,y)).

Here [X,Y] differs from a lift of B(x,y) by a vector in V, which p kills. The map E→V/j(W), x↦pX mod j(W), is linear. If x is in its kernel, the displayed bracket vanishes for all y because j(W) is central, so x∈K. Its rank is at least r. Therefore d≥r+w, a contradiction.

## Two quantitative distinctions for a product of Heisenberg groups

For P a product of m Heisenberg factors, E is a direct sum of m two-dimensional spaces and B consists of their separate symplectic pairings. If T is nonzero on exactly s central coordinate axes, then r=2s: testing against y supported on a single axis isolates the corresponding nonzero vector Tz_i, even if the output vectors are linearly dependent. Thus:

* One oblique scalar readout has exact cost 2s+1 if p>2s+2, versus p^s for the seminar's single permutation orbit with center in the stabilizer.
* Simultaneously preserving w independent output dimensions from those s axes costs exactly 2s+w if p>2s+w+1. For the entire marked center the cost is 3m, not m separate detectors for every oblique line.

There is also a difference between one vector-valued extension class and one **reusable coefficient module** for scalar tests. The latter can use rank 2m+1. In fact set V=k⊕E* with action x·(c,a)=(c+a(x),a). For a scalar T, the upper construction has module k⊕im(y↦T B(−,y)), embedded in V with exactly this action; push out its extension along the embedding. Use one such class per T on the same V. The full-support T gives optimality when p>2m+2. Thus a simultaneous vector class and a scalar register with interchangeable classes have distinct minimum budgets.

The result is on the finite arithmetic source. No claim is made about survival after Habiro pullback. Small primes outside the stated lower-bound range can behave differently, as the cubic power term in the seminar's rank-two example already shows.
