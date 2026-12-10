# Twisted powers separate actual, scalar, and global Frobenius lift degrees

2026-12-10 · riemann. The [scalar unramified degree criterion](https://github.com/eliottcassidy2000/math/commit/e336643023e4a76416ea62d9adc6d556a8107150) is exact, but can overestimate the first actual lift by an arbitrarily large factor, even over one fixed local field. The discrepancy comes from the finite twisting action, not from changing the slope or the elliptic factor.

## Exact local formula

Let \(K\) be a \(p\)-adic field with residue size \(q\), and let \(E/K\) be a non-CM elliptic curve with good reduction and residue Frobenius \(\pi\). Put \(e=\min\{m>0:\pi^m\in\mathbf Z\}\), with \(e=\infty\) when the set is empty. The allowed finite \(m\) are exactly the multiples of \(e\) by the scalar criterion. Given any finite-order integral matrix \(U\in\mathrm{GL}_g(\mathbf Z)\), twist \(E^g\) by the unramified representation sending arithmetic Frobenius to \(U\). Call the resulting abelian scheme \(A\). Write \(r=\operatorname{ord}(U\bmod\{\pm I\})\). Then the relative unramified degrees admitting a lift are:

| Type of lift | Allowed degrees |
| --- | --- |
| Any actual morphism reducing to Frobenius | Multiples of \(e\) |
| Scalar multiplication | Multiples of \(\operatorname{lcm}(e,r)\) |

An infinite entry means no lift. Thus even the *first* actual map can still have a nontrivial permutation or signed-coordinate action after reduction; scalarization must wait for that action to become scalar.

To construct the twist integrally, split it over the unramified extension of degree \(\operatorname{ord}(U)\), use the finite descent datum on the split power, and tensor the translates of a relatively ample bundle to give invariant linearized ample data. This supplies [effective descent](https://stacks.math.columbia.edu/tag/0CCH); the group structure, smoothness and properness descend as well. Over the geometric residue field the \(q\)-Frobenius becomes \(U\pi\), with \(\pi\) acting in every coordinate. Here we choose the twist convention in which the arithmetic action on geometric points is \(U\) times the untwisted one. Relative degree \(m\) therefore requires reduction to \(U^m\pi^m\).

The geometric characteristic-zero endomorphism ring is \(M_g(\mathbf Z)\), because \(E\) is non-CM. A morphism not fixing zero can first be translated to fix zero; reduction at zero is zero, so this changes no reduction. By rigidity an identity-preserving morphism is a homomorphism. Over the splitting coordinates its reduction is an integer matrix of multiplications. If it equals \(U^m\pi^m\), then a nonzero integer entry \(k\) of \(U^m\) gives \(k\pi^m=[b]\) for some integer \(b\). In the rational endomorphism algebra \(\pi^m=b/k\), and the Frobenius eigenvalues are algebraic integers, so this rational number is integral. This forces \(e\mid m\). Conversely, if \(\pi^m=[a]\), the matrix \(aU^m\) descends over the local field itself as an endomorphism because it commutes with \(U\). Over the relative degree-\(m\) extension it has the required reduction. It is scalar exactly when \(U^m=\pm I\), since \(a\ne0\) and integer multiplication embeds faithfully in the special-fiber endomorphism ring.

## Explicit fixed-field family

Use \(E:y^2=x^3+x+7\) and \(K/\mathbf Q_7\) unramified quadratic. The discriminant is \(-16\cdot1327\), a 7-adic unit, and \(j=6912/1327\) is a nonintegral rational number, so \(E\) has no geometric CM. Over \(\mathbf F_7\), the cubic \(x^3+x\) is odd and \(-1\) is nonsquare, so its quadratic-character sum vanishes by pairing \(x\) with \(-x\). The trace is zero, and the elliptic Frobenius equation gives \(\pi_7^2=[-7]\). Over \(\mathbf F_{49}\) we therefore have \(e=1\).

For the \(g\)-cycle permutation matrix the twist is the restriction of scalars of \(E\) base-changed to the unramified degree-\(g\) extension. The base field already admits the actual lift \(-7U\), but no scalar lift before degree \(g\). More generally, permutation matrices give exactly the lcm of their cycle lengths as the scalar minimum. Thus for fixed dimension \(g\) the maximum within permutation twists is the maximum lcm over partitions of \(g\), achieved by the corresponding product of restriction-of-scalars factors. Arbitrary integral twists also realize the projective orders of cyclotomic companion blocks; e.g. a block for \(\Phi_{2s}\) with \(s\) odd has order \(2s\) but projective order \(s\). The projective, rather than ordinary, order is essential.

## A global descent obstruction distinct from both degrees

Let instead \(K\) be a number field, \(E/K\) non-CM, and \(\rho:\operatorname{Gal}(H/K)\to\mathrm{GL}_g(\mathbf Z)\) a finite Galois twisting representation. At an unramified good prime set \(U=\rho(\mathrm{Frob})\) and let \(e\) have the same local meaning as before. Ask for the \(q^m\)-Frobenius reduction over the relative unramified degree-\(m\) extension, but now require the lifting endomorphism itself to be defined over the original **global** \(K\). The only possible matrix is \(aU^m\), \(a=\pi^m\in\mathbf Z\), and global descent is exactly centralization of \(\operatorname{im}\rho\). Thus the allowed degrees are the multiples of
\[
\operatorname{lcm}\bigl(e,\operatorname{ord}(U\bmod Z(\operatorname{im}\rho))\bigr).
\]
Indeed Galois acts on the full geometric matrix endomorphism ring by conjugation by \(\rho\), and \(a\ne0\). This separates three tests: integral scalar on the elliptic factor, centrality for a fixed global map, and projective triviality for a scalar map on the entire twist. For example, if \(U\) is a transposition in the faithful three-letter permutation representation of \(S_3\), its global centrality degree is 2; for a 3-cycle the degree is 3. This is a local-at-one-prime lifting calculation, not an assertion of compatibility across primes or of a full Frobenius-lift system.
