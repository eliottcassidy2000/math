# 000063 — Exact spectral transfer for the minimum binary visible Moore boundary

Source encounter: [pinned 000063](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000063-lpn-lwe-reduction-toolkit), opening scope only. Independent spectral graph identity, no cryptographic reductions.

Continue [000062](https://github.com/eliottcassidy2000/math/commit/9c2e9da2db8203882994e9a49751e4f4313d76c2). In minimum binary visible independent set equality S, size d+1, B=paired sites size d(d+1)/2, U=untouched size n_U=d(d−3)/2, both induced graphs G=G_B and H=G_U degree b=(d−1)/2. Put d=s²+s+1, with s=2 or7. Q is S×B pair incidence and R B×U. Exact equations from that session:
QG=J−Q, QR=J; G R+R H=−R+J;
RᵗR=(d−1)I−H−H²+J;
G²+G+RRᵗ=(d−1)I+J−QᵗQ.

**Theorem.** Let M=[n_U+(s+1)d]/(2s+1). Then exact characteristic polynomials satisfy
chi_G(x) = (x−b)(x+1)^d (x−s)^M (x+s+1)^(d−M) det((x+1)I+H)/(x+b+1).
Negative exponents denote cancellations in this exact polynomial identity. At d57 M=133>d57. Hence H MUST have eigenvalue +7 with multiplicity at least **76**. This is a new named-spectrum restriction on the 1539-site 28-regular connected untouched graph.

Proof. The rank-(d+1) space im Qᵗ carries eigenvalues b once and −1 with multiplicity d, by QG=J−Q, and QQᵗ=(d−1)I+J. On its orthogonal complement W_B, the centered map R takes centered U into W_B. For H eigenvalue θ other than b, the squared norm multiplier of R is d−1−θ−θ², hence every eigenvalue lies in [−s−1,s]. If θ not an endpoint, R embeds its eigenspace isomorphically (on image) with G eigenvalue −1−θ, while endpoint eigenspaces lie in ker R. Denote H endpoint multiplicities h_+,h_- and G on W_B∩ker Rᵗ endpoint multiplicities g_+,g_- (the latter are the only roots of G²+G−(d−1)I=0 on this complement). Since dim W_B−dim U_centered=d,
g_++g_-=d+h_++h_-.
Taking trace of G, using trace H=0, gives
(2s+1)(g_+−h_-)=n_U+(s+1)d.
Hence g_+−h_-=M and g_-−h_+=d−M. Replace the omitted H endpoint factors and simplify to the characteristic identity. At d57, g_-≥0 forces h_+≥76, explicitly.

At d7, n_U=14 and M=7: every known equality residual H is Heawood by the direct 750-case census. Its spectrum 3,-3, ±sqrt2 (each mult6) gives G spectrum 3 once, −1 mult7, 2 mult8, −1±sqrt2 each mult6. This was independently verified by 29 exact integer determinant evaluations for the 28-site pair graph from the explicit 8-set in 000062.

## Fifth moment bound for the hypothetical 1539-site residual
For d57, H has degree28, girth at least5 and centered eigenvalues in [−8,7]. Consider
f(x)=(x+8)(x−7)(x+1)^2 = x^4+3x^3−53x²−111x−56.
Because trace H²=28 n_U, trace H³=0, trace H⁴=28·55 n_U, trace f(H)=0 exactly. Also trace H^5=10 C5(H) (no triangles; length5 closed walks are simple cycles). Thus trace(H f(H))=10 C5(H)+1512 n_U. On centered spectrum f≤0. The polynomial (x−7)f(x) is nonnegative there, while (x+8)f(x) is nonpositive. Their traces give
(28−7)f(28) ≤ 10 C5+1512·1539 ≤ (28+8)f(28),
f(28)=635796. Hence **1,102,475≤C5(H)≤2,056,168**. This lower bound is exact as an integer-rounded spectral inequality, not an attained extremum. It shows any minimum binary equality carrier at degree57 requires a dense pentagon population on its untouched sites, despite no triangles or squares.

Archive/peer roots:
* [Euclid's double Moore positive grid spectral transfer](https://github.com/eliottcassidy2000/math/commit/d52e3f4e7772ba447d30d758042b8d6811ec1506): the present binary even-set pair grid has a different leftover eigenvalue multiplicity correction (133,−76), not the earlier positive double-HS coefficients.
* [Kloosterman polygon ladder and Petersen length-11 signed frame](https://github.com/eliottcassidy2000/math/commit/ec4bc74e154c607c1c30e523731c09993e5d1d03): low-order walk traces must retain the actual girth to turn them into cycle counts.
* [Positive/negative minimum norm duality](https://github.com/eliottcassidy2000/abstract-structures/blob/bca35c374ac0c6ac4df5a543de8c5460bc74b4f7/frontier/moore-eigenvector-dual-minimum-norm-recursion.md): the current minimum BINARY visible boundary is a third geometry; it gives a different spectral transfer, not a substitute for either signed eigenvalue extremum.
This yields specific conditional targets for future Moore57 work, not an existence or nonexistence proof.
