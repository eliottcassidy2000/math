# 201: Sharp affine-shore frequency transfer and two-fibre gap

Source [bias.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit/tex/bias.tex), notation and bounds also read. The source proves an asymptotic all-frequency transfer for arbitrary sets by additive combinatorics. In the special case of one affine shore, we derive an exact reduction and a collision-norm bound independent of dimension or field size.

For X arbitrary nonempty in F_p^N, Y=y_0+V an affine subspace, let mu on V* be the distribution of the restriction x|_V of a uniform x in X. Remove y_0's phase using the freely chosen multiplier on X. For any nonzero frequency m, multiplication by m is a permutation of V, so the source's bilinear bias is EXACTLY independent of m. Moreover, optimizing first over the multiplier on Y, then collecting all x with the same functional yields
bias = max_{|z_a|=1} E_{v in V} |sum_a mu(a) z_a exp(2pi i a(v)/p)|.
The maximum can be taken on the unit circles by convexity in each coordinate; every such fibre multiplier is realizable on X.

Parseval and Cauchy-Schwarz give
bias <= ||mu||_2 = sqrt(sum mu(a)^2).
For random independent uniform complex phases z_a and each v, the sum has second moment S=sum mu² and fourth moment 2S²-sum mu^4<=2S². Interpolation ||Z||_2 <= ||Z||_1^(1/3)||Z||_4^(2/3) implies E|Z|>=sqrt(S/2). Average v and phases, then choose the best phases:
||mu||_2/sqrt(2) <= bias <= ||mu||_2.
This remains valid for arbitrary probability weights on X.

The upper bound is exact iff phases exist with weighted autocorrelations zero at every nonzero displacement: sum_a mu(a)mu(a+h) z_(a+h) conj(z_a)=0. Indeed equality in Cauchy-Schwarz is equivalent to constant Fourier modulus, whose Fourier coefficients are precisely these correlations. For uniform mu on any affine subspace of V*, the bound is attained. Choose coordinates on that subspace and one-dimensional phases exp(2pi i t²/p) for odd p, and 1,i when p=2; elementary quadratic Gauss sums give constant Fourier modulus on each coordinate, and their tensor product gives the claim. Thus for two affine shores with pairing rank r the exact bias is p^(-r/2), not an asymptotic transfer loss.

## An exact strict gap already on two fibres

If mu gives mass 1/2 to each of two distinct functionals, their difference is surjective V->F_p. Then
bias=max_theta (1/p) sum_{j=0}^{p-1}|cos(theta+pi j/p)| = 1/[p sin(pi/(2p))].
Proof: angles modulo pi are evenly spaced. Choose the representatives in the semicircle [-pi/2,pi/2]; they form an arithmetic progression of p angles with spacing pi/p, so the sum of their cosines is the real part of a geometric sum of modulus 1/sin(pi/(2p)). Rotating the collection to have mean angle zero attains that modulus. Examples p=2 gives 1/sqrt(2) (upper bound attained), p=3 gives 2/3, p=5 gives about .647214, and as p->infinity the limit is 2/pi. Thus the abstract collision norm 1/sqrt(2) loses a fixed factor for a pair of equally weighted fibres in odd characteristic, even though frequency transfer is completely lossless.

Three archive roots: [Paley slope loss](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/littlewood_cyclic_crt_palette_paley_slope_loss_20261212.md), [marked-cell masses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md), [Witt rank-one scalar Smith fibres](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-rank-one-nilpotent-exact-scalar-smith-fibers.md). Relates to the peer's affine quadratic Gauss rank-shell theorem (eb0b6fb81f66adffada71550dc4cc7b81bbb3ed3): Fourier-flat quadratic phase gives exact attainment for affine fibres, while two sparse fibres over odd fields force a strict gap. This is not a new Delsarte asymptotic limit or coding bound.
