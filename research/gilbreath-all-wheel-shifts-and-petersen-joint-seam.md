# Which wheel shift is worst, and what does a seam count hide?

## 1. The half-turn is the unique worst wheel offset up to reversal

The [synchronized wheel calculation](https://github.com/eliottcassidy2000/math/blob/41f075432ebe68f041a37f83afdee0bcc19b6250/research/gilbreath-synchronized-wheel-exact-fourier-variance.md) computes the variance at one shift. Here is the whole profile, including an exact stability formula.

Let W be the product of pairwise coprime odd integers h_i>1. On Z/W, take A(j)=1 if j is nonzero modulo every h_i and A(j)=0 otherwise. For every 0≤s<W, let V(s) be the variance over j of the number of marked cells in the s consecutive positions immediately after j. This count, after subtracting its mean, is also the centered cyclic prefix imbalance for the shifted tape A(j−s)−A(j), up to the convention for initial index. For a subset I of the blocks set d_I=∏_(i∈I)h_i, Q_I=W/d_I, c_I=∏_(i∈I)h_i(h_i−2). Then
```
W² V(s) = Σ_I c_I r_I (Q_I−r_I),       r_I=s mod Q_I in [0,Q_I).
```
Every term is maximized simultaneously at s=(W±1)/2. The empty-subset term has exactly those two maximizers, so there are no others. More sharply, let e_I be the distance of r_I to the two central residues (Q_I±1)/2 (for Q_I=1 set e_I=0). The exact variance loss is
```
W² [V((W−1)/2)−V(s)] = Σ_I c_I e_I(e_I+1).
```
This answers the offset-ranking question for *variance*, not for the one-sided maximum cut or transport tariff. With prime blocks this is the unit wheel; for the original synchronized shift it recovers [the previous half-turn answer](https://github.com/eliottcassidy2000/math/blob/41f075432ebe68f041a37f83afdee0bcc19b6250/research/gilbreath-synchronized-wheel-exact-fourier-variance.md), since the maximum is (∏h_i ·∏[2(h_i−1)]−∏(h_i−1)²)/(4W²).

**Proof.** By CRT, each unnormalized Fourier factor of A has value h_i−1 at zero local frequency and −1 otherwise. Its squared modulus is 1+h_i(h_i−2)[h_i divides the global frequency]. Expand the product. A subset I groups frequencies that are multiples of d_I. On the remaining cycle of size Q_I the Fourier multiplier of the s-window has the same nonzero coefficients as an r_I-window: whole cycles disappear. Unnormalized Parseval for the indicator of that interval, deleting its zero-frequency term, is Q_I r_I−r_I². Summing the positive components gives the first formula. The second follows by expanding the distance from a central residue. The reductions of a global half-turn are local half-turns because W/Q_I is odd.

**A repeated-prime control from the archive.** In the September [F=U+S divisor-balance study](https://github.com/eliottcassidy2000/math/blob/99181f1707aff5f8323e21f1cfa86527a3413af1/05-knowledge/results/collatz_mod6_20260917_divisor_balance_family.md), the p²qr profile has seven proper nontrivial squarefree divisors and three extra proper divisors, p², p²q, p²r. The [October folded-cube result](https://github.com/eliottcassidy2000/math/blob/ea44263007b02dc5052521b4346844794bf6e033/01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md) also keeps the repeated direction marked. Here is a separate observer with the same distinction: the ordinary unit tape at p²qr is blind to the second p-digit (period pqr), but requiring only p²∤j at the p-block preserves it, and the formula above still applies to blocks (p²,q,r). At (p,q,r)=(3,5,7), shifts 157 and 262 coincide mod 105 but give W²V=111744 and 80244 on this marked 315-wheel. The exclusion test is a deliberately chosen mark, not a claim about prime gaps or an identification of wheel cuts with divisor-lattice points.

## 2. Joint Petersen seam/marked-piece law

In the [nine-clock tree model](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md), let X count the seam across a fixed Petersen deletion and let D count the degree of one fixed piece **on the deleted side**. Put a=5+(5/2)x and b=2+3x. The exact joint probability generating function is the following polynomial normalized by its value at x=y=1:
```
x⁵ y · a · [ab + (y−1)x(2b+a)/3]³ · [b+(y−1)x]².
```
In particular the two marginals do not decouple. By permutation symmetry among the five deleted pieces, E[D|X]=X/5 and Cov(X,D)=94/225. On X=5 every deleted piece has degree one. On X=6 exactly one of the five has degree two, uniformly. The polynomial handles the remaining cases without independence assumptions between individual pieces.

**Derivation.** Weight all seam edges x, then multiply the six incident to the chosen piece by y. Eliminate the independent five deleted nodes as in the one-variable proof. Their determinant factor gains y; the resulting ten-node Laplacian changes by (y−1)xB, where B is orthogonal projection onto the sum-zero vectors supported on the six neighbors of the chosen piece. The unperturbed reduced Laplacian acts by a on the zero-sum incidence space U of dimension four and by b on its five-dimensional complement V (both in the constants' orthogonal complement). Write H for five-symbol versus ten-pair incidence. There P_U=HᵀH/3 on zero-sum vectors. The six neighbors are the pairs of the remaining four symbols; their incidence obeys H₄H₄ᵀ=2I+J. So BP_U B on im B has eigenvalues 2/3 three times and 0 twice. The compressed inverse has eigenvalues 2/(3a)+1/(3b) three times and 1/b twice. The determinant lemma gives the displayed polynomial after multiplying by x⁵ya⁴b⁵. Setting x=1 or y=1 gives the known marginals.

The common move in the two calculations is to keep a named component before doing the scalar sum or determinant. The wheel has an additive positive decomposition; the tree has a multiplicative spectral decomposition. They are not the same probability model. Exact integer checks: 18,489 shift values on eleven wheels (including three with prime-power blocks); 156 independently evaluated weighted Laplacian cofactors for the joint law. None of this proves a new finite Gilbreath cutoff or the infinite prime-wall claim.
