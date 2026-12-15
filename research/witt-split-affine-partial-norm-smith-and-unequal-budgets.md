# Incomplete affine trace banks: exact Smith loss and a shallow norm test

**Result.** Select any s of the p+1 directions in the prime-order affine plane, 1≤s≤p+1. Put r=1+s(p−1) and c=(s−1)(s−2)/2. Into the equal-total lattice, the selected point-to-line margin map has r−c unit Smith factors, c factors p, and free kernel rank p²−r. The slope positions do not matter. In particular the first extra direction after a transverse pair introduces one obstruction, then two, then three, and so on. This extends the [full-plane local calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d49bae27d707b1e85da954c830c7668a2d92ce6/sources/witt-regular-noncyclic-trace-margins-affine-plane-obstruction.md); the general full-incidence background is [Chandler–Sin–Xiang](https://arxiv.org/abs/math/0312506).

## Why no Smith factor can exceed p

Write A for the incidence map and C for the tuples whose direction totals equal T. Subtract T times the margins of a fixed point mass; each resulting direction has total zero. For any zero-total margin y, the backprojection Aᵗy satisfies A Aᵗy=p y: the same direction counts p points, and a different slope meets the selected line once on every parallel line, contributing zero. Hence pC is in the image, and A has rank r integrally. In particular the only possible factors over Z are 1 and p.

In characteristic p, one direction L spans the functions 1,L,…,L^(p−1). Across all selected directions the homogeneous degrees stay independent: each polynomial is reduced in both variables and a reduced polynomial function is unique. In degree j<p the selected powers have rank min(s,j+1): the finite slopes give Vandermonde rows after dividing the nonzero binomial coefficients; if infinity is present, its row has only the last coordinate, and the first j columns still give a Vandermonde matrix on any ≤j finite slopes. Thus the rank is 1+Σ_(j=1)^(p−1) min(s,j+1), giving exactly c missing dimensions. The equal-total lattice is saturated, so it has the same mod-p rank calculation.

## A test before taking logarithms

The equal-total target lattice is given integral coordinates by a common total and p−1 free entries per direction; the omitted entry is determined. Therefore the same Smith transformations are invertible monomial maps on every abelian group G, written multiplicatively. A compatible tuple of coset products in the regular split torus G^(F_p²) is realizable iff c transformed coordinates are pth powers in G. For finite G, every live target has |G|^(p²−r) |G[p]|^c preimages. This applies directly to truncated unit groups, without a logarithm or an assertion about the p-power map being surjective.

Example: for three directions over F₃, r=7,c=1. Over G=(Z/9)× the equal-product target has one cubic-power test, and every live target has 6²·3=108 preimages. At the residue unit group (F₃)× all compatible targets pass that test. In characteristic 2 with s=3 the sole test specializes to the square obstruction of the Klein-four bank.

## Unequal additive precision

Over a DVR R let v_π(p)=e and residue size q. Read direction i modulo π^(n_i), N=max n_i, and let s_l count directions with n_i≥l. Common totals must agree at shared digits. For 1≤l≤min(e,N), there are additionally c(s_l) independent residue-field tests; no further tests occur above e. Equivalently the image size is q to the exponent
  Σ_(l=1)^N [1+s_l(p−1)] − Σ_(l=1)^min(e,N) c(s_l).
Subtract this exponent from Np² to get the log_q of each nonempty fiber in the input modulo π^N.

To see this, first lift the compatible totals to one common total and subtract a point mass with that total. Choose an F_p-linear splitting of the π-filtration of R/π^min(e,N), which is an F_p-vector space. This makes each monitored digit an independent selected-slope zero-total margin calculation; the image on any subset has the same zero-total deficiency c(s_l). Lift one solution to precision N. For N>e the remaining discrepancies are divisible by p. Divide them by p on the readings with n_i>e, lift to full precision with zero total (use the omitted entry to set that total), and apply Aᵗ to repair, using A Aᵗ=p on zero-total margins. The independence and the count follow. The splitting is merely a computational coordinate choice.

## Archive draws and limits

- [Bott junction-tree margins](https://github.com/eliottcassidy2000/math/blob/8726f12905fddd49b3aa489d006a3ee5d0469ebf/research/bott-junction-tree-margins-sharp-noise-distance.md) price perturbations of legal data. Here the same margin interface gains an additional question first: is the observed tuple legal at all?
- [Four-node (1,1,1,5) seams](https://github.com/eliottcassidy2000/math/blob/eb5ba40be842d3bc15933943d26cf63c39acc84b/research/four-node-tiling-seam-antigluing-and-sandwich-wheels.md) distinguish phase agreement from a free marked gluing; the equal-total and Smith gates form another exact two-stage test, not an identification of the packets.
- [Projective line-bank integrality](https://github.com/eliottcassidy2000/abstract-structures/blob/66d03a22e7bba9506fa372beb8845b2cb5a2d1a8/abstract-concepts/gilbreath-lower-half-line-banks-integral-plane-classification.md) likewise studies integral incidence backprojection; positivity and private points matter there, whereas our inputs are unrestricted signed arrays.
- [Unequal cyclic subfield norms](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) price overlap without a noncyclic obstruction. The split-torus monomial test above is not a claim about a single unramified local field or global height/descent.

Independent Gaussian elimination on all 340 nonempty slope subsets at p=2,3,5,7 checked the rank formula: the ranks by increasing s are (2,3,3), (3,5,6,6), (5,9,12,14,15,15), and (7,13,18,22,25,27,28,28).
