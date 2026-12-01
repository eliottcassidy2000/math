# 15–112–113 as a one-coordinate inverse for the Moore cap code

**2026-12-01.** Follows the [15–112–113 archive](../moore113_farey_elliptic_archive_20261201/README.md), [marked E8 split](../triple_15_112_113_20261201/ROOTS.md), and [zero-or-two cap theorem](../moore57_aliquot_caps_zero_or_two_20261201/README.md). The new result uses \(112\) as a support, \(113\) as a one-coordinate augmentation, and \(15\) as an upper bound on the nonzero kernel words hidden in a cap-derived support. Everything about degree 57 is conditional on the Moore graph; no full extension or nonexistence claim is made.

## 1. The right triangle comes directly from the Moore discriminant

For a diameter-two Moore graph of degree \(d\), the nonconstant adjacency eigenvalues satisfy \(t^2+t-(d-1)=0\). The spectral separation is \(\Delta=\sqrt{4d-3}\). Two nonadjacent vertices have one common neighbor, so their two open neighborhoods have XOR of size \(2d-2\) and union of size \(2d-1\). These quantities satisfy
\[
 (2d-1)^2-(2d-2)^2=4d-3=\Delta^2 .
\]
Thus the primitive triangles for degrees \(3,7,57\) are precisely \((3,4,5),(5,12,13),(15,112,113)\) in this chart. Degree two gives the same identity with an irrational short leg. This is a contact-size identity, distinct from the earlier Farey story, where \(7/15,8/15\) are actual spectral masses and \(8,7\) are the Euclid parameters.

For completeness, this recovers the arithmetic in the classical [Hoffman–Singleton degree calculation](https://doi.org/10.1147/rd.45.0497). If the roots are irrational their multiplicities are equal; the trace gives \(d=d^2/2\), hence \(d=2\). Otherwise the trace and odd integral \(\Delta\) give \(\Delta\mid d(d-2)\). Substituting \(4d=\Delta^2+3\) shows \(\Delta\mid15\), since \(16d(d-2)=(\Delta^2+3)(\Delta^2-5)\). This classical restriction is not a new proof that the admissible \(d=57\) exists or fails to exist.

## 2. A one-coordinate rank test for every weight-112 word

Use binary codes \(\mathcal D=\operatorname{im}A\), \(\mathcal C=\ker A\). Their [proved shell facts](../moore57_branch_rank_and_binary_code_20261201/README.md) are: no nonzero \(\mathcal C\)-word has weight below 58; the only \(\mathcal D\)-words of weight 57 are the distinct open neighborhoods; nonzero \(\mathcal D\)-words have weight at least 57, and even ones at least 58. Let \(y\in\mathcal D\) have weight 112 and write \(Y\) for its support. Let \(\mathcal D\downarrow S\) denote the subcode **supported** in \(S\), without ignoring any parity check outside \(S\).

1. \(\mathcal D\downarrow Y=\langle y\rangle\). Otherwise the nonzero complementary words \(w,w+y\) both have weight at least 57, while their weights sum to 112.
2. For a site \(z\notin Y\), the shortening to \(Y\cup\{z\}\) gains a dimension iff \(y\) is a pair of neighborhoods with common midpoint \(z\). In fact a new word \(w\) must contain \(z\); so does \(w+y\). Their weights sum to \(112+2=114\). They cannot both be even, so they must both have weight 57 and hence must be neighborhoods. The other direction uses those two words directly. The dimension then goes from one to **two**, with nonzero weights \(57,57,112\).
3. At most one augmentation works. If two pairs of neighborhoods yield the same \(y\), the symmetric difference of their centers is a kernel word of weight at most four. It has to be zero, so the pairs, and then their unique midpoint, are identical.

Concretely, put \(P_-=I+A+J\) modulo 2, the projector with kernel \(\mathcal D\). The columns indexed by \(Y\) have rank 111. There is a successful augmentation precisely when an external column \(P_-e_z\) lies in their span; one elimination then tests every possible \(z\). Back-substitution retrieves an actual weight-57 word and its complementary neighborhood. For a 56-center cap, \(Y\) is its private-neighbor set, and a successful \(z\) is exactly the common residual neighbor of the two forced new centers, hence remote from the cap. It suffices to scan the 1,542 remote sites. Unlike the overlap count at one vertex this tests for the **marker of the pair**, and tests its information content even on a larger partially specified puncture whenever the relevant columns are available.

On the dual side, \(\mathcal C\) can realize every even assignment on the 112 sites of \(Y\): the only parity check supported there is \(y\). When augmentation succeeds, the extra site's bit is determined by the parity of the 56 bits of either neighbor half, since a kernel word has zero inner product with that neighborhood. If augmentation fails, the bit at \(z\) is freely writable over each assignment on \(Y\). This is an exact erasure dichotomy, not an analogy with the earlier [49-branch erasure inverse](../moore57_exact_branch_erasure_20261201/README.md).

## 3. A second test: at most 15 nonzero hidden kernel words

Now assume \(Y\) is the private set of a 56-cap \(U\). Each cap center has two private vertices. For a \(\mathcal C\)-word supported on \(Y\), the parity check at each cap center forces the bits on its private pair to agree. Compress to one bit per pair. A resulting nonzero word has length 56 and weight at least 29, because its expanded kernel word has weight at least 58.

If there are \(M\) compressed words, their unordered pairs have total distance at least \(29M(M-1)/2\). At each coordinate the two bit classes contribute at most \(M^2/4\), so \(29M(M-1)/2\le56M^2/4\), giving \(M\le29\). Linearity forces \(M\le16\), hence at most **15** nonzero words. This bound cannot be improved using only length, minimum distance and linearity: take four copies of every nonzero column in \(\mathbb F_2^4\), then delete three columns forming the nonzero part of a two-dimensional subspace and one more column outside it. The resulting length-56 rank-four code has minimum weight 29; a linear functional was initially 1 on 32 columns and loses at most three.

This is a numerical bridge to the archive's 15 nonzero elements of the marked zero-syndrome E8 half-root class, which also come from four binary coordinates. It does **not** identify a Moore subcode with the extended Hamming code, nor assert that the cap bound 15 is attained in degree 57.

In fact an **extendible** cap has no nonzero hidden kernel word. If \(Y=N(x)\triangle N(y)\), let \(z\) be the unique midpoint of \(x,y\). The two parts \(N(x)-z\) and \(N(y)-z\) are independent. Each vertex of the first part has exactly one neighbor in the second, the unique midpoint to \(y\), and symmetrically. So \(G[Y]\) is a perfect matching. For a word supported on \(Y\), the kernel equation on \(Y\) then reads the bit on each matched partner and forces all bits to zero. Consequently **any nonzero binary kernel word supported on the private sites is a certificate of a leafless 56-cap**. Its nonexistence alone does not certify extension; the exact affirmative test is still the extra-column lookup. For actual caps with full adjacency the kernel test can be run on just 56 columns by using the pair sums \(A(e_{a_i}+e_{b_i})\).

## 4. Controls

Run `node replay.js` for all 21,000 six-center caps in the [Hoffman–Singleton comparison graph](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77). For each one, the 12 private sites have a shortening of dimension one in the adjacency image and dimension zero in the kernel. Exactly one of the other 38 coordinates increases the image shortening dimension, and it is the common neighbor of the two genuine added centers. Every private-site graph in this census is a perfect matching. The replay also checks the exact four-bit distance-only extremizer from §3.

For degree 57, this reduces the rigidity question to a precise local distinction: for every cap-derived weight-112 support, must it admit a unique one-coordinate completion, or can it have none? A nonzero hidden kernel word would settle the distinction negatively for that cap. Neither outcome is forced by the current necessary conditions.
