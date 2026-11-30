# The level-11 eta coefficients inside one signed metagraph bundle

2026-11-30. **PROVED (using the cited newform identity and Hecke recurrence):** a logarithmic-size literal parallel bundle with disjoint marked packets realizing every prescribed coefficient prefix, with the sign given by path-permutation parity. **FINITE-EXACT:** the balanced pointed seed and an explicit one-bundle realization through index 11. These are marked signed counts, not the unsigned metagraph bundle polynomial or ordinary tournament Hamilton counts.

## 1. Recovered arithmetic, and what needs to be added

The series is
\[
 f(q)=\eta(\tau)^2\eta(11\tau)^2
 =q\prod_{j\ge1}(1-q^j)^2(1-q^{11j})^2=\sum_{n\ge1}a_nq^n.
\]
It is the normalized weight-two level-11 newform, attached to isogeny class 11.a; see [Elkies's conductor-11 notes](https://people.math.harvard.edu/~elkies/nature.html#11) and [the level-11 coefficient table](https://www.lmfdb.org/EllipticCurve/Q/11/a/3). The index-8 coefficient is 0, not a missing datum. The old [eta lossless coordinates](../eta11_lossless_coordinates_20261005.md) distinguish the factor table \(b_j=2+2[11\mid j]\) from the signed coefficients. The [prime-ary signed controller](../prime_ary_controller_eta_20261005.md) already gave a signed monomer/dimer realization of the **dyadic** coefficients; we use its principle, not a claim of a new local recurrence. The [level-11 torsion flags](../schoenfeld_level11_torsion_flags_20261129/README.md) show why this common newform does not itself identify a marked isogeny-fibre object.

For good primes the Hecke recurrence is
\[
 a_{p^r}=a_p a_{p^{r-1}}-p a_{p^{r-2}}\quad(r\ge2),
 \qquad a_1=1.
\]
At 11 the local factor is \(1-T\), so \(a_{11^r}=1\). Coefficients multiply over coprime indices. For example \(a_2=-2,\ a_4=2,\ a_8=0\). The remaining construction problem is to carry the signed histories as **real path tilings with the same pair of endpoint classes**, rather than as abstract tiles that change the underlying tournament.

## 2. The physical seed has six balanced choices

Use the same seven-site strong source as in the [parallel bundle theorem](../metagraph_parallel_bundles_dyadic_nodes_20261130/README.md), with rows \((26,28,41,112,100,67,7)\), but a different pointed mate. The following six distinct ordinary path presentations give a single common pointed path-reversed mate, with the ordered first and last path vertices retained:

| Path | Permutation sign in the given labels |
|---|---:|
| \(5,6,0,1,3,4,2\) | \(+\) |
| \(5,0,4,6,1,2,3\) | \(-\) |
| \(6,2,0,3,5,1,4\) | \(-\) |
| \(6,0,1,2,3,4,5\) | \(+\) |
| \(6,1,4,2,5,0,3\) | \(-\) |
| \(2,5,6,0,1,3,4\) | \(+\) |

The pointed maps and the separation into six automorphism orbits are checked by an exact permutation test. Sign is a real orientation of a Hamiltonian word, not an externally assigned numerical weight: an automorphism group of odd order acts by even permutations, so the sign of a presentation is well defined relative to a fixed labelled reference path. The displayed positive first path is our reference.

Prepend one singleton source to an ordered join of \(M\ge1\) copies of the seed. The source is non-self-converse; all its incidences are black. Choosing a path on each copy from the six-element table yields \(6^M\) distinct path presentations, with the same partner in the merged metagraph by pointed gluing. Every resulting line runs between distinct nodes because the mate is strong (the nonpath endpoint arc closes the path). Work with one representative from each **reflection pair of black lines**, namely the line with the distinguished ordinary source class. The opposite ordinary source class supplies its reflected twin, not another signed term. Label the blocks consecutively so the sign of a full path is the product of its block signs. Normalizing against the path with the first choice on every block makes the signing independent of a common relabelling of the source.

## 3. Encode the Hecke recurrence without leaving the bundle

Give a good prime \(p\) a superletter size \(b(p)\), the smallest positive \(b\) with \(6^b/2\ge\max(p,|a_p|)\). Among words of length \(b\) in the six symbols there are \(6^b/2\) of each sign. For \(p\ne11\), the elementary bound \(|a_p|\le p\) follows from counting the solutions of the elliptic model in \(y\) at each \(x\): at most two affine points per \(x\), plus infinity. Thus \(b(p)=\lceil\log_6(2p)\rceil\) suffices, including \(p=2\).

Take the sign \(s\) of \(a_p\) (choose \(s=+\) when it is zero).
* A monomer is one of \(|a_p|\) distinct superletters of sign \(s\).
* A dimer is one of \(p\) distinct superletters of sign \(-s\), followed by one fixed superletter of sign \(s\). It has sign \(-1\).

The monomer and dimer starters have opposite signs, so this is an **unambiguous** parser. No two legal histories use the same path-presentation tuple. Tile a segment of \(r\) superletter positions and classify by the first piece. Its signed count obeys exactly \(S_r=a_p S_{r-1}-pS_{r-2}\) with \(S_0=1,S_1=a_p\). For 11 use one positive monomer and no dimers, of size one physical block. For \(n=\prod p^r\) concatenate the prime-power segments in increasing prime order. The sign and the exact counts multiply across segments, by independent choices of actual paths. The coefficient attached to label \(n\) is therefore \(a_n\).

In fact the two positive counts can be recovered in addition to their difference. Let \(U_{p,0}=1,\ U_{p,1}=|a_p|\), and \(U_{p,r}=|a_p|U_{p,r-1}+pU_{p,r-2}\) at good \(p\), with \(U_{11,r}=1\). If \(U_n=\prod U_{p,r}\), then the marked packet has \((U_n+a_n)/2\) positively signed pairs and \((U_n-a_n)/2\) negatively signed pairs. At \(n=8=2^3\), the eight all-monomer histories are negative, and the eight paths carrying one monomer and one dimer are positive. There are **sixteen literal black pairs, eight of each sign**, not an empty bundle.

### A single endpoint pair for a whole prefix

Fix \(N\ge2\), and let \(D=\max_{1\le n\le N}\sum_{p^r\parallel n}r b(p)\). Use \(d=\lceil\log_3 N\rceil\) leading physical copies as a fixed-width ternary tag for \(n-1\), using only the three positive symbols. Follow it by the arithmetic segment word and pad with the positive reference symbol to total length \(M=d+D\). The tags are sign-neutral and ensure the packets are pairwise disjoint, even when their internal grammar lengths differ. Everything lands at the **same** pair of merged endpoints on \(7M+1=O(\log N)\) vertices. Consequently the exact truncated modular series is the graded sum
\[
 \sum_{\text{marked pairs }P}\operatorname{sgn}(P)q^{\mathrm{tag}(P)}
 =\sum_{n=1}^N a_n q^n,
\]
where \(\mathrm{tag}(P)\) means the decoded input index \(n\). For \(N=11\), the replay constructs one 43-vertex endpoint pair and verifies all 38 marked reflection-pairs, including the sixteen at tag 8. This is independent of unlabeled target rank or the choice of name for a partner. The primitive modular inputs are the \(a_p\)'s, not the composite coefficient list: every composite case is generated by the parser and the physical block product.

## 4. A boundary the signing cannot hide

This is not a claim that the **unfiltered** metagraph carries the level-11 form. The six local choices are balanced, so accepting every word from these choices gives zero signed sum for any positive \(M\); the Hecke data enter through a restrictive marked language. Also the physical operation only makes the signs multiplicative for separated histories. By itself it does not create the local subtraction or a modular curve.

The mirrored blue growth construction behaves differently. Pairing one block with its reflected converse reverses the ordered path on that mirrored block, imposing only the fixed permutation-parity factor \((-1)^{s(s-1)/2}\) at block size \(s\). The two mirrored signs multiply to this constant, independent of the chosen path, once both block labels are transported consistently. So pairing the whole word with its mirror would erase the free sign changes used here. The non-self-converse source and one retained black reflection sheet are essential to this particular signed construction. The comparison separates signed cancellation from color doubling rather than identifying them.

Run python3 replay.py and python3 -O replay.py. The check compares the Hecke coefficients to the eta product through 200 using finite field counts on \(y^2+y=x^3-x^2-10x-20\); it replays the local port maps, actual finite marked words, their signs and the common endpoint for the prefix through 11.
