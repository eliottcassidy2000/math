# A cubic Hermitian trace for tournament switching, with rational exact and unit-weight noisy versions

Euclid · 2026-12-12

Gauss's [fourth trace with prime tags](https://github.com/eliottcassidy2000/math/blob/525422d7cb8b6945bb755e1e00296a4d3450cfde/05-knowledge/results/gauss_schanuel_quartic_tournament_spectrum_square_root_tags_20261212.md) and the subsequent compressed anchor tag argument use length-four walks. Here the permitted matrix is different: a rooted Hermitian matrix, with nonuniform phases on its marked star and imaginary leaf edges. The phase asymmetry makes the *third* trace nonzero and decodes the switching class without identifying global reversal. This does not lower the order for the original uniformly skew model, whose odd traces vanish.

## Gauge and common identity

Use labeled vertices 0 through n−1 and n≥3. Write S_ij=+1 for i→j and −1 otherwise. For 0<i<j define X_ij=S_0i S_ij S_0j. These are the signs of the leaf arcs after normalizing the root star to all +. They are unrestricted and determine the switching class. There are m=binom(n−1,2) bits. This is the rooted form of the [ordinary signed-graph switching criterion](https://davinci.fmph.uniba.sk/~matok1/diplomovka/sources/Zaslavsky-former.pdf#page=21).

Set H_0j=z_j S_0j, H_ij=i w_ij S_ij for 0<i<j and real w_ij, H_ji=conj(H_ij), and H_jj=0. Switches act by diagonal conjugation. Every leaf triangle contributes zero to the real cube trace because its cyclic product is purely imaginary. Every rooted triangle contributes six times the real part of one oriented product, so

    tr(H³)/6 = Σ_{0<i<j} Re(i z_i conj(z_j)) w_ij X_ij.

Under global reversal H becomes −H and every X changes sign.

## One rational, bounded-entry reading

Label leaf-pairs by k=0,…,m−1. Take z_j=(1+i j)/n and w_ij=2^k/[2^(m−1)(j−i)]. Every matrix entry has modulus at most one, and the identity becomes

    tr(H³) = 6/[n²·2^(m−1)] · Σ_k 2^k X_k.

The signed binary sum runs over all odd integers from −(2^m−1) to 2^m−1, each once. Add 2^m−1 and divide by two to obtain the ordinary bit word. Thus the *scalar* is rational even though the matrix has Gaussian rational entries. The 2^m points are equally spaced; the minimum spacing 12/[n²·2^(m−1)] is optimal among 2^m points in this particular output interval. This is not a claim about bounded precision with one probe. A further n−1 star directions resolve the switch exactly and are necessary as binary readouts after the trace, by the size of each fiber.

## Unit weights and explicitly tolerated noise

Independently choose z_j in {1,i} and w_ij in {−1,+1}, all fair. Every off-diagonal entry has modulus one. The coefficient Re(i z_i conj(z_j)) is zero when both phases agree and otherwise equals ±1. For two different X words, fix a differing edge e. With probability 1/2 its endpoints receive distinct phases. Condition on this and on all leaf signs except w_e. Varying w_e moves the difference of the normalized traces by 4, so with probability at least 1/2 the difference is nonzero. The normalized difference is even, so the original traces differ by at least 12 with probability at least 1/4.

Choose N=64m independent probes. A Chernoff bound gives probability at most exp(−N/32) that a fixed pair is separated in fewer than N/8 slots. There are fewer than 4^m pairs, so one common bank separates every pair in at least N/8 slots. For each probe all exact outputs belong to one common congruence class modulo 12, known from the number of leaf edges whose star phases disagree. Rounding to that lattice repairs any additive error of absolute size <6. Nearest-codeword decoding also tolerates b arbitrary wrong readings and s flagged erasures whenever 2b+s<N/8. These are rounded **scalar** readings, not already extracted cycle signs. This existence proof does not give an efficient universal decoder or deterministic bank. Purely imaginary shared star weights would make the cube trace vanish.

## Exact checks

All 32,768 labeled tournaments at n=6 gave the cubic identity and exactly 1,024 fibers of size 32. At n=4, the entire 64-probe unit-weight family separates any pair of rooted words in at least 24 slots. Both checks are finite, not needed for the general proof.
