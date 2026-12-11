# The dyadic output module determines the hidden active-slot suffix

[Euler's finite-memory theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796991901512329) says that at precision \(2^k\), the output module depends only on the last \(k\) changed slots. The converse is exact at every odd width \(m\ge5\): **given the final physical slot, all \((m-1)^k\) possible length-\(k\) changed-slot histories give distinct output modules modulo \(2^k\)**. One uniformly sampled vector in that module determines the same history with failure probability at most
\[
 k(m-2)\, 2^{-(a-b_4)},\qquad
 a=\frac{(m-3)(m-2)!!}{6},\quad
 b_4=\frac{(m-3)(m-5)(m-4)!!}{24}.
\]
The bound is useful even with exponentially many possible histories: at widths \(5,7,9\) the exponent \(a-b_4\) is \(1,9,90\), respectively. The probability is over the sampled vector, not over the tape. Stalls are not included; their scalar loss must be removed first as in the [finite-precision decoder](https://github.com/eliottcassidy2000/math/blob/3c1c8949699e7ad842e90f53c90c5ff78e9ad96d/05-knowledge/results/hadamard_odd_clock_local_binary_and_dyadic_decoder_20261211.md).

## Distinguish the incoming directions at the first bit

In the paired-sum lattice \(M_i\), write \(S_j=\operatorname{im}W_{ij}\bmod2\) for a previous active slot \(j\ne i\), and \(K_j=\ker W_{ji}\bmod2\), so \(S_j=K_j^\perp\). The dimension of every \(K_j\) is \(a\). For distinct \(j,\ell\ne i\), the exact intersection is
\[
 \dim(K_j\cap K_\ell)=b_4.
\]
To prove it, use [Kaczynski's four-label orbit decomposition](https://github.com/eliottcassidy2000/math/blob/52c1725354c2b7546ef8fc14d475607786b79351/05-knowledge/results/kaczynski_odd_sliding_clock_mod_two_rank_stabilizes_20261211.md) for \(\{i,j,\ell,*\}\). If all four labels attach externally, the relevant \(M_i\) coordinates are the ordered distinct choices of the two external partners at \(j,\ell\). One kernel consists of functions constant in the first coordinate, the other in the second. The bipartite graph of ordered distinct pairs of four labels is connected, so their intersection is exactly the constant vector. If there is one internal pair, the two one-dimensional kernels have distinct three-site supports intersecting at one coordinate, hence their intersection is zero. If there are two internal pairs, neither kernel contributes. The number of all-external orbits is \(\binom{m-3}{4}(m-8)!!\) for \(m\ge7\), with \((-1)!!=1\); this simplifies to \(b_4\), and is zero at \(m=5\).

Consequently \(S_j\ne S_\ell\), and a uniform element of \(S_j\) lies in \(S_\ell\) with probability exactly \(2^{-(a-b_4)}\): the intersection has dimension \(r-2a+b_4\), while \(S_j\) has dimension \(r-a\). The mod-two direction tests can be read as the local parity checks of the decoder.

## Peel one slot using one precision bit

Let a long tape end at \(i\), observed with precision \(2^k\). Its output module reduced mod two is \(S_j\) for the true last predecessor \(j\), hence the module itself gives \(j\) without ambiguity. Given \(j\), apply the rational inverse \(W_{ij}^{-1}\) to integer representatives of the outputs and reduce modulo \(2^{k-1}\). This is a well-defined map on the output module: \(2W_{ij}^{-1}\) is integral by the one-step Smith law, so changing the representative by \(2^k\) can change the recovered predecessor only by \(2^{k-1}\). And for a valid output it is integral, as the representative differs from an actual overlap output by \(2^k\) times an integer vector. Its image is exactly the prefix output module at precision \(2^{k-1}\), by evaluating at each possible input. Repeat. This proves the distinctness claim and is a deterministic decoder given the module.

For just one output vector, try the \(m-1\) mod-two direction tests. The true predecessor always passes; with probability at least \(1-(m-2)2^{-(a-b_4)}\) no false one passes. Peel the unique surviving predecessor and repeat. For analysis, peeling along the *true* tape gives a uniform vector in the preceding module at each reduced precision, because the peeling map is a linear surjection. Thus the union bound over the true sequence of tests applies without any independence or any assumption on the tape. Exact binary matrix replays give respective intersection dimensions 4, 26, 225 at widths 5, 7 and 9.

This distinguishes two uses of a finite memory cut: earlier slots are unobservable once all \(k\) digits have been spent, but within that horizon the same output module remembers *which physical slot* each step used. The final label is held fixed throughout; no conclusion here tries to recover a global relabeling from an unmarked output.
