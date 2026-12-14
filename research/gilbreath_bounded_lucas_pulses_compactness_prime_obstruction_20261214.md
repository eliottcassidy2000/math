# No bounded bank of shifted Lucas pulses can encode the prime-sign ray

The [retarded Pascal synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) writes a long prefix of odd-prime sign bits as a sum of pulses when the number of right deletions plus odd skipped siblings is small. The fixed-bank certificates give explicit numbers at finite depths. Here is a qualitative obstruction at **every** finite pulse budget. It keeps the arbitrary shifts and allows a fixed number of incorrect prime signs on each prefix.

Write \(c_i=(p_i-1)/2\bmod2\) for odd primes from \(p_0=3\). For every \(K,E\ge0\) there is a finite prefix length \(N(K,E)\) such that its word cannot be matched outside \(E\) sites by the XOR of at most \(K\) translated Lucas pulses, with the shifts and masks arbitrary. The statement also holds for any fixed suffix of the prime ray. In particular, for each fixed collar cap \(r\), every route from its newest \(r+1\) gaps pays a number of odd siblings tending to infinity with depth, uniformly over all turns. More generally the *sum* of the right-deletion budget and the odd-sibling budget must tend to infinity on any family of paths for which the synthesized prefix length tends to infinity. This is not a quantitative bound on a growing collar or a proof of the wall conjecture.

## Closure of the pulse family

At a finite prefix length, a pulse is 1 where a fixed mask \(j\) is a submask of \(m-i\), with the nonnegative integer shift \(m\) large enough for the prefix. To make finite certificates independent of \(m\), enlarge this family. Take the first dyadic \(B\) at least the prefix length, choose a low shift \(s\) and a low mask \(j\) between 0 and \(B-1\), and set
\[
 h(i)=\mathbf1_{j\subseteq(s-i\bmod B)}\,\gamma(i),
 \qquad
 \gamma(i)=
 \begin{cases}
 \gamma_0,& i\le s,\\
 \gamma_1,& i>s,
 \end{cases}
\]
with arbitrary gate bits \(\gamma_0,\gamma_1\). This contains every original pulse, since the high part of \(m-i\) has only those two possibilities. Thus one can test a finite prefix against at most \(4B^2\) candidate words, with no guessed bound on the original shift.

Suppose arbitrarily long prefixes admit at most \(K\) such enlarged pulses and at most \(E\) edited sites. Pad with zero pulses and extract a simultaneous subsequence on which every pulse word and the edit word converge pointwise, and all masks and shifts converge bitwise in \(\mathbf Z_2\). This uses only finitely many sequences of binary coordinates and compactness. The edit word's limit has finite support of size at most \(E\). For each pulse there are two cases.

* **Its limiting mask has infinitely many ones.** For any \(A\) select \(A\) of those named bits. Every position of the limiting pulse's support must satisfy the corresponding \(A\) constraints on the low bits of the limiting shift minus its index. The fraction of residues that do so is \(2^{-A}\) at the appropriate fixed dyadic modulus. Its upper natural density is at most \(2^{-A}\) for all \(A\), hence zero.
* **Its limiting mask has finite support.** On a tail of indices the limiting pulse is either zero or one fixed periodic Lucas word. Here it is important to control bits of the approximating masks that escape to infinity. For any two fixed positions \(i,i'\), choose a large fixed dyadic modulus \(D\) beyond the limiting mask. If the limiting shift is not a nonnegative integer, its truncation modulo \(D\) can be made greater than both positions; if the limiting shift is the integer \(s_0\), restrict both positions to \(i,i'>s_0\), and choose \(D\) larger than both. In the first case neither subtraction borrows across \(D\); in the second both do. For large members of the subsequence, the same low shift mod \(D\) holds, and every high condition of the approximating mask is identical at the two positions. The additional gate bits \(\gamma\) are identical at the two positions as well, since the threshold shift either escapes to infinity or is eventually constant along a further subsequence. Therefore whenever both positions pass the fixed low mask, their limiting pulse bits agree. This proves the assertion; the common high gate can be read at any one position that passes the fixed low mask.

It follows that **every** limiting bank word is a fixed dyadic periodic function plus a set of upper natural density zero. This conclusion allows arbitrary phases, masks, and wrap gates in the individual finite approximants; simply taking limits of finite periods would not prove it.

## The prime ray cannot have that form

The prime-sign word disagrees with every fixed periodic binary template on a set of positive lower density. Fix a template of period \(T\), choose a residue position with template value \(b\), and use [Maynard's Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) at fixed modulus 4 and fixed run length \(T+1\) to obtain a positive lower proportion of prime-index starts of consecutive prime strings of the opposite color. Each such string contains an index in that residue position and therefore a disagreement. Each disagreement can be charged by at most \(T+1\) starts. Removing a bounded terminal spill does not affect the lower density. This argument works along any fixed shift of the prime ray; it does not assume independence of consecutive signs.

The limiting edited bank would agree with the prime ray outside the union of a finite set and finitely many density-zero sets, contradicting the positive-density disagreement with its periodic part. Thus a finite certificate exists for every \(K,E\). Moreover the finite-prefix search over the enlarged family above **terminates** for each such pair; an efficient formula for its stopping point is a separate problem. Apply the result with the route's pulse count \(H+r+1\) and unedited prefix length \(n-r\). This gives the growing cumulative toll statement, not the linear-size estimates one would need for arbitrary moving collars.

Archive routes: [eventually-zero Collatz seed addresses](../05-knowledge/results/collatz_eventual_zero_binary_address_20261209/README.md) separate finite low bits from indefinitely persistent marks; [sparse-zero fiber polynomials](../05-knowledge/results/gauss_collatz_sparse_zero_all_order_fiber_polynomials_20261212.md) suggest fixing error budget before taking a limit; [the decimal clock transfer portfolio](../05-knowledge/results/decimal_clock_proof_portfolio_20261209.md) keeps the carry/borrow phase itself rather than identifying all finite periodic reports with one limiting periodic tape.
