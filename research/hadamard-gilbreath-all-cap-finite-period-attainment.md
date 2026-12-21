# Every fixed binary-spike cap has a finite optimal dyadic Markov cycle

On a certified binary lane with a single boundary spike and binary background, use [Hardy's exact Newton cap](./hardy-gilbreath-boundary-spike-newton-charge.md) and the [dyadic variational law](./riemann-gilbreath-finite-memory-pascal-periodic-rate.md). With height cap K+2, the admissible W-periodic tapes for W a power of two are XORs of at most K Lucas masks \(b_j(i)=\binom{i}{j}\bmod2\), \(0\le j<W\). For a fully supported fixed-memory Markov source the log survival exponent E_K is the supremum of the cyclic mean log probability over those tapes. Erdős and Shannon provide an unconditional finite menu for K=1. Here **the supremum is attained at some finite period for every K**, and a strictly improved score over E_(K−1) yields an explicit search cutoff. This is not a prime-gap probability model and does not extend the survival criterion to arbitrary initial heights.

We only use that the cyclic score is an average of a bounded potential \(\phi\) on windows of length m+1 (memory m). Let L be the range of \(\phi\), and set \(D=(m+1)L\). Write \(r_0=\lceil\log_2\max(1,m)\rceil\).

## Compressing a column that nobody uses

In the common binary register of all K mask indices, call column j blank if every index has bit zero there. For \(j\ge r_0\) the lower block length \(2^j\) is at least m. Group coordinates at a given higher address into lower blocks. Lucas's rule says a blank column repeats each lower block twice consecutively, with exactly the same activated subset of low masks, before moving to the next higher address. Let \(U\) be the tape obtained by deleting this blank column from all indices. It has half the original period. Let \(V_h\) be the \(2^j\)-periodic tape obtained by repeating the single lower block at higher address h. Then exactly
\[
 {\rm score}(\text{original})=\tfrac12\,{\rm score}(U)
       +\tfrac12\,\operatorname{mean}_h{\rm score}(V_h).
\]
Indeed, in every doubled block one copy has the actual preceding block history and the other has its own cyclic preceding history. After the first m entries both histories agree. The low-block length guarantees that no context reaches across more than one seam. This proves the identity even when two successive higher addresses activate different subsets. It includes an unused top column, in which case the two scores coincide.

Some tape on the right therefore has score at least as high. Its period is strictly shorter, it uses at most K masks, and the constraint bits in every surviving mask can only decrease: deleting a shared blank leaves popcount unchanged, while a single block discards the high bits and may cancel duplicate low masks. Iterate until **every column above the fixed low register is used by at least one mask**. If the surviving masks have popcounts at most b, the resulting depth is at most \(r_0+Kb\). This compression acts on the actual cyclic score, not just on frequencies of zeros and ones.

## A finite strict-gain test, and exact attainment

A mask of index j is one on fraction \(2^{-{\rm popcount}(j)}\) of any full dyadic period for it. Removing that mask changes that fraction of gate bits. A change of one gate bit affects at most m+1 scored windows, so a tape whose score is at least \(E_{K-1}+\delta\), for \(\delta>0\), has no mask with \(D\,2^{-{\rm popcount}(j)}<\delta\). Otherwise removing it gives a score strictly greater than \(E_{K-1}\) with K−1 masks. The constant source D=0 is immediate.

Consequently if a **known witness** has score \(E_{K-1}+\delta\), everything that can match or improve it compresses, without decreasing score, to depth at most
\[
 r_0+K\left\lfloor\log_2(D/\delta)\right\rfloor.
\]
The search over all shorter dyadic periods is finite and computes E_K exactly, not an approximation. For existence of a finite optimal period, induct on K. If \(E_K=E_{K-1}\), reuse the inductive optimizer. If it is strictly larger, some tape in the variational supremum supplies the witness and its cutoff. Base K=0 is the zero tape.

The distinction from a source-independent bound is important: when no strict gain has yet been demonstrated, this argument does not give a terminating equality test. Its finiteness proof comes from two different controls: sparse high-popcount masks can be discarded for small score loss, and wide unused binary gaps can be removed exactly by splitting the cyclic histories.
