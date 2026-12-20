# Near-linear full-union wheel cost for two-fold switch cubes

[Gauss’s random-spacer result](https://github.com/eliottcassidy2000/math/commit/fd456b8b4d3375906423d18715e80a11441e890d) removes every positive exponential wheel rate, and the [fixed-dimensional lower-sieve construction](https://github.com/eliottcassidy2000/math/commit/24c05aba30a5fef0a01be0c3ecc1bb142bbd83be) gives a polynomial span. One can choose the omitted residues *as well as* the spacers. This gives an unconditional full-union admissible cube of \(R\) independent switches in span
\[
 O\bigl(R(\log(2R))^8\bigr).
\]
Moreover the exponent 8 is **exact for translations of the same fixed eight-site guard** (including any fixed common dilation). We do not assert this is best for heterogeneous or shared guards.

## Choose omissions first, not a dilation at the end

Use the two guarded tapes \((6,4,1,3,4,6)\) and \((6,4,3,1,4,6)\). Their union of marked site offsets is
\[
 A=\{0,6,10,11,13,14,18,24\}.
\]
The first difference rows are respectively \((2,3,2,1,2)\) and \((2,1,2,3,2)\); the second row is \((1,1,1,1)\) in both. The end gaps and the first and last slots of the first row are also unchanged, so adjoining any identical exterior leaves the entire second fold equal. Disjoint copies separated by positive gaps therefore produce independent switches.

Start with every integer center \(a\in[0,H]\). For each prime \(11\le p\le 8R\), choose a residue \(b_p\) to omit from the **union** of all sites, and discard centers with \(b_p\in a+A\bmod p\). The best choice discards at most \(8/p\) of the surviving centers: summed over all \(b_p\), each center is counted at most eight times. Equivalently use independent uniform omitted residues and take the expectation, then derandomize by choosing the least destructive residue at each step. Thus at least
\[
 (H+1)\prod_{11\le p\le8R}(1-8/p)\gg H/(\log(2R))^8
\]
centers remain by the Mertens product. Each chosen center excludes at most 49 centers within distance 24, itself included. Taking \(H=C R(\log(2R))^8\) with \(C\) absolute leaves \(R\) pairwise separated copies.

Handle \(2,3,5,7\) by a **fixed** dilation by 210, not a growing primorial. For primes between 11 and \(8R\) the chosen omissions survive the nonzero scaling. Above \(8R\) the union has too few sites to cover the wheel. This proves the near-linear bound with all \(2^R\) masks admissible, not just separately repaired masks. It also gives a deterministic finite algorithm on the centers and wheel primes. Conditional consecutive-prime realization of each mask still needs the [Dickson and helper-prime step](https://github.com/eliottcassidy2000/math/commit/fd456b8b4d3375906423d18715e80a11441e890d); this construction does not settle it unconditionally.

## Matching lower bound in the fixed translated-guard class

Suppose \(R\) centers lie in an interval of length \(H\) and the union of their translates of a **fixed** \(m\)-element pattern is admissible. The claim below is general in \(m\); take \(m=8\) here. Exclude the finitely many primes dividing a nonzero difference of two pattern offsets and the primes \(\le m\). For each remaining prime, any omitted residue \(b_p\) forces the center to avoid exactly \(m\) distinct classes \(b_p-A\). These classes can change arbitrarily with the prime; the upper-bound sieve only needs their cardinalities. For squarefree \(d\) on these primes the eliminated-class count is multiplicative with \(\rho(d)=m^{\omega(d)}\), and interval counting has remainder at most \(O(\rho(d))\).

Apply the [Selberg upper-bound sieve, Chapter 4, Theorem 4.1](https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_4.pdf), using moduli \(d\le z=H^\eta\), for a sufficiently small fixed \(\eta>0\). The remainder \(\sum_{d\le z}3^{\omega(d)}\rho(d)\) is \(O(H^{1/2})\) by choosing \(\eta\) small, for example using \((3m)^{\omega(d)}\le d^{\log_2(3m)}\). Its main denominator is the sum, over allowed squarefree \(d\le\sqrt z\), of the multiplicative weight with prime value \(h(p)=m/(p-m)\). This denominator is \(\gg(\log H)^m\). For completeness, restrict to primes up to \(w=z^\delta\) for a sufficiently small fixed \(\delta>0\); the total Euler-product weight is \(\prod_{p\le w}(1+h(p))\asymp(\log w)^m\) on the allowed primes. Normalize it as independent prime selections with probabilities \(h(p)/(1+h(p))=m/p\). The expected log of the selected product is \(m\sum_{p\le w}\log p/p=O_m(\log w)\), at most half \(\log\sqrt z\) by choosing \(\delta\) small. By Markov at least half of the weight has product \(\le\sqrt z\).

It follows uniformly in all omissions that \(R\ll H/(\log H)^m\), hence \(H\gg R(\log(2R))^m\). The proof remains valid for any fixed dilation of the guard, since that changes only finitely many exceptional primes. It does not assert the same lower bound when the prototype, its dilation, or the sharing pattern varies with \(R\).

The [rooted tournament fibers](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95) suggest counting the eight physical marks rather than two mask labels; the [wired tensor overlap law](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests keeping a single common omitted residue despite independent local switches; and the [named-leaf thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) is the same change of viewpoint from random inserted starts to greedy retention under each hole. The matching sieve dimension comes from the number of physical translated marks, not the number of folds.
