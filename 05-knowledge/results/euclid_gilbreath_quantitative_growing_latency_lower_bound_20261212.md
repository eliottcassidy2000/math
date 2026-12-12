# A square-root iterated-log lower bound for growing-delay switch span

For disjoint fully guarded independent one-point switches, allowing arbitrary mixed erasure depths cannot bring the span below
\[
                    N\gg k\log k\,\sqrt{\log\log k}.
\]
It suffices that just **one branch** is residue-admissible, even if the missing residues differ between admissible assignments. This quantifies [Hadamard's diverging-factor obstruction](https://github.com/eliottcassidy2000/math/commit/f70f3aa20fe70d364b95ef181e4eb10e11966904). The upper bound with unrestricted delay remains [k log k times an explicit subpower factor](https://github.com/eliottcassidy2000/math/commit/07c2eee73e1d4c2e8a0c505cbe23c768160af978), not a matching bound.

Here a delay-d fully guarded interval contains 2d+2 raw half-gaps, with the moving mark between the middle two; it encloses all affected depth-d comparisons. If a larger interval is given, retain this minimal one. Work in a fixed admissible branch. Let F=N/(k log k), U=log log k, and assume F<=sqrt(U) or the claim is immediate. Constants below are absolute.

## At least half the switches are short in both senses

All the sites in the chosen branch are admissible. The uniform dimension-one upper-bound sieve says an admissible subset of [0,N] has O(N/log N) sites, whatever the missing residues are; the CRT interval remainders are uniform. The intervals are disjoint and contain 2d+3 sites each, so sum d=O(kF). Likewise the sum of physical widths is at most N. After discarding at most one quarter for each test, at least k/2 switches have
\[
          d\le D=C\max(1,F),\qquad
          \mathrm{width}\le B=C N/k
\]
for a sufficiently large absolute C.

At a fixed delay d, mark the signed comparison triangle in both variants, using either sign at ties. There are exp(O(d²)) possible sign records, even allowing all gates through depth d. At the leftmost affected output the apex sees only one changed raw gap, at its exposed endpoint; the coefficient on the move t is ±1. Equality therefore imposes a nontrivial linear relation involving t and the left raw gaps, with some raw coefficient nonzero (otherwise t=0). The rightmost output similarly reads t and the disjoint right raw gaps. Eliminating t gives a nonzero equation on the gaps of the *chosen* branch alone. Thus for each fixed sign record, a width-B normalized gap pattern has at most O((B+1)^(2d+1)) possibilities, by solving one raw coordinate after specifying the others. This does not keep the alternative mark in the sieve.

## Uniform sieve when the motif size grows

Let b=2d+3=O(sqrt(U)) be the number of selected sites of a pattern from the preceding step. For this fixed pattern and the missing residues of the chosen branch, the number of possible starts in [0,N] is bounded by
\[
              \frac{N}{(\log N)^b}\exp(O(b\log U)).
\]
To check uniformity, use the Selberg upper bound with weight radius R=N^(1/10) and sieve primes 2b<p<=y=N^(1/(Cb)), a separate sufficiently large absolute C. At p the count of forbidden classes is nu_p, the number of pattern residues, so the squarefree CRT remainder is O(nu(d))<=b^omega(d). In the Selberg denominator the unrestricted Euler product over these primes is prod(1−nu_p/p)^(-1). Under its normalized divisor law the expected log divisor is sum (nu_p/p)log p=O(b log y), at most (log R)/2 by choosing C large. Markov retains at least half of the product weight below R. The remainder over squarefree d<=R² is bounded by sum tau_3(d)b^omega(d) <= R²(1+log R²)^(3b-1), using the elementary divisor sum bound; this is absorbed for b=O(sqrt(U)).

In the reciprocal Euler product the baseline nu_p=b gives a factor <=(log N)^(-b) exp(O(b log(2b))) by Mertens. A collision prime costs at most exp(O(b/p)) and must divide the product of nonzero pair differences. This product has logarithm O(b² log B)=O(b² U), since F<=sqrt(U) and log N is comparable to log k. Its reciprocal prime-divisor sum is O(log U), by splitting at a constant times b²U. This proves the bound uniformly in the shape and in the selected missing residues.

## Combining the counts

For each delay d<=D the number of short switches in the packing is bounded by
\[
 \exp(O(d^2+b\log U))\, N(B+1)^{b-2}/(\log N)^b .
\]
Write F_0=max(2,F). With B=O(F_0 log N) and N=kF log k, summing the last display over d<=D and comparing to k/2 gives
\[
 U\le O(D^2+D\log U+D\log F_0).
\]
Since D=O(F_0), this forces F_0>=c sqrt(U) for an absolute positive c at sufficiently large k: if F_0=o(sqrt(U)) the right side is o(U), and the same inequality yields an absolute constant lower bound on the ratio. This proves the claimed quantitative obstruction. No assumption about admissibility of unselected alternatives, or about actual primes, enters the argument.
