# Inverting the ternary tail after a trusted snapshot

By [Gauss's even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md), once an integer row is scaled to {0,1,2}, its high bits evolve independently inside the initial even runs. Suppose the initial parity tape and the full exact depth-t snapshot are trusted. A side query reads an initial high bit at a named position; rereads are allowed. The task is to recover the initial ternary row. This is an inverse observation problem, not an assumption about real prime gaps.

**Theorem.** For even run lengths ell_i, the exact noiseless cost is
```
K = sum_i min(ell_i,t).
```
Any t consecutive high bits in each run longer than t, and all bits of each shorter run, suffice. The initial rows compatible with a receipt form an affine space of dimension K.

If t is a power of two, the exact costs with at most e adversarial wrong side reports are **(2e+1)K fixed** and **(e+1)K+e adaptive** for K>0 (zero if K=0). More generally, for one wrong report at arbitrary t, there is an adaptive estimate provided every run longer than t has length at least P, the next power of two at or above t. The dyadic formula already covers power-of-two t. In the other case put C equal to the least power of two at least P−t and g=P/C. Let F be the total length of runs of length <=t, and J be the number of longer runs. Then the following is an adaptive upper bound when K>0, exact if F=0 or J=0:
```
2F + JP + max( 1 if F>0 else 0, g−1 if J>0 else 0 ).
```
This statement deliberately does not price punctured long runs with t<ell<P.

## Kernel of the snapshot

A run of length ell>t contributes all ell−t clipped XOR differences of order t in its own bits. No other run occurs in these equations; high outputs outside the cores are zero. Fixing any t consecutive bits allows propagation right and left, since the two end coefficients of every stencil are one. Thus the difference between compatible assignments is exactly a truncated binary sequence with D^t u=0 and t free bits. The finite Newton basis u_i=binom(i,j) mod 2, 0<=j<t, spans this kernel (its first t coordinates form a triangular invertible matrix and D lowers the index). For ell<=t no snapshot high bit depends on that run. These facts prove the rank and cost claims, including the information lower bound.

At dyadic t, the kernel relation is u_i=u_(i+t). Each query, after subtracting a known representative, therefore reads just one independent bit. The fixed repetition bound follows from single-bit alternatives. For the adaptive upper bound, process bits in any order; with remaining lie allowance b, read the current bit until one answer has appeared b+1 times, then charge its disagreements against the allowance. The total is at most (e+1)K+e. For the lower bound follow the truthful all-zero path until the last bit receives its (e+1)-st read, necessary to exclude its single-bit flip. Change that answer to one. For e>=1, zero has spent one lie; the flipped bit has spent e. Up to e−1 further one answers on that bit are compatible with both, and outside that bit the candidates agree, so at least e additional reads are necessary. The e=0 case is the dimension bound.

## One lie at a nondyadic delay with full periods

By Lucas, the kernel values over a full P-period are evaluations of the first t Boolean monomials, since binom(i,j) mod 2 equals the indicator that j is a subset of i. This is exactly the binary code in the [adaptive dyadic wall budget](https://github.com/eliottcassidy2000/math/blob/afff12abd352842f7b04539572957d73300dff5e/research/cauchy-gilbreath-exact-adaptive-one-lie-offset-budget.md), up to complementing address labels. Every long run presents all P coordinates, and repetition beyond P gives no new function. Its nonzero parity-check columns partition the addresses into C equal classes of size g. Short runs offer independent bits.

Double-read the free bits and read each long period once. If a disagreement or nonzero syndrome occurs, it identifies the unique affected free bit or long-run class and proves the lie already spent. At most one further read resolves a free bit; g−1 resolve a long-run class by rereading all but one of its possible error addresses. This proves the upper bound.

For F=0 the matching lower bound restricts each long run to its direct sum of even-parity classes. Follow the truthful all-zero path and wait until the last of all JC classes acquires its certificate. Flip that answer, and use the last-class adversary of the linked adaptive wall proof. All other classes have already paid their baseline and the last class costs at least 2g−1, giving JP+g−1. For J=0 the independent-bit result applies directly.

For mixed F,J the exact optimum is at most min(2F+JP+g−1, 2F+JP+1+max(0,g−1−F)). For the second strategy, first read each free bit once. Test the full long periods next. If a syndrome appears, the free bits are already correct because the one lie lies in a long period; resolve its address in g−1 extra reads. If there is no syndrome, finish verifying free bits by a second pass plus one tie-breaking read. This gives max(F+JP+g−1, 2F+JP+1). The matching lower bound uses the same two adversaries: the final certificate among all blocks forces one read beyond 2F+JP (regardless of whether it is a free bit or a parity class), and the final parity-class certificate forces F+JP+g−1 (all free bits must have been queried at least once before termination, even if the lie was spent). Thus the **mixed optimum is exactly JP+max(2F+1,F+g−1)** when both F and J are positive. The free-bit pass can be deferred until after a syndrome test without paying full verification on the exceptional branch.

## Transfers

- [Syracuse rank versus transient](https://github.com/eliottcassidy2000/math/blob/b6c8059de4157005338e022546b8616732376306/01-canon/theorems/THM-4821-syracuse-ulam-finite-section-mod-2k-is-rank-one-plus-nilpotent-index-k-minus-1-jordan-type-binomial-mixing-singular-gap.md): disappearance of a layer is distinct from the information needed to invert it. The dimensions here add by even run.
- [Tournament automaton seams](https://github.com/eliottcassidy2000/math/blob/b6c8059de4157005338e022546b8616732376306/05-knowledge/results/session268_composable_tournaments_20261111/automata/PROOF.md): keep the provenance that separates independent regions. Odd cells make literal barriers between these inverse kernels.
- [Singer sheet clocks](https://github.com/eliottcassidy2000/math/blob/b6c8059de4157005338e022546b8616732376306/05-knowledge/results/sheet_return_compiler_20261103/README.md): a period clock can forget the amplitude. Here the repeated clock of kernel coefficients does not reveal the K free bits without side observations.

For cap nine this would start at the ternary tail, not at the prime-2 wall; arithmetic constraints can reduce the set of compatible input rows.
