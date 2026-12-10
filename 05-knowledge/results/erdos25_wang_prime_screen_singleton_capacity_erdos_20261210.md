# Erdős #25: a singleton capacity barrier for the #486 colouring blocks

**Proved, obstruction to a construction route.** A one-residue pruning of Wang's dyadic blocks always has natural density. For almost every choice of the usual four-colourings, even filling each code with **all available moduli near its original scale** cannot rescue the construction, as long as a retained endpoint is charged to at most a bounded number of moduli and each such modulus remains divisible by the endpoint's selected primes. This does not rule out replacing the prime screen or abandoning the endpoint-to-residue link, and does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

The source for the arithmetic blocks is the [formalized biased skeleton](https://github.com/plby/lean-proofs/blob/8822f7ddef30fadbd92e1c6ab4ed897af356af5e/src/latest/ErdosProblems/Erdos486/BiasedSkeleton.lean) and [endpoint colouring rule](https://github.com/plby/lean-proofs/blob/8822f7ddef30fadbd92e1c6ab4ed897af356af5e/src/latest/ErdosProblems/Erdos486/BiasedColoring.lean) of the multi-residue construction. The points below concern capacity of possible *moduli*, not the proof of its small multi-residue Haar footprint.

## 1. Fixed skeleton: no one-residue pruning gives excess

At dyadic scale \(j\), the skeleton has \(k_j=6\lfloor\sqrt{j}/20\rfloor\) auxiliary primes and at most \(2^{k_j}\) moduli. All are between constant positive multiples of \(Q_j=2^j\), and the entire assigned endpoint range is also of order \(Q_j\). Its stock of moduli therefore has
\[
  \sum_{j\ge400}\sum_{\text{moduli at }j} \frac1q
  \ll\sum_{j\ge400}2^{k_j-j}<\infty.
\]
This is independent of the colours. If one puts at most one residue on each modulus, **any** such choice, not just a pruning with endpoint residues from the construction, has natural density equal to its finite-prefix Haar limit. Indeed \([q,X]\) contains at most \(\lfloor X/q\rfloor\) hits from an activated single residue (there is at most one in each half-open interval \([tq,(t+1)q)\), \(t\ge1\)). The upper natural density of the union of a reciprocal-summable tail is bounded by its reciprocal sum. The finite-prefix limit follows by letting that sum go to zero.

## 2. A capacity bound that allows arbitrary fillers

The following statement does not assume that a code still gives only one possible modulus. At layer \(j\) let the modulus range be \([c Q_j,C Q_j]\) for fixed \(0<c<C\). Let \(E_j\) be a finite endpoint set, \(P_j=\{p_{j,1},\ldots,p_{j,k_j}\}\) distinct primes, and \(S_j(n)\subseteq P_j\) a screen attached to endpoint \(n\in E_j\). Every used modulus in that layer must be assigned an endpoint \(n\) and be divisible by every prime in \(S_j(n)\). Each retained modulus carries exactly one endpoint residue \(n\bmod q\). Multiple endpoints must not be kept at the same modulus. Fix an integer threshold \(r_j\ge1\), and suppose \(n\) with \(|S_j(n)|<r_j\) is assigned at most \(B_j\) used moduli. There is **no** per-endpoint bound for larger screens.

If \(T_j=\#\{n\in E_j:|S_j(n)|<r_j\}\), then the reciprocal mass of all used moduli is bounded by
\[
 \sum_q\frac1q
 \le \sum_j\left(
    \frac{B_j T_j}{c Q_j}
   +\frac{C}{c}
      \sum_{\substack{S\subseteq P_j\\ |S|=r_j}}\prod_{p\in S}p^{-1}
 \right).
\]
For the first term just count the low-screen assignments. For the second term, a high-screen modulus is divisible by some product \(d\) of \(r_j\) primes in \(P_j\). There are at most \(C Q_j/d\) multiples available in the original range, each of reciprocal size at most \(1/(cQ_j)\). Sum over the possible products. The same argument works for a union of different constructions whose layers overlap in modulus: count each distinct used q on one layer, or overcount it. For arbitrary distinct primes the elementary symmetric sum is at most \((\sum_{p\in P_j}1/p)^{r_j}/r_j!\); ordering primes gives \(\sum 1/p\le H_{k_j+1}-1\). No distribution theorem for primes is required. At \(r_j\) a fixed positive fraction of \(k_j\), the bound is \(\exp(-\Omega(k_j\log k_j))\).

## 3. The original large primes already kill every nonempty screen

For Wang's primes, the \(i\)-th auxiliary prime is larger than \(4^{k_j+i+1}\) (zero-based index). Thus taking \(r_j=1\), the second term above is summable, since \(\sum_{p\in P_j}1/p\le 4^{-k_j}/3\). This is a **deterministic** bound independent of how the endpoints are coloured: near the Wang clock, no family supported on nonempty screens can give singleton excess, even with unlimited fillers per endpoint.

For a uniform four-colouring, at each fixed endpoint the \(k_j\) black indicators are independent, because the coordinate contains the prime index. Thus the probability the screen is empty is \((3/4)^{k_j}\). No independence between endpoints or between scales is needed. Since \(|E_j|\ll Q_j\), expectation and monotone convergence show that
\[
 \sum_j B_j T_j/Q_j<\infty\quad\text{almost surely whenever}\quad
 \sum_j B_j(3/4)^{k_j}<\infty.
\]
In particular this holds for a constant \(B_j\) or \(B_j=\exp(o(k_j))\). The [finite footprint average](https://github.com/plby/lean-proofs/blob/8822f7ddef30fadbd92e1c6ab4ed897af356af5e/src/latest/ErdosProblems/Erdos486/BiasedFiniteBlock.lean) is summable over the same scales. Thus almost surely both the multi-residue periodic-footprint series and the weighted empty-screen series converge. After dropping a sufficiently long initial segment one can retain the small-footprint input to the multi-residue construction while the singleton obstruction still holds. The same almost-sure condition is uniform over **all** choices of endpoint-preserving filler moduli made *after* the colourings have been seen: both capacity terms are computed before choosing any fillers. A deterministic colouring sequence with a summable weighted empty-screen fraction satisfies the same conclusion. For any near-clock singleton attempt preserving these divisibility marks, arithmetic excess must therefore be sought in heavily reweighted empty screens, unbounded endpoint replication outside the stated budget, or a different selector. The bound does not establish an excess in any of those alternatives.
