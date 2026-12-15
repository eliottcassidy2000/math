# A positive frieze polygon budget is harder than a bounded-prime-factor test

[The binary arithmetic frieze cell](https://github.com/eliottcassidy2000/math/blob/2f1bc0082ab8429e96317d06114f954bc50d55e3/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md) and the [eighth-wedge factor threshold](https://github.com/eliottcassidy2000/math/blob/5c118c561d4fefd59379470d466e9354d2c04294/research/eighth-wedge-zero-count-factoring-and-frieze-quantifiers.md) check a proposed multiplicative witness cheaply. The positive polygon budget imposes a different decision: **is there a balanced divisor pair?** It is NP-hard under randomized polynomial-time many-one reductions **even with the full prime factorization supplied**. The proof is a direct reduction from Partition, not a hardness assumption about factoring search or a PH separation.

## Exact problem and positive frieze interpretation

Input odd \(N>1\) and an integer B in binary, together with the complete prime factorization if desired. Decide if \(N=ab\) with \(a,b\ge2\) and \(a+b\le B\). This problem is in NP (verify the two integers), including if the supplied factorization must be validated. The question is equivalent to a marked Conway–Coxeter frieze with adjacent quiddities \(a,b\ge2\), prescribed diamond entry \(N-1\), and an upper bound \(B+1\) on the number of polygon vertices. The determinant identity gives the entry \(ab-1\); the two triangle-fans around the adjacent boundary vertices share exactly the triangle on their side. Thus they use \(a+b-1\) triangles and force at least \(a+b+1\) vertices. Conversely choose that common triangle and triangulate the two remaining side polygons as fans with \(a-1,b-1\) triangles. This attains the bound. The certificate need not list the entire polygon when B is binary, since the fan existence is explicit.

## Reduction by primes in narrow intervals

Use the NP-complete equal-cardinality Partition form: given \(2m\) nonnegative binary weights \(a_i\), total \(S\) even, ask for exactly m whose sum is \(S/2\). It follows from ordinary Partition by adding as many zero weights as original entries; odd totals can be sent directly to a fixed no instance. Assume \(m\ge2\), ignoring the decidable smaller inputs. Write \(n=2m\). Choose a power \(X=2^L\) with \(L=O(\log(S+2)+\log(n+2)+1)\) large enough that
\[
 (S+1)^2/X\le 1/100,\qquad X^3/(100n)\ge (2X^4)^{2/3}.
\]
The implicit absolute constant may also ensure that the short-interval prime bound applies. Set \(P=X^4,\ H=X^3,\ \delta=H/P=1/X\). For each i choose a prime
\[
 p_i\in [P+Ha_i,\ P+Ha_i+H/(100n)] .
\]
They are available with density \(\gg1/\log P\) in these intervals by [Ingham's short-interval prime number theorem](https://www.dustri.org/b/files/On_the_difference_between_consecutive_primes_-_A.E.Ingham.pdf) (our exponents exceed \(5/8\) with room). Uniform sampling and deterministic primality testing therefore give a bounded randomized polynomial-time reduction with probability of any failure at most \(1/3\) (or any inverse polynomial desired). On failure emit a fixed no instance. Distinct weights have disjoint intervals; repeated weights may use repeated primes, and choosing divisor exponents is still exactly choosing a multiset of the corresponding input positions. Submit \(N=\prod_i p_i\) **with its factorization**. Its bit length and all sampling precisions are polynomial in the original input length.

Each prime has
\[
 \log p_i=\log P+\delta a_i+\epsilon_i,\qquad
 \sum_i|\epsilon_i|\le \delta/100+\tfrac12 \delta^2(S+1)^2<\delta/50 .
\]
Indeed \(\log(1+u_i)=u_i+O(u_i^2/2)\) for \(u_i\ge0\), and the allowed fractional prime offsets sum to at most \(\delta/100\). For a divisor \(d=\prod_{i\in I}p_i\), write \(\Delta=\log(d/\sqrt N)\). Then
\[
 \Delta=(|I|-m)\log P+\delta\left(\sum_{i\in I}a_i-S/2\right)+\epsilon,
 \quad |\epsilon|<\delta/50 .
\]
A balanced partition gives \(|\Delta|<\delta/50\). Any wrong-sum subset of the correct size has \(|\Delta|>\delta/2\) by integrality. Any wrong-cardinality subset also has \(|\Delta|>\delta/2\), since the \(\log P\) term dominates \(\delta S\) and the error. Now choose the exact integer budget
\[
 B=\left\lfloor 2\sqrt N(1+\delta^2/16)\right\rfloor.
\]
Compute it with an integer square root and division of the rational squared expression, rather than approximate logarithms. Since the factor-pair sum is the integer \(2\sqrt N\cosh\Delta\), a balanced partition falls below the budget and every other pair is above it: \(\cosh(\delta/50)<1+\delta^2/16<\cosh(\delta/2)\) for \(0<\delta\le1\). Successful sampling cannot introduce a false yes. This proves randomized many-one NP-hardness even with known factors; no deterministic reduction or coNP upper bound is asserted.

## What changed compared with the eighth wedge

For a bounded **prime factor** decision, the verifier on either side scans the supplied prime list. For the **sum budget**, even with the same list the witness is a product of a chosen submultiset, and the positive frieze geometry enforces that coupled balance. The local tile identity remains easy. This is a precise place where encoding the full product in a constant number of matrix entries does not preserve the size constraint on a global positive polygon. It is analogous to budgeting a bracket as one authorized payload before multiplying by the common unit, but does not encode the actual height or selector in Project 11.

[Replay](../experiments/positive-frieze-balanced-factor-budget.js) checks the exact integer threshold on 184 subsets with synthetic offsets in the allowed intervals. The theorem uses primality from the cited short-interval result, not from the synthetic replay.
