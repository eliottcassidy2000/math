# What prime-sign independence would (and would not) buy for Gilbreath

**Status:** exact negative controls, and a deterministic sufficient hypothesis for the prime problem. The prime estimate in §3 is open. No Gilbreath proof is claimed.

## 1. The eighth-cut control cannot identify independence

In the untwisted eight-copy comparison, a column has alphabet size 256. An Euler tour of the directed complete graph on this alphabet, loops included, gives a cyclic word of period 65,536 with each ordered adjacent pair appearing exactly once. (Equivalently it is a de Bruijn cycle of order 2.) Repeat it twice. The 131,072 cyclic edges have exactly the entire iid-fair one-edge distribution, although column j and column j+65,536 are identical. Drop the wrap edge for a linear tape, and the discrepancy in direct charge is at most eight.

For completeness: gauge each strict majority to plus, with minority sets A and B. Direct conflict means |A Δ B|>4; the charge is 2|A Δ B|−8. For eight copies the strict cases are disjoint minority sets of sizes (2,3), (3,2), or (3,3), with 560 choices of each before choosing the two majority signs. Thus one cycle has 6,720 conflicts and charge 17,920; the doubled cycle gives charge 35,840. This independently reproduces the [fair one-edge control](https://github.com/eliottcassidy2000/abstract-structures/blob/d5e2740b3130afbbac8d21a24f9795fc9f1ac471/cards/marked-ray-escape/gilbreath-copy-direct-frustration-fair-control.md). It does not reproduce the optimally repaired cost by this argument, which depends on more than one edge. More generally an order-r de Bruijn cycle exactly matches every r-column statistic. Short statistics and their agreement with a null model do not certify higher-order independence.

An arithmetic null should also allow marginal biases: [Lemke Oliver–Soundararajan](https://pmc.ncbi.nlm.nih.gov/articles/PMC4978288/) document substantial finite-range biases in consecutive prime residue patterns and formulate conjectural expansions. Even treating their fixed-pattern equidistribution prediction as given does not supply the growing-depth, uniform rare-event estimate below.

## 2. Even exact iid sign information is insufficient

Write D for adjacent absolute difference; a half-gap tape u represents the increasing odd tail of a sequence prefixed by 2,3. The original Gilbreath diagonal stays at 1 if and only if its normalized half-gap wall D^t(u)_0 stays in {0,1} at every relevant time: while the original first entry is 1, the next first entry is |1−2D^t(u)_0|.

Take an arbitrary fair iid bit tape b. Compare u_j=2−b_j with v_j=c u_j for an odd c≥3. These are positive bounded half-gap tapes. They have the same entire half-gap parity array (in fact the same initial residues modulo any fixed Q if c≡1 mod Q), hence the same prime-sign analogue with the same starting sign, and identical Rule 90 parity and edit statistics. The u-wall is always binary, since a pair of values from {1,2} has difference zero or one. Homogeneity gives D^t(v)=cD^t(u). The wall parity at time t is the binary Pascal form on b_0,...,b_t with coefficient 1 on b_t; the finite triangular transform is bijective. Its fair iid output is odd infinitely often almost surely. Thus the v-wall fails infinitely often. This is not a number-theoretic counterexample: the candidate integers are not the actual primes.

The failure cannot be dismissed as a bad finite seed. Keep any finite half-gap prefix of length a unchanged, and append positive multiples of odd c having the desired fair bits. With probability one, the wall parity still has arbitrarily late runs 0^a1 (triangularity after conditioning on the prefix, then independent disjoint trials). If all wall values over such a run were binary, they would actually be 0 repeated a times and then 1. At the first row t of the run this forces the entries in columns 0,...,a−1 to be 0 and the entry in column a to be 1: when the earlier entries are all zero, the last one propagates unchanged diagonally to the wall. But column a and all its ancestors lie in the multiple-of-c suffix. Contradiction. This construction can preserve an arbitrarily long *actual* prime prefix, though it does not preserve the actual prime signs outside that prefix. In particular, for a proof, even perfect independence of the signs must be accompanied by integer information.

## 3. A quantitative target: moments of odd-divisibility folds

The relevant primary results are [Chase–Hunter–Tao, arXiv:2607.08712, Theorems 1.3 and 1.6 and §4](https://arxiv.org/html/2607.08712v1). Their random proof uses integer endpoint anticoncentration and not just signs. Their deterministic inverse theorem gives precisely two obstructions given a gap cap: long zero blocks and long shallow {0,d}-blocks.

Here is one sufficient replacement for full independence on the actual tape. Put u_j=(p_{j+3}−p_{j+2})/2 with p_1=2; write Y_r(j)=D^r(u)_j and restrict to the first N u's. Assume a Cramér-type cap H=(log N)^B on those gaps for a fixed B (constants absorbed by increasing B). Let M=ceil(log_2 H), K=ceil((log N)^4), k=ceil(log N/loglog N), L=K, R_0=ceil(100L 8^M)+1 and R_l=(8K)^l R_0 for 1≤l≤M. All logarithms other than log_2 are natural. For large N, R_M=exp(O_B((loglog N)^2))=N^{o(1)}, and Theorem 1.6 can be applied with N′=floor(N/2).

The estimates below are on the deterministic prime tape, with a **sum over admissible starting columns j** (the full test must fit in the triangle). Let z_+=max(z,0). Suppose there are uniform constants C<∞ and ρ<1, ρ≥1/2, such that each of the following tests satisfies
```
    Σ_j (S_j − ρK)_+^(2k)  ≤  N (C k K)^k.
```
* **Binary test, all available depths r:** S_j counts the even entries among Y_r(j),…,Y_r(j+K−1).
* **Integer test, depths 0≤r≤2R_(M−1):** for each odd prime q≤H, S_j counts divisibility by q among the K entries Y_r(j+l(r+1)), 0≤l<K. Their top supports are disjoint.

This is a uniform upper-moment hypothesis on a growing family, not a claim of pointwise equidistribution or a uniform law on all long words. In particular it is not implied just by estimates for finitely many sign correlations. A single all-hit column start would contribute ((1−ρ)K)^(2k), whereas the ratio of the full upper bound to this contribution is at most
```
    N [C k / ((1−ρ)^2 K)]^k = N^(−2+o(1)).
```
So for all sufficiently large N **no** all-hit test fits. The binary test kills all length-K zero blocks and all length-K even-height plateaus. For an odd d>1 plateau at depth r≤2R_(l−1), use any prime q|d; its length is at least R_l−3R_(l−1), which exceeds (K−1)(r+1). It therefore contains a full all-hit integer test, impossible. This excludes both obstructions in Theorem 1.6 and proves the normalized wall bound for all sufficiently large depths under the hypotheses. For a proof at *every* depth one needs the effective threshold supplied by the estimates to meet a verified finite range (or a separate finite check reaching it).

### Why these particular tests are natural

* Under independent fair input bits, K consecutive parity outputs in a fixed row have rank K even with overlapping cones: order by their newest input indices, whose coefficients are all 1. Thus each binary test has the fair binomial law.
* Fix the r other inputs in a depth-r cone and vary its leftmost input by one. The resulting output is a composition of r folds x↦|x−c_i|, hence outputs at consecutive integer inputs differ by exactly one. The inverse image of qZ is therefore 2-separated, even when the fold locations depend on the other inputs. Under the independent full-gap model with uniform nonconcentration on 2-separated sets, each divisibility indicator has mean at most ρ. The disjoint top supports make the K indicators independent. The corresponding positive-part moment is at most (CkK)^k by the usual bounded-sums exponential tail and tail integration. This is the exact place where integer data add something sign data cannot.
* The specific next arithmetic question is to control these *folded divisibility* correlations uniformly at growing shallow depths, separately from the binary estimate. The ordinary prime number theorem in progressions, GRH for Dirichlet L-functions, Cramér's maximum-gap bound alone, and fixed-order prime-pattern asymptotics do not supply such a bound by any argument here. This deliberately isolates the hard new estimate rather than treating an almost-sure random-model theorem as a theorem about the anchored prime tape.
