# Suitable prime banks recover interior stencils on recurring consecutive-prime patches

**Result.** Fix m≥3 and Q≥1. For a sufficiently large host of K shifts, Θ_m(log log K) marked primes suffice to read **every nonzero coefficient** of each named difference cell, and of each difference of two such cells, in one fixed bounded-span patch of m consecutive primes that recurs infinitely often. The bank is uniform over which m host shifts the consecutive-prime theorem selects. All cell heights are positive, distinct, and divisible by Q. The lower bound is for banks of single-priority valuation readers required to handle **every** surviving subset, not for prime occurrences in general.

This builds on the [positive distinct patches](https://github.com/eliottcassidy2000/math/blob/1ef354165ddc5f8b029ef7d0a803aa044bf88892/research/gilbreath-consecutive-prime-patches-positive-distinct-exact-valuations.md), [opposite endpoint clocks](https://github.com/eliottcassidy2000/math/blob/8314d07def5bde444e8f8916c1780d46a419ef75/research/ramanujan-gilbreath-independent-prime-endpoints-on-consecutive-prime-patches.md), and [independent priority metrics](https://github.com/eliottcassidy2000/math/blob/be774ae2274345a4d7fbf07f0d86440c11654a78/research/gilbreath-consecutive-prime-patches-independent-primewise-priority-metrics.md). The new step is to make the priority bank survive arbitrary subset selection. This reads middle coefficients as well as either endpoint.

## 1. A uniform bank of orders

Write indices 0,…,K−1 as binary strings on d=ceil(log₂ K) positions. An orientation ε is a d-bit mask; order by increasing i XOR ε. Fix any set S of at most m host indices and any a in S. For a to precede a competitor b it is necessary and sufficient that ε at their most significant differing position equal the bit of a there. At most m−1 distinct positions are required, and requirements never conflict since all specify bits of a. A bank of masks containing every assignment on every set of at most m−1 positions therefore suffices. This is the suitable-permutation condition, not the different condition of realizing every relative order (see [Spencer](https://doi.org/10.1007/BF01896428)).

Each random fair mask misses any specified assignment with probability ≤1−2^(1−m). There are Σ_(j=1)^min(d,m−1) binom(d,j)2^j nonempty assignments. Independently choose r masks with r>2^(m−1) log of that sum, and the union bound is below one. A deterministic search for a covering family terminates. Thus r=O_m(log log K).

For the lower bound, start in natural order. If K>2^(2^r), apply the monotone-subsequence theorem r times, once for each priority permutation: >s² terms leave >s terms in a subsequence monotone in that permutation, with earlier monotonicities retained. This leaves a natural-order triple increasing or decreasing in every priority. Its middle index is never first. Extend it to an m-subset for K≥m. The full positive-depth apex has nonzero coefficients on this whole subset, so the middle is never read. Thus the universal priority model requires Ω(log log K) primes even if only the full apex needs all coefficients.

## 2. Turn the orders into primes

Take distinct marked p_t>max(K,2^(m+1),Q), and let r_t(i) be the zero-based rank of i in order t. Impose h_i≡1+p_t^(1+r_t(i)) mod p_t^(2+r_t(i)) for each mark. In addition impose h_i≡1 modulo Q and all primes up to K. Use a common CRT modulus L and represent h_i=L B^i+c_i, with 0≤c_i<L, B>2^(m+1). Take K at least the threshold in the [Banks–Freiberg–Turnage-Butterbaugh consecutive-prime theorem, Theorem 1](https://arxiv.org/pdf/1311.7003#page=2). Admissibility holds at small primes by the shared residue and at larger primes by cardinality. With common coefficient Q, the theorem gives one fixed m-subset producing consecutive primes along infinitely many translates.

For a cell or a difference of cells let a_i be the signed coefficient vector on host indices, zero off its support, with sum zero and ℓ1 norm at most 2^m. Every nonzero vector's sign is the sign of its rightmost coefficient: its leading term dominates the earlier powers and total CRT perturbation. The rightmost coefficient of a single cell is +1, which by induction licenses using signed Pascal differences throughout the absolute triangle. Distinct cells have distinct supports. All heights are Q-divisible and invariant under translation.

At p_t the first support index i in priority t is unique. For Y=Σ_i a_i h_i≠0, the valuation and normalized first digit are exactly
```
v_(p_t)(Y)=1+r_t(i),       Y / p_t^v ≡ a_i (mod p_t).
```
The remaining terms vanish one digit higher, and |a_i|≤2^m so this digit recovers the signed coefficient uniquely. The orders cover every support index because the support lies in the selected m-subset. Absent indices are precisely those never read, so the marked bank inverts the stencil. The same argument covers every zero-sum stencil supported there with integer ℓ1 norm ≤2^m.

## 3. The unit digit is indispensable

For any consecutive three selected primes write their two gaps as g₀,g₁ and their second difference as D=g₁−g₀. The actual differences between cells g₁−g₀ and D−g₀ have coefficient triples (1,−2,1) and (2,−3,1). They are different positive values with exactly the same valuation at every marked prime: they have the same support and all nonzero coefficients are units. Any marked order favoring the middle distinguishes −2 from −3 in the normalized digit. No combination of these valuation-only reads can replace that digit. Forgetting which order belongs to which prime would also lose the coefficient address.

Concrete finite host test: for K=32 and triples take XOR masks 0,31,11,21,6,24. The middle four masks are the four coordinate rows of the five two-element subsets encoded by 3,5,6,9,10; equal weight gives both unequal pairs on distinct positions, and the constant masks give equal pairs. Assign marks 37,41,43,47,53,59, respectively. Exact BigInt replay checked all 4,960 host triples, 29,760 marked readings, including the valuation collision and recovery of the middle coefficient. This is a finite CRT replay, **not** an assertion that K=32 suffices for the consecutive-prime theorem.

Scope: this rules out universal endpoint-only or valuation-only descriptions of late positive patch data without extra hypotheses. It does not produce or control any failure at the leading wall from prime 2. Likewise, the address and signed unit read are local structure, not a global Frobenius transport or an absolute-shtuka gluing theorem.
