# Every cyclic window attains its degree bound by adaptive parities

[Cauchy's cyclic ANF](https://github.com/eliottcassidy2000/math/blob/ad7d739872e59adefc3984425b1796174672eefd/research/gilbreath-circular-window-entire-anf-and-first-queries.md) gives necessary moment tests for the first two reads. In fact the relevant moment can be recalculated after *every* query. This closes the adaptive bound for all widths, not just the [width-two and shortest exceptional rings](https://github.com/eliottcassidy2000/math/blob/1110f51121297af1aae7e286cf364eb2c1254620/research/gilbreath-circular-width-two-adaptive-xor-sharp.md).

**Result.** For the n-site cyclic width-w test, 1≤w≤n, the exact adaptive parity depth is n−1 if w is even and (w+1) divides n, and n otherwise. Every query can be a single original coordinate or the XOR of two original coordinates. On cyclic interval tests of arbitrary supplied widths, a dynamic transfer rule executes the n−1 bound in polynomial time whenever the number of accepting assignments is even; if that number is odd the exact depth is n. The positive exceptional rings still need n adaptive *coordinate-only* reads.

## Even-fiber lemma for every Boolean function

On an affine domain with d free binary coordinates z, suppose the number of accepting points is even. Define its first moment vector over F₂ by

    m_i = Σ_{z} z_i F(z).

If d=1, evenness makes the function constant. If d≥2 and some m_i=0, query z_i; otherwise query z_i XOR z_j for any two different free coordinates. In either case the query vector b is nonzero and b·m=0. Exactly b·m is the parity of acceptance in the branch with b·z=1; the even total gives the same for branch zero. Thus the new branch is again an even function in d−1 affine variables. Iterate down to one, choose either assignment for the final free bit, and evaluate without reading it. The process maintains each free variable as one actual representative coordinate by merging two variables when their XOR is queried. It uses only singleton or pair queries. It is a decision algorithm, not a claim that the last coordinate is inferable.

If the initial count is odd, the coefficient of the full squarefree monomial is nonzero, so the standard degree bound for parity decision trees forces depth n. An even count in general only gives an upper bound of n−1, not equality. For uniform cyclic width the [degree computation](https://github.com/eliottcassidy2000/math/blob/f8bcf0489eaedbaf980731ce5bb48e1384e04eae/research/gilbreath-circular-window-parity-degree-and-seam.md) says the even instances have degree exactly n−1, so the bounds meet. This proves sharpness without choosing a special initial parity mask. At an exceptional ring, the first coordinate-only query can be answered 1, leaving the open n−1 path in its full-degree residue class, hence coordinate depth n.

## Polynomial-time execution on arbitrary cyclic arc clauses

Replace all clauses ending at site j by their shortest width ℓ_j (zero if absent), and set W=max ℓ_j. For W=0 the rule is constant. Use states 0,…,W, the capped age of the since-last-one zero run. At a site, bit 1 resets to 0, and bit 0 increments with a cap at W; reject the transition if a present interval of width ℓ_j sees age ≥ℓ_j. Let T_j(b) be its transition matrix over F₂. The trace around the cyclic tape is exactly the acceptance indicator for a fixed word: any accepting word has a 1 and hence a unique cyclic state path, and the all-zero word is rejected. This works as well for clauses wrapping through the designated start of the tape.

At a node of the algorithm, keep a linear order of contiguous blocks. A fixed block stores one completed transfer matrix. A free block has one representative original bit and two matrices M₀,M₁ for its two possible words; fixed sites may be interspersed in the block. Initially every site is one block. To count mod two, use M₀+M₁ for a free block and its known matrix for a fixed block. The trace is the parity of the accepting branch. Its i-th first moment is obtained by substituting M₁ alone for block i. Prefix and suffix products compute all those traces in O(nW³) field operations at one decision step, using naive matrix multiplication.

If a free block has zero moment, read its representative and fix that block. Otherwise choose **consecutive free blocks** in the linear order, with only fixed blocks between them. Let D be the product of the matrices of intervening fixed blocks, and let t be the XOR reply. Merge them into one block represented by the first representative with matrices

    M_b(left) · D · M_(b XOR t)(right), b=0,1.

Contiguity is maintained, as is the exact even-branch invariant. When one free block remains, take its state 0 (without querying) and read off the common answer from the trace. The resulting strategy can be executed in O(n²W³) field operations along a branch; it does not construct an exponential decision tree or enumerate compatible words. The replay includes all short uniform rings through n=8, wider exceptional cases, and arbitrary circular clause charts.

## Archive links

- [Moore branch-ring transfer](https://github.com/eliottcassidy2000/math/blob/103bf24b7942a9fd1e4ce35000c6fa1e6b395d7ab/05-knowledge/results/moore57_fibonacci_triangular_branch_cycles_20261128/README.md) uses trace around a named cyclic register; here that register is updated after each observed parity.
- [Fibonacci-guarded actual prime pulse](https://github.com/eliottcassidy2000/math/blob/77b29549cf5a3e5948af00b58cc9dbf18b7a59a3/research/hadamard_gilbreath_pintz_prime_pulse_fibonacci_defect_20261214.md) distinguishes parity transport from magnitude order. The present observer is legitimate only once its Boolean clauses have been supplied.
- [Unique-channel cancellation and inclusion–exclusion](https://github.com/eliottcassidy2000/math/blob/4e4a143d3420b59d32a4e7f3f1b72eb89db2fac5/07-reflections/the-unique-channel-dvdk-in-lean-and-the-cancellation-inclusion-exclusion-dictionary-boxeph-S229.md) makes the cancellation channel part of the data. Here evenness is not just an obstruction: it is maintained as the constructive invariant.

This resolves the cyclic query-model question, not a cyclic model of the primes or the infinite Gilbreath wall.
