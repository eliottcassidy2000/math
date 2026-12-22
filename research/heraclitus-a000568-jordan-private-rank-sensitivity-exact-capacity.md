# Exact singleton-sensitivity capacity of a valid Jordan partition

This sharpens [Shannon's square-root rank reader](https://github.com/eliottcassidy2000/math/blob/87bbf730588af1346de750cd050f1ed4aaabcadf/research/shannon-a000568-adaptive-jordan-rank-square-root-reader.md) and Gauss's doubled-even improvement: their private alternatives give lower bounds, but the following theorem also proves exactly how many such alternatives ANY baseline can support. It classifies the minimum-mass equality cases, with a direct mixed-fault lower bound when physical rank-row copies are available.

For a partition lambda of n, put m_k=#blocks of size k and R(k)=sum (lambda_i−k)_+. An internal row k is sensitive if another partition of the same n has identical rank values except at k. Let d be the number of sensitive rows. Then the exact minimum dimension for d sensitive rows is

    n_min(d)=floor((d+1)^2/2), d>=1.

For d=0 take n_min(0)=0. Equivalently, for n≥1 the maximum sensitivity is floor(sqrt(2n+1)−1). This is the **maximum of the singleton-alternative lower bound**, not the exact adaptive query complexity.

## 1. Exact local criterion and half-endpoint charge

Since m_i=R(i−1)−2R(i)+R(i+1), changing only R(k) by a nonzero integer delta changes m_k by −2delta and its neighbors by +delta (there is no actual m_0). Hence the complete test is

    k sensitive iff m_k≥2 OR (m_(k−1)>0 AND m_(k+1)>0),

where m_0 is a virtual positive mark of weight zero. Both directions follow from the second differences: delta=1 splits two k-blocks into k−1,k+1, and delta=−1 merges one adjacent pair into two k-blocks. At k=1 the latter splits a block 2 into two 1s; the former omits the zero block. Nonnegativity forces at least one of the listed conditions for any nonzero delta. Each move preserves total dimension.

Choose exactly one witnessing move type for every sensitive k. If it is a doubled-size witness, charge k to the second copy of size k. If midpoint type, charge (k−1)/2 and (k+1)/2 to the first copies at its endpoints. Each first copy has at most two such neighbors, one on each side in its parity chain, so its total charge is at most its size. Second copies are charged at most once. Let M be the largest occupied block size. Its first copy has no right-hand neighbor at M+2, so loses at least M/2 of possible charge, independently of whether its second copy is used. Therefore

    n ≥ sum_{private k} k + M/2
      ≥ d(d+1)/2+d/2.

The final inequality follows because the d labels are distinct positive integers ≤M. Integer rounding gives floor((d+1)^2/2). This bound crucially retains the terminal unused half slot; without it the naive triangular lower bound is weaker.

For even d=2s, double every even size 2,4,...,2s. All 1,...,2s are sensitive; odd k use adjacent even sizes (including the virtual zero). Mass 2s(s+1) equals the bound. For odd d=2s−1, double every odd size through 2s−1, mass 2s². Also double every even size through 2s−2 and append one size 2s, with the same mass and sensitivity. For larger n pad with singleton blocks; this cannot remove a sensitivity witness.

## 2. Equality rigidity

The above constructions are all equality partitions. If n=floor((d+1)^2/2), the sensitive set must be exactly 1,...,d (an omitted label pushes both its sum and largest label above the lower bound). There is no room for any third copy. Use the charge ledger from Section 1.

For d even the mass bound is an equality before integer rounding, forcing M=d and no unused charge except the top half. Within each parity chain of occupied first copies, a chain's bottom endpoint has unused half its size unless it connects to the virtual zero through size 2; any top endpoint other than M costs a positive half. Thus there is exactly one occupied parity chain, necessarily the even chain 2,4,...,M. All its even sites must be doubled to witness their own sensitivity, since their neighboring odd sizes are absent. This gives the unique even equality partition.

For d odd the mass bound has only half a unit of rounding slack, so M=d or d+1. If M=d+1, the full slack is spent on the top half and the same argument gives the chain of even sizes through d+1. Every even size ≤d must be doubled while the top is single (it is not a sensitive row). If M=d, exactly one half remains beyond the top half. The chain containing the odd top M must start at 1: any odd bottom >1 loses at least 3/2, and any parity break or separate chain incurs a further positive top/bottom charge. The even parity cannot support another nonempty chain within the half-unit slack. Thus there is the full odd chain 1,3,...,d, all doubled because each odd row is sensitive. At d=1 both possibilities are [2] and [1,1]. This proves the classification.

## 3. Noisy adaptive private-alternative bound

On rank rows with distinct physical copies, allow t silent wrong answers and e announced erasures. The common baseline with d=n_max-sensitive rows yields a deterministic worst-case lower bound

    e + (t+1)d + t

for n≥2. Indeed before (t+1)d successful reads, some one of these rows has at most t nonerased answers; all other rows agree with its private alternative and that alternative remains possible under the t-lie allowance. Follow the honest baseline until (t+1)d−1 successful reads, then spend all remaining e erasures. Choose a still deficient private row k, and for the next t successes answer its private alternative (on all other rows answer baseline). Both inputs remain possible: the alternative needs ≤t lies from the first phase, the baseline ≤t lies from the second phase. Thus at least one further success is necessary. If there are not enough fresh copies to execute a continuation, recovery is impossible instead. The argument also holds for worst-case zero-error random queries against online faults. It is not an assertion of expected cost against an oblivious fault distribution.

For n=28 the best singleton capacity is 6 (actual clean minimax is 7 in Shannon's replay), demonstrating that richer alternatives still matter. For fixed t,e, exact robust adaptive complexity remains open beyond this strengthened lower bound and the known O(sqrt(n)) reader. In the independent-register situation, [Gauss's tuple-fault reduction](https://github.com/eliottcassidy2000/math/blob/763407bdc30fc52af3adebcd3188965add2d4e20/research/riemann-jordan-shared-interval-arbitrary-mixed-fault-law.md) prices all required coordinates; here only the precise capacity of one common baseline is asserted.

## Exact checks and three fresh connections

Exhaustive enumeration of all 81,155 partitions of dimensions 1 through 35 reproduced the maximum sensitivity at each n. Separate enumeration of minimum masses for d=1..8 (up to n=40) reproduced exactly two equality shapes for odd d, one for even d.

- [Pythagorean midpoint spectral filter](https://github.com/eliottcassidy2000/math/commit/353fae5cad9e12b77945b202f7248d8c2212f3c2): keeps the exact midpoint and endpoint weights rather than only a norm shadow. Here merging adjacent Ferrers sizes pays the two half-endpoint costs exactly, while the endpoint with no partner yields the rigidity slack.
- [Physical Catalan radial endpoint charging](https://github.com/eliottcassidy2000/math/commit/dea1b3b03a20a8c1ea927f507f4001821bc08780): splitting a shared loss between endpoints improves a coarse global charge. Here the individual half-endpoint ledger converts the triangular lower bound into the exact parity-sensitive capacity.
- [Gilbreath same-parity singleton wheel chain](https://github.com/eliottcassidy2000/math/commit/a24f663c2e9d41f837f3da111db5d6349a20bc24): same-parity integer-lift chains constrain realizable moves beyond aggregate coverage. In this finite partition theorem the *only* saturated carriers are one contiguous occupied parity chain, with odd/even boundary behavior.

This closes a structural lower-bound invariant for marked Jordan data, not the entire adaptive rank-query problem, unmarked A000568 or a prime conjecture.
