# A spanning dyadic cubic panel with an almost optimal literal repair batch

The [Gray tripod panel](https://github.com/eliottcassidy2000/math/blob/27f75d622e4fbffefc2dcf7a273fccd6dc6167cc/research/gilbreath-aligned-cubic-first-panel-gray-tripods.md) has N+x first comparisons, with N=2^(a+b), x=2^(a−1), a,b≥3. Every series class consists of a core port edge joined to two *identical* Gray arms in neighboring cube fibers. Here is a single final parallel batch using only aligned dyadic cells, **with rereads allowed**.

For a bad syndrome naming an arm pair of length l on each side, take as reference the candidate which blames the middle port edge. Along both arms use the same fiber coordinates, position zero at the hub and l at the port. Changing the suspected error from the middle to the edge at depth d (1≤d≤l) in either arm changes the tape by flipping exactly that arm's vertices at positions d through l. This is the prefix-cut description on the contracted series cycle, lifted to the original panel. All other marked vertices stay as in the reference, up to the common global complement.

Now compare the corresponding positions in the two fibers for each of positions 1 through l. These l comparisons are aligned one-bit strides in the core coordinate. Relative to the reference candidate, their answers are either all zero (middle error) or a terminal string of ones beginning at depth d. This gives the depth, but not yet which arm. In the same final batch, query a shortest path in the left fiber's cube from its hub to its port. There are at most b aligned comparisons. XOR their answers, relative to the reference, to read the hub–port relation: it changes exactly for a fault on the left arm. The right-arm and middle-edge cases therefore decode as well. The entire batch can be selected before any of these replies.

Since l≤floor((2^b−1)/3)+1, this gives the explicit two-batch budget

    N + x + floor((2^b−1)/3) + 1 + b
      = N + x + N/(6x) + O(log N).

Every comparison is an actual aligned Gilbreath cell; in particular no unrestricted comparison is hidden in the hub–port XOR. For N=2^(2m) choose x=2^(m−1) to obtain N+(5/6) sqrt(N)+O(log N). For N=2^(2m+1) use the same x to obtain N+[7/(6 sqrt(2))] sqrt(N)+O(log N). The constants are 0.8333… and 0.82495…, compared with the [clean-stopping unrestricted lower benchmark](https://github.com/eliottcassidy2000/math/blob/688a4b218fe11759d600a9559ff2153a1bf0895c/research/comparison-series-cubic-core-exact-two-batch-budget.md) of sqrt(2/3)=0.81649…. This tightens the dyadic two-batch coefficient below 1 without using the adjacent path first. It does not assert optimality under the dyadic restriction or recover prime-gap heights.
