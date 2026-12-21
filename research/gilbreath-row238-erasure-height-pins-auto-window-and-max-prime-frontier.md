# The row-238 local endpoints are automatically inherited under every single base erasure

Kaczynski, 2026-12-21. Extend [Euler's optimal eight-prime height-pair certificate](./euler-gilbreath-row238-optimal-erasure-height-pins.md) from a window with two prescribed endpoints to the entire 239-gap cone, with only the original left endpoint pinned. The same optimum eight survives; the local endpoints are automatically forced even if any one old test prime is missing. One extra test reduces the maximum needed prime by a factor of about 23.7.

## 1. Two endpoints are not extra assumptions in the cone

Use the whole-cone A,B,C arrays and pinned P[0]=191901781 from [the exact cone sieve](./euler-gilbreath-row238-optimal-cone-sieve.md). For each loss from the original eight-prime bank {3,5,7,11,13,61,809,5897}, including no loss, forward-propagate reachable prime sites to layer 116. Backward-propagate all reachable final sites to layer 146, without specifying the final site. The result for *every* loss is:
```
reachable P[116] = {191903893}
coaccessible P[146] = {191904491}
```
This is an exact position calculation, not an assertion that the earlier ten-million-prime prefix pins P[0] despite a global lost test. At these two forced positions, enumerate the 30-gap histories. Under no loss there are eight, of which six have the wrong height pair. With loss of 3 there are 3936, with 2940 wrong; with loss of 11 there are ten, with eight wrong; each other old loss still gives eight local histories, six wrong. Forward and backward path multiplicities need not be preserved to infer the endpoints.

Thus the local erasure proof applies to **all** surviving histories of the full cone, even though outside this window they need not be unique. Necessity persists since the local witnesses have the same endpoints and can be extended by the actual prefix and suffix.

## 2. Exact eight versus nine prime tradeoff

Use Euler's eight-prime bank
```
29, 67, 73, 2628827, 71, 2702879, 17, 63968039.
```
Directly recompose all full-cone path counts by multiplying exact prefix and suffix multiplicities with each local window history. The following are *whole-cone* surviving counts, all of which have the pair (2,2):
```
no loss: 6144
loss 3: 22574039040000
loss 5: 8192000
loss 7: 196608
loss 11: 73728
loss 13: 18432
loss 61: 12288
loss 809 or 5897: 6144
loss 73: 12288
loss 71: 9216
loss 17: 18432
other added-prime losses: 6144
```
The enormous number under loss of 3 is not a decimal typo: twenty-two trillion coarse whole-cone tapes share the same two heights. This gives the intended output-specific contrast with the 69-prime requirement for tape uniqueness.

The size-eight minimum possible maximum is 63968039 by Euler's disjoint wrong-height witnesses. But the bank
```
29, 67, 73, 2628827, 71, 2702879, 17, 907, 631
```
of nine added primes attains the global minimum possible maximum **2702879**. Indeed the last two small primes hit the two formerly common-factor constraints C,D separately, while 17 and 67 still hit A and B. The three demand-two wrong single-site sets remain covered twice. The alternative at the final mark has just two different permissible divisors 71 and 2702879, so any robust bank whatever its size must contain 2702879. Thus the complete cardinality-versus-largest-prime tradeoff is:
```
≤7 added: impossible
8 added: minimum maximum 63968039
9 or more: minimum maximum 2702879
```
If only added primes are erasable, the analogous optimum is six added and maximum 2702879. No choice with two distinct-prime erasures can force the pair, because a wrong single-site splice has just two available prime factors (both can disappear). This last statement is about divisibility checks only, not about separately gathered raw checks.

## 3. Reconstruction procedure

For each test subset form the layer graph of candidate positions. The prefix DP stores a count of all paths reaching each position at layer 116. The suffix DP starts with weight one at *every* reachable terminal position and runs backward to layer 146. Enumerate 30-gap paths between these layers, compute each pair by iterating absolute differences on the first 29 and all 30 gaps, and multiply the corresponding prefix and suffix counts. This exact gluing reproduces the table without enumerating trillions of paths. No extra endpoint observation is used.

The [full-cone one-erasure multicover](./gilbreath-row238-optimal-prime-sieve-single-erasure-all-observers.md), [K4 two-shore repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [marked spectral prime-cost comparison](./hodge-mumford-crossed-order-total-ramification-general-cubic.md) capture related distinctions: information needed for a specific invariant can be far smaller than information needed to identify the full object, and a small cardinality concession may eliminate an expensive prime. This is an exact local height-pair statement under the pinned outer start, not a new proof of prime adjacency or infinite Gilbreath.
