# Is it cheaper not to use the nested endpoints in the cap-cover bank?

The [variable-cap prime witness cover](gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md) gives 119,743 new witnesses when all intermediate endpoints are forced to belong to the witness path. They are already separately named by the indexed-prefix data. A slightly more permissive question is whether the witness path can skip an intermediate endpoint and still certify every prefix cap. The same exact minimum **119,743** holds for this model on the million-gap panel, but its optimal path skips six of the seven intermediate endpoints.

## Exact rule and optimality

Let the supplied nested prime endpoints have nondecreasing caps B_i. At a current witness prime w, let B(w) be the cap of the first prescribed endpoint *strictly* to its right. Choose the farthest next prime w′ with w′−w≤2B(w), without additionally truncating w′ to that endpoint. One crossing can certify parts of both segments: since the intermediate endpoint is itself a prime, every actual consecutive gap before it contained in [w,w′] has length at most w′−w, and after it the cap cannot decrease. This is a sufficient **edge-local witness rule**, not the only possible inference using the separately supplied endpoint primes.

The right reach w+2B(w) is increasing, so the usual farthest-reach induction works even across boundaries. At step j the greedy witness is at least as far right as any witness at that step in another valid path; any remaining endpoint is eventually hit or passed. Restrict reach to the final endpoint. Thus the count is minimal for this more permissive edge-local rule.

With the actual 1,048,576-gap prime list, starting at index 4009 from prime 3, the crossing intervals in zero-based half-gap endpoint indices are:
```
prescribed endpoint   left witness   right witness
7884                       7881            7888
15395                     15389           15396
61514                     61511           61516
125575                   125569          125578
256613                   256607          256617
518330                   518325          518333
```
Index 30747 is hit exactly. Counting all jumps gives 119,743. Therefore allowing a single verified jump to cross a cap change does not lower the *path count* on this fixture.

**Accounting caveat.** Since the intermediate endpoints themselves are part of the specified prefix metadata, some settings count them as free verified primes. In that setting inserting a known endpoint in a jump does not cost a new prime observation, and a bank may use it as a free vertex. Inserting every preverified endpoint into such a crossing keeps both sub-jumps within their caps, because the caps are nondecreasing. This reduces the free-vertex optimization exactly to the segmented greedy paths. If all eight right endpoints (including the final endpoint) have been preverified, the cost is 119,743−8=119,735 *additional* primality witnesses. If only the seven internal endpoints are preverified, the cost is 119,736. These counts are just the alternative accounting convention, not an improvement in total observations when endpoints also need verification. No conclusion about the minimum combined certificate, true prefix indexing, or a uniform prime gap bound is made.
