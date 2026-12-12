# The CRT phase-bit family attains the one-lie sphere bound

[Hadamard's prime CRT bank family](https://github.com/eliottcassidy2000/math/commit/d10240ec2996fca530e459810d25087eb1220e80) with r independent phase bits has exactly the subcube-membership query dictionary: each raw marked triple count is constant or tests a conjunction of chosen polarities. Conversely choose shifts (1,3) or (2,3) in each requested signed digit and (0,0) in the remaining digits, with the construction's digit scales. This compiles any conjunction; its positive count is known from the number of fixed digits. All the following results are within that family, not the full inverse fiber.

The exact adaptive one-lie cost is r+L, where L is the least nonnegative integer satisfying

    r+L+1 <= 2^L.

Add s for s allowed flagged erasures. This attains the binary sphere bound without granting parity or arbitrary subset queries on the original cube.

## Lower bound

For any q-query zero-error adaptive decision tree with one permitted wrong reply, pad terminal paths to length q if needed and consider only binary answers. For each hidden word, the no-lie transcript and the q transcripts with the single lie at a prescribed time are q+1 distinct transcripts. Distinct valid hidden words must have disjoint transcript sets. Hence 2^r(q+1)<=2^q, equivalent to the inequality with L=q-r. Constant queries can only weaken a protocol; one may treat them as known binary answers with a permitted opposite erroneous symbol. Erasures can all be used initially for the lower bound; retrying handles them for the upper bound.

## Exact tail after the r singleton queries

Read each bit once. The proposed word x still allows one lie; each of its r single-flip neighbors is possible with the lie already spent; no other word is live. More generally let t such neighbors remain. There is time for L further queries if t+L+1<=2^L. The proof is by induction, with t=0 requiring no reads.

A test agreeing with x on a chosen coordinate subset accepts x and any desired subset of b of the t neighbors: require agreement precisely at the remaining neighbors' flip coordinates. Choose b so

    max(0,t+1-2^(L-1)) <= b <= min(t,2^(L-1)-L).

This interval has an integer when t+L+1<=2^L and L>=1; use L<=2^(L-1). A yes leaves x with its lie available and b spent neighbors, so its new state weight b+L fits the inductive L-1 capacity. A no uses x's single lie, leaving x and t-b neighbors all with no lies. They can be separated in L-1 ordinary binary comparisons: any subset of the neighboring candidates can be excluded by one subcube test containing x, so partition the candidates as evenly as needed. Their number t-b+1 is at most 2^(L-1). This proves the exact bound. Unexpected integer answers may be mapped to either of the two valid probe outcomes, since such a mapping never increases the lie count.

For instance r=4 takes exactly 7 reads. That is one fewer than the simpler separate full-word verification followed by single-error localization.

## Fixed-bank comparison

For arbitrary k lies and s erasures the nonadaptive cost is exactly r(2k+s+1). A conjunction on j>=1 coordinates distinguishes j*2^(r-j) edges of the r-dimensional hypercube, at most 2^(r-1). Each of the r*2^(r-1) edges must be distinguished by at least 2k+s+1 queries (the usual Hamming-distance criterion); counting proves the bound. Repeat each coordinate test 2k+s+1 times to attain it.
