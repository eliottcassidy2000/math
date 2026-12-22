# Sharp common-odd-prefix capacity of a Collatz join

This extends the displacement-three lift in [Hadamard's six-even-step example](https://github.com/eliottcassidy2000/math/commit/97b83f7be6ddb86a700b677bfccc423b2fc99fed) and the [exact signed-table affine receipts](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640).

For distinct positive integer seeds x,y on the same signed shortcut rail, consider common words that can be prepended to both trajectories, so their new starts reach x,y with *identical* prescribed parity prefixes. If 3 divides either x or y then no common prefix can contain an odd step: backwards even steps multiply by two and cannot remove the obstruction to an odd inverse, which requires 2z≡s mod 3. If neither is divisible by 3, the largest possible number of odd letters in a common prefix is exactly v₃(|x−y|). If this valuation is zero, take the empty prefix.

Necessity: a length L word with o odd steps sends the difference of its two starts to 3^o/2^L times that difference, so 3^o divides x−y.

Sufficiency: suppose the difference is divisible by 3 and both endpoints are prime to 3. Invert one odd step after allowing preceding reverse even doublings. The inverse block sends z to (2^a z−s)/3, a≥1, and corresponds forward to an odd step followed by a−1 even steps. Choose a in {1,2,3,4,5,6} so 2^a x≡s mod 3 but 2^a x≠s mod 9. This is possible since powers of two cycle through all units mod 9. The first congruence also holds for y. Both inverse starts are positive odd integers. Their difference has 3-valuation reduced by exactly one. If a further shared odd step is needed, the new difference is still divisible by 3, so the second congruence ensures both new starts are prime to 3. Iterate. Each odd inverse costs at most six shortcut steps, and no factorization is required to compute the valuation or choose the block. Thus exact capacity is attained with at most 6v₃(|x−y|) prepended steps.

The upper bound does not depend on the table crop. It is a limit on how many shared odd frames a physical join can pass without losing integrality; arbitrarily many common even steps alone are always possible.

For the sample plus-rail pair 121471 and 121468, valuation of the displacement is one. The shared prefix 10 takes 161961 and 161957 to the displayed seeds, respectively. No common prefix with two odd steps exists, regardless of the number of allowed even steps. A shifted family can place this same one-odd lift through different even lengths by the mod-9 condition. None of these assertions assumes or proves a first-descent certificate for the added prefix.

Archive hooks: the signed odd-table carry retains the named vertex, the 3-adic Smith exponent is consumed one digit per common odd inverse, and the linked CRT witness distinguishes a local odd inverse from a whole compatible sequence. This is an exact join transport result, not a proof of global Collatz descent.
