# The exact blocker ceiling for the span-498 mod-seven tent is 151

The [explicit ceiling-151 progression](https://github.com/eliottcassidy2000/math/blob/dbe27d6113a306cecaffebc2d84a7cd645b9753a/research/gilbreath-mod-seven-span-498-blocker-ceiling-151.md) covers all 232 skipped half-offsets while avoiding the 18 marked ones. The [integer-weight certificate](https://github.com/eliottcassidy2000/math/blob/753b5954c20fd9f684e337f87abb3c0cc5cb334b/research/gilbreath-mod-seven-span-498-blocker-exact-149-certificate.js) proves that no ceiling-149 cover exists. Since 149 and 151 are successive primes, the optimal ceiling is **151**. Reflection preserves the ceiling by taking half-offset a to 249−a.

At a vertex of the certificate, some small-prime residues have been selected and R is the residual set of skipped positions. For a nonnegative integer weight vector w on R, any one safe residue of prime p covers weight at most
```
B_p = max_a sum_{x in R, x=a mod p} w[x].
```
If Σ_x w[x] > Σ_p B_p, even allowing overlaps on the right, all of R cannot be covered. This inequality is integer-only and permits omitting arbitrary primes. At internal vertices, branch over every safe residue of the next prime. A prime that was not used in a putative cover can be assigned any safe residue; this cannot destroy coverage or hit a mark. Thus those branches are exhaustive.

Seventy of the 72 prefixes through 17 already have a strict weighted inequality. The two remaining prefixes are (2,2,6,4,3,6) and (2,2,6,4,3,12) in prime order (3,5,7,11,13,17). Branching farther gives 134 certificate leaves in total; the deepest prefix ends at 31. Each leaf has strict gap at least 2 in its displayed integer weights. The checker independently regenerates all safe residues, visits the whole prefix tree, and checks each inequality. A linear solver helped *find* weights but no solver result or floating point tolerance is trusted by the verifier. The absolute minimum uncovered count at ceiling 149 is one: the lower bound follows from the certificate and the upper bound follows by deleting 151 from the explicit progression.

The conclusion is about covering skipped labels using small divisors while preserving marked units. It does not imply that the marked tuple occurs, and does not contradict the separate exclusion through ten trillion.
