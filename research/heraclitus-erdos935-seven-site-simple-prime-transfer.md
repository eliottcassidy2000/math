# A sharp seven-site transfer for Erdős #935(iii)

This sharpens the fixed-width [disjoint-triple transfer](https://github.com/eliottcassidy2000/math/blob/899f5e91b825f34085c522bbd1dfd46ad01efc82/research/erdos935-part-iii-from-powerful-progressions-preprint.md) using two *announced* inputs from the December 14 OpenAI manuscript. Its published [LaTeX source, lines 246–277](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L246-L277) gives both the powerful progression gap in Theorem 1.2(i) and two versions of the singleton bound in (ii). I verified the source statements and the deduction below, not the manuscript's height proof. The [formal-conjectures target](https://github.com/google-deepmind/formal-conjectures/blob/323cdb6a8974a4a44973400c4a503126abad1156/FormalConjectures/ErdosProblems/935.lean) calls “(iii)” the vanishing fraction at fixed width at least three. This is not a closure of (i) or #367.

Let P(t) denote the product of primes dividing t with valuation exactly one. Write χ=5/3−√(5/2), β=1−3/√10, and η=β/[2(1−β)]=(√10−3)/6. Both positive constants below are quoted theorem consequences. For consecutive sites at center N, the sum of the three log P readings is ≥χ log N−O(1). For fixed step d, let S be the product of the distinct singleton primes at the three sites N−d,N,N+d. Dilate all three terms by S². Each becomes powerful since all its singleton primes gain two powers. The gap inequality gives d S² > (N S²)^β/52, hence the sum of the three original log P readings is ≥η log N−O_d(1). This proof allows common factors in the progression, as in the stated theorem.

## The width-seven certificate
Name the seven offsets 0 through 6. Use weight 2/3 on the consecutive triples (0,1,2) and (4,5,6), weight 1/3 on the consecutive triples (1,2,3) and (3,4,5), and weight 1/3 on the stride-three triple (0,3,6). Every site now has total weight exactly one. The simple-prime log sum is therefore ≥(2χ+η/3) log n−O(1), strictly improving the disjoint-triplet exponent 2χ.

Merging the seven terms costs only a constant: any prime at least seven can appear at one site at most, and the smaller primes have bounded exponents in the product of the *singleton probes*. Thus the retained fraction of the whole block is O(n^(−2χ−η/3)). At larger fixed widths k≥7 with k≡1 or 2 mod 3, reserve seven sites for this certificate and use ordinary consecutive triples in the rest. The result is O_k(n^(−χ floor(k/3)−η/3)). No average over n was used.

The exponent at width seven is exact **for these unweighted AP tests**, even if every contained 3-term AP is tested: the nonnegative seven-vector
```
(η/3, η/3, χ−2η/3, η/3, χ−2η/3, η/3, η/3)
```
satisfies all step-one constraints of right side χ and all step-two and -three constraints of right side η, with total 2χ+η/3. It is a certificate about the linear inequalities, not a claim about prime realizability.

If the first site n is divisible by three, the stride-three triple consists of three consecutive multiples of three. Divide them by three and apply the stronger consecutive estimate, losing only constant factors at the prime three. The same width-seven certificate then gives 7χ/3 on that residue class. This improvement and the all-start result inherit the relevant announced preprint statements. The height proof has not been independently verified here.
