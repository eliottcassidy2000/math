# A primorial obstruction to periodic cold runs on actual primes

The [weighted cold sign transfer](https://github.com/eliottcassidy2000/math/blob/f93d0e13273da89b06cfba45c9b0fb79bb2e0154/research/gilbreath_cold_sign_truncated_singular_mass_20261214.md) has a large full-period contribution from alternating signs. The same mechanism explains why these words cannot be arbitrarily long at a bounded actual gap: retaining the exact drift, rather than averaging it modulo the wheel, forces a primorial divisor. This complements the [fixed-j count](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md). The conclusion concerns an exact periodic subclass, not all cold runs.

## Any exact period in the gap tape

If the full gaps repeat a fixed period of length ℓ and sum S, every fixed phase of the prime labels is an arithmetic progression of common difference S. If the longest phase contains r labels and the first prime is P, every odd prime q≤r with q<P must divide S: otherwise any q successive labels within that phase cover all q residue classes, forcing a composite label. For an admissible offset word the cutoff q<P is unnecessary. With absolute changes exactly 2 and initial gap g one has S≤ℓg+ℓ(ℓ−1).

For fixed ℓ and actual primes starting at large P, Bertrand's postulate gives g<P, so a phase of size at least P would force the odd primorial below P to divide an integer O_ℓ(P), impossible for large P. The prime number theorem in the form θ(t)~t now gives r≤(1+o(1))log S when S→∞. Thus the number of comparisons is O_ℓ(log P) unconditionally in this subclass, and O_ℓ(log log P) if the **first gap** has a Cramér-scale bound. No hypothesis on later prime gaps is needed beyond exact repetition. A repeat of a signed increment word only produces a gap period if its signed sum is zero; without that, the phase labels are quadratic, not arithmetic. The scope distinction is essential.

## Exact alternating certificate

For alternating signs the full gaps are m−1 and m+1, where m is odd, and S=2m. With L labels and first gap g∈{m−1,m+1}, put a=ceil(L/2), b=floor(L/2). The offsets are the two bands 2mi (0≤i<a) and g+2mi (0≤i<b). For any odd prime q:
 
* If q|m, these bands are two fixed residues and cannot fill q.
* Otherwise normalize by (2m)⁻¹. If q≤a, the first band fills q. If q>L, filling is impossible. In the intervening band a<q≤L, let δ be the least residue of g(2m)⁻¹. Filling occurs exactly when q−b≤δ≤a: the second interval must cover the entire complement [a,q−1] of the first.
 
The last test is geometrically about two intervals on a circle of q addresses. It keeps their relative displacement; counting both lengths alone cannot decide admissibility. It also shows that under full gap cap B, every admissible alternating word has L≤(2+o(1))log B. Conversely take m as the odd primorial through y, and take L=floor(y), so every q≤L divides m and larger q cannot be filled. Choosing the greatest y available through increasing prime cutoffs with m+1≤B, the prime number theorem gives L≥(1−o(1))log B. Determining the leading coefficient inside this interval needs simultaneous control of the intermediate primes, not a larger sign census.

## Checked examples

Scanning odd m<10^6 and both first-gap phases, the largest admissible label counts under caps 10, 100, 1,000, 10,000, 100,000 and 1,000,000 are respectively 8,12,20,20,24,30. The odd primorial through 19 is larger than 10^6, so no missed candidate can reach 37 labels. The first cap with 30 labels is 765,766 in the high-first phase. Cross-checked the circle criterion by explicit residue masks for 19,500 (m, phase, L) cases with m≤501 and 2≤L≤40.

A separate Eratosthenes scan of consecutive primes up to 5,000,000 found five maximal runs of five alternating comparisons starting beyond 100, at 37,853; 1,177,621; 1,540,813; 3,463,573; and 3,979,193. There is no longer one in that finite scan. The short run 5 to 23 illustrates the endpoint exception: a prime may itself equal a forbidden wheel prime. These are comparison runs in the interior, not a proof at the wall starting with 2.
