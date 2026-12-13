# Sierpiński: a million-class exclusion for all five smaller candidates

78,557 is Sierpiński by Selfridge's seven-prime cover. [PrimeGrid](https://val2.primegrid.com/forum_thread.php?id=1647) still tracks 21,181, 22,699, 24,737, 55,459 and 67,607. Any finite covering of any of those five by prime divisors would require **at least 1,000,002 distinct primes**. This does not eliminate a candidate.

A usable prime q supplies one congruence class of exponent n modulo d=ord_q(2). Take an inclusion-minimal subcover and a private exponent n₀ of one row. Work modulo the common period, digitized by CRT into ℓ-adic columns. For each ℓ^a exactly dividing d, change one of its a lowest digits to one of its ℓ−1 alternatives, leaving every other digit unchanged. This produces Σ a(ℓ−1) probes outside the private row. A congruence containing two distinct probes would contain n₀: any common lower digit prefix in each affected column also agrees with n₀. Each probe therefore needs a different row. In a cover with s rows every period has weight ω*(d)=Σ a(ℓ−1)≤s−1. See also [Simpson's stronger result for the common period](https://doi.org/10.4064/aa-45-2-145-152).

Every order of weight at most B divides L_B=∏_{ℓ≤B+1 prime}ℓ^floor(B/(ℓ−1)). Thus gcd(k·2^n+1,2^L_B−1)=1 excludes all such divisors simultaneously. For B=1,000,000, these exact gcds are all 1:

| k | n |
|---:|---:|
| 21,181 | 620 |
| 22,699 | 190 |
| 24,737 | 991 |
| 55,459 | 130 |
| 67,607 | 531 |

The [replay](hadamard_sierpinski_cover_budget_replay_20261213.cjs) uses modular powering one prime at a time and does not need to factor the terms. The same witnesses transfer to n+jL_B. [Weil's negative-exponent certificate](https://github.com/eliottcassidy2000/math/commit/21b262a0053e41e80279020b25b5c207f1c2d7af) separately gives the stronger bound 9,587,745 for 21,181.

Control: at (k,n)=(78,557,27), the gcds against 2^d−1 for d=10,18,24,32 are 1. Every order of weight at most 5 divides one of these, by padding with a power of 2 to budget exactly 5. This independently gives the optimality in number of Selfridge's seven divisors.

A separate all-k result, not relying on PrimeGrid's classification: for L=lcm(1,...,256), all 39,278 positive odd k<78,557 have a positive n≤433 with gcd(k·2^n+1,2^L−1)=1, with the latest first escape at k=28,943. Run the replay with --all-k. This excludes covers using only divisors with orders at most 256 for *every* smaller k, and in fact excludes any cover whose period divides L.

A finite-cover lower bound is not a positive-exponent prime witness or a proof that a finite cover exists. Minimality of 78,557 remains open.
