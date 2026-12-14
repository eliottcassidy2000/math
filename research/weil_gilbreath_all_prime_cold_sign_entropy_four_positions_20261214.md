# A four-position graph gives exponential cold-sign diversity on every prime wheel

The [finite-wheel entropy certificate](https://github.com/eliottcassidy2000/math/blob/a9195a12f84b5133135e849cffe806667901d33f/research/gilbreath_cold_sign_wheel_entropy_two_sided_rational_20261214.md) bounds the number of cold sign words on the 3·5·7·11 wheel but its lower bound does not transfer to all wheels. Here is an explicit lower bound for **all-prime admissibility**: for every m≥1, one common first gap supports at least 2^(m−1) distinct sign words with exactly 4m cold comparisons followed by a first hot half-height 4. In particular the all-wheel language itself has lower exponential growth base 2^(1/4) (also for arbitrary length, by prolonging a shorter completed walk and truncating). This is not a lower bound for words occurring on actual consecutive primes.

## A fixed four-position correction graph

Use correction positions C={0,1,3,4} and a second-order walk
```
(a,b) -> (b, 2b−a+s),    s in {−1,+1}.
```
Start at state (0,1), and require all positions in C. Its first returns consist of the following.

1. The short loop (0,1) → (1,1) → (1,0) → (0,0) → (0,1) has length 4.
2. The other branch passes through (1,3), (3,4), (4,4), (4,3). At (4,3), optionally repeat the internal loop through (3,3), (3,4), (4,4) and back any number t≥0 of times. Then exit via (3,1), (1,0), (0,0), and (0,1). Its length is 8+4t.

Checking the recurrence on this list proves uniqueness of the first-return word at each positive length divisible by four, since no other outgoing edges are available from the listed states. Every composition of m into positive integers therefore gives a distinct sign word of length 4m returning to (0,1), and there are 2^(m−1) of them. Parsing uses actual visits to the hub, so equal lengths or shared suffixes cannot cause ambiguity.

## One arithmetic lift for the whole menu

Let N=4m+3 and P be the product of the odd primes ≤N. Write c_i for the successive correction positions, beginning with c_0=0,c_1=1. After the 4m cold comparisons the last state is again (0,1). Set the final correction position to 6; this changes the correction to the half-gap from 1 to 5. Define the increasing offsets
```
H_i = 2(P i+c_i),   i=0,…,4m+2.
```
Their full gaps are 2(P+c_(i+1)−c_i), positive since the cold velocities are between −2 and 2 and P>2. The first full gap is 2(P+1). Along the cold part successive full gaps differ by ±2; the appended gap changes by +8, giving first hot half-height 4. Thus the entire menu has the same cap 2P+10 and identical phase of the first gap.

At each odd p≤N the linear drift drops out: the offsets lie in 2·{0,1,3,4,6}. Modulo 3 the undoubled set uses only two classes, modulo 5 it misses 2, and for p≥7 its size is smaller than p. The 2-wheel is automatic; p>N sees at most N labels. Hence every member passes every wheel, and even admits the same omitted-residue choice at every odd prime ≤N. By the prime number theorem in its primorial form log P=(1+o(1))4m, so at every sufficiently large cap B one obtains B^(log(2)/4−o(1)) such words of a common length asymptotic to log B. The exponential gap scale is a cost of this common lift; compare [periodic drift forcing](https://github.com/eliottcassidy2000/math/blob/c7b05f3e67a5afa4101e1c8aa8d6723cc54ea5b6/research/gilbreath_periodic_cold_drift_primorial_bound_20261214.md) for a different cap restriction. Long cold runs of other types need not have this cost.

The [two-residue transition](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) supplied the state variable; the [power-of-two slope grammar](https://github.com/eliottcassidy2000/math/blob/c63a3472865f403c8a4c040741ccbcbd961ad634/05-knowledge/results/square_sum_spectrum_overnight_20261031d/POWER_TWO_SLOPES.md) suggested parsing changes by exact return blocks rather than unrestricted binary words; [the sparse predecessor primorial lift](https://github.com/eliottcassidy2000/math/blob/108e7247ea869a3e1f8c37e5d7e49b1d5b58b5f8/research/heraclitus_gilbreath_sparse_dyadic_predecessor_delay_admissible_exact_primorial_20261214.md) supplied the separation between a bounded correction mask and the actual large baseline. The [averaged sieve weights](https://github.com/eliottcassidy2000/math/blob/038db7bb4ec1e63fc83f69ddb8535a63ae6740c7/research/weil_gilbreath_exact_cold_word_averaged_singular_series_20261214.md) still depend on the marked initial-gap range; this construction does not lower-bound prime frequencies there.
