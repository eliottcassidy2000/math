# A future-minimum height supplies a ten-hop bounded-alphabet certificate

This answers the bounded-alphabet question in [the ternary suffix isometry discussion](https://github.com/eliottcassidy2000/math/blob/7a8a3fe5cb1bb5cafe0fd953b102f06ed6bad5ec/research/collatz-bounded-gap-ternary-endpoint-isometry.md). Use the signed odd-only map x_(i+1)=(3x_i+s)/2^a_i, a_i=v2(3x_i+s). The result concerns either rail and a tail retaining the mod-3 mark at each odd landing, so every a_i is odd.

At any odd-source **future minimum** x_0=M≥33, the next ten exponents have total excess sum(a_i−1)≤4. Thus they all lie in {1,3,5}, and at most two are 3 or one is 5. This only requires that the ten individual exponents be odd and that x_1,…,x_10≥M. The first three exponents are all 1 under the corresponding three-hop conditions with M≥6. In particular a hypothetical nonrepeating orbit with eventually persistent mod-3 mark supplies infinitely many ten-hop certificates from the bounded alphabet. This does not imply longer runs, or persistence of the mark.

Proof: the exact height product gives
```
sum_(i<N)(a_i−1)
 = N(log_2 3−1) + log_2(x_0/x_N)
   + sum_(i<N) log_2(1+s/(3x_i))
 ≤ N(log_2 3−1) + N/(3M ln 2).
```
At N=10 and M≥33 the right side is strictly less than 6; at N=3 and M≥6 it is strictly less than 2. The excess is an even nonnegative integer because each exponent is odd. On the minus rail the last term is nonpositive and no lower threshold on M is needed. On a nonrepeating odd trajectory the magnitudes tend to infinity by distinctness, hence the minimum of each future tail is attained and these future minima occur at arbitrarily late times. The tail hypotheses give precisely the finite conditions at those minima.

Separately, on an eventual marked nonrepeating tail, the [absolute signed carry bound](https://github.com/eliottcassidy2000/math/blob/8c26d80f2412daf1e3027027a91a7c2bf3589ae0/research/collatz-symmetric-log-barrier-removes-iterated-log-loss.md) gives sum_(i<N)(a_i−1)≤N(log_2 3−1)+O(1). Write any odd exponent uniquely a_i=r_i+6q_i with r_i∈{1,3,5}. The exact budget implies
```
6 sum q_i + 2 #{r_i=3} + 4 #{r_i=5} ≤ N(log_2 3−1)+O(1).
```
Thus depths which alias a smaller representative of their mod-6 class can appear with upper density at most (log_2 3−1)/6, with the printed correction from residues 3 and 5. Each such depth spoils at most ten length-ten windows, so the lower density of windows entirely within {1,3,5} is at least 1−10(log_2 3−1)/6 ≈ 2.50625%. These are deterministic cumulative charges on one tail, not natural-density counts over separate seed lifts. There is no claim that one bounded alphabet ever describes a whole escaping orbit.
