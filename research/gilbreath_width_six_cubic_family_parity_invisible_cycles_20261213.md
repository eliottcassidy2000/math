# A cubic family of width-six integer cycles invisible to parity

The [cap-eight census](https://github.com/eliottcassidy2000/math/blob/7acd023d7aa9db25566f7bb66eb25ff47cf09c37/research/gilbreath_zero_driver_integer_period_and_sharp_compression_20261213.md) found a unique period-16 neutral orbit there; the [width-four obstruction](https://github.com/eliottcassidy2000/math/blob/1a0bd0db10865f77cda8dc862f9c24d7d272424d/research/gilbreath_width_four_zero_run_no_final_period_doubling_20261213.md) rules out a shorter-width origin for the excess period. Here are infinitely many non-scaling examples, including primitive period-16 orbits of entirely constant parity.

Write the state from the zero boundary outward, so x_1 is constant and x_j updates by |x_j−x_(j−1)|. Choose integers b≥1, c≥2b and 0≤w<b. Put A=3c+2b and start at
```
(A,0,0,A−b,c,w).
```
Then the orbit stays at cap A and has least period 16. These are pairwise distinct orbits up to phase.

## Exact fold

The driver of column six over the first eight steps is the column-five word
```
c, 2c+b, c, 2c+b, 2c, c+b, 2c, c+b.
```
For verification the second column alternates 0,A, the third follows 0,0,A,A, and the fourth follows A−b,A−b,A−b,b. The first five columns have least period eight because of the difference between c and 2c at times zero and four. For any starting w∈[0,2b], the sixth-column successive states are
```
w, c−w, c+b+w, b+w, 2c−w, w, c+b−w, c−b+w, 2b−w.
```
The inequalities c≥2b ensure every displayed sign. Thus the eight-step return reflects [0,2b] about b. A phase w<b gives two distinct return states, so exact period 16. Unlike at width four, none of the unwanted midpoint degeneracies forces the interval to collapse.

For injectivity, A is constant. The first four coordinates return to their marked shape only at times divisible by four, and then determine b. The fifth column alternates c and 2c at successive such times, but A=3c+2b singles out c. Remaining marked phases are time 0 and 8 modulo 16; exactly one sixth coordinate is below b. Thus there are no duplicates. In particular varying c with b=1 yields primitive examples for infinitely many caps. For **constant full parity** take b,c even and w odd less than b, so only the last coordinate is odd and this parity vector is fixed by the binary strip. A primitive example is (16,0,0,14,4,1); no common scaling can explain its hidden phase.

## Counting genuine distinct cycles within a cap

For a supplied cap H, the family contributes exactly
```
sum_{b=1..floor(H/8)} b (floor((H−2b)/3)−2b+1)
  = H³/1152 + O(H²)
```
distinct cycles: c ranges from 2b to floor((H−2b)/3), and w has b choices. The leading term is the integral of b(H−8b)/3 for b between 0 and H/8; floor and end effects are O(H²). This is a cubic **lower bound** on the whole census, not a classification of every period-16 cycle. The known first cap-eight example is b=1,c=2,w=0.

Independently replayed all 1,430 triples b=1,…,10, c=2b,…,3b+18, w=0,…,b−1, checking distinct phases, eighth and sixteenth returns, and deduplication by lexicographically least cyclic state. The clock uses a zero boundary that is prescribed. It does not show that any of these shaped infinite time words is realized along consecutive primes.
