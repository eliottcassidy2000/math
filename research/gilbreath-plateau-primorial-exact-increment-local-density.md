# Exact density of the high increment at the Gilbreath plateau fence

The [sharp primorial fence](https://github.com/eliottcassidy2000/math/blob/c26c7fd44f54121faba3860237de907c3bf81a8a/research/gilbreath-plateau-primorial-fence-sharp-admissibility.md) constructs one CRT class for the high increment b of the two-level collar. Here is the full count of allowed classes. Write n for the number of gaps, J for the second high address, q=n−J=L+1, and suppose q>J≥1 as in the plateau family. Fix a to be the product of odd primes through q.

At an odd prime p with q<p≤n+1, put d=p−q. The exact number of residues of b modulo p for which **every** residue of the candidate prime tuple is hit (hence the tuple is obstructed) is
```
F_p = J + (J mod 2)                       if d=1,
F_p = max(J−d+1,0) + 1_(d=J+1)           if d≥2.
```
All b divisible by 3 pass at that prime, and b divisible by 3 is necessary since all three offset parts are nonempty. Other primes dividing a have no restriction, nor does any p>n+1. The exact natural density of admissible positive increments b is therefore
```
(1/3) product_(q<p≤n+1) (1−F_p/p).
```
For the example n=96, J=28 (a width-64 lower plateau with surplus 4 and largest free-bit address), the restricted primes are 71,73,79,83,89,97 and the forbidden counts are 26,24,18,14,8,1.

## Interval geometry and the exceptional endpoint

Normalize by 2a and put c=b/a in F_p. Translate so the terminal interval becomes [0,q−1]. The uncovered interval is G=[−d,−1], the middle interval begins at −J−c and has J positions, and the isolated left site is −J−1−2c.

For d=1, the middle interval covers the sole hole precisely for c in [1−J,0]. The isolated site covers it when 2c=−J. The latter adds one class for odd J and is already counted for even J. For d≥2, full middle coverage occurs exactly for c in [d−J,0], giving max(J−d+1,0) classes. Otherwise the isolated site must fill exactly one hole. The middle interval's overlap with G cannot have two disjoint pieces since J+d<p. Hence the single hole must be an endpoint. Missing the left endpoint requires c=d−J−1 and the isolated-site test gives d=J+1, i.e. p=n+1. Missing the right endpoint requires c=1 and p dividing J+2; this is impossible since p=q+d>J+2. This proves the formula. For p=n+1 the one forbidden class is c=0 (all n+1 offsets become a complete progression).

Direct replay of the per-prime formula matched every n<150 with 1≤J<n/2 and each relevant odd prime. These are exact congruence densities, not densities of collars occurring at consecutive primes.
