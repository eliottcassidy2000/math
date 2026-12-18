# Full pulse enumerators and exact crossing for all dyadic period menus

The [periodic forcing law](https://github.com/eliottcassidy2000/math/blob/6bb363ff11b057f4700845554e9a16f7a1465f58/research/fermat-gilbreath-all-width-periodic-drive-popcount-optimum.md) determines minimum density and counts minimum traces by their exact (1+x)-valuation. The [constant-drive archive](https://github.com/eliottcassidy2000/math/blob/4c4a0b12a8dc85a46e695035be03c7ae0cf8ed52/05-knowledge/results/nemenyi_gilbreath_pascal_prefix_minimum_constant_drive_exact_20261212.md) determines exact first crossing for drive 1. The same half-word recursion gives both the full weight spectrum and exact crossing at *every* height when the drive period is dyadic.

## Weight enumerator

For length Q=2^s and valuation v in [0,Q), write F_(Q,v)(z)=sum_r z^wt(r). Split the two length-h halves of r, h=Q/2. At v>=h they agree and the shorter word has valuation v−h, giving F_(h,v−h)(z²). At v<h their XOR has valuation v. For each 1 in that XOR, the two halves contribute 2z; for each 0 they contribute 1+z². Consequently
```
F_(1,0)(z)=z
F_(Q,v)(z)=(1+z²)^h F_(h,v)(2z/(1+z²))    (v<h)
F_(Q,v)(z)=F_(h,v−h)(z²)                   (v>=h).
```
At m=27 under constant drive, Q=32 and v=4. The weight-2, weight-4 and weight-6 classes contain 64, 2,432 and 56,000 traces. This recursion was compared to all 65,809 nonzero binary words at dyadic lengths through 16, using exact integers.

## Prefix optimization

The same two cases minimize any nonnegative weighted sum of pulse bits: replace paired weights by their **minimum** if v<h, and by their **sum** if v>=h. In the first case an XOR 0 can attain zero cost using two zeros and an XOR 1 places its sole pulse in the cheaper slot. In the second case the copies necessarily pay the sum. Thus the recursion is exact for arbitrary fixed observation weights.

For a prefix of a periodically repeated word the position weights are nonincreasing: they are a full-period count plus one on an initial segment. Each reduced weight vector remains nonincreasing, and a minimum always picks the later half. At exact v this gives a word minimizing **every prefix at once**: its pulses occupy the bit supersets of j=Q−1−v. In particular it is not necessary to round the first crossing to a whole period.

Let m be strip width minus one, M>=2 the initial heavy height, and e a power of two. Choose Q as the least power of two >=m+e. The admissible mask j ranges from m through m+e−1 for nonzero drives of period dividing e; for exact period e>=2 restrict j to m+e/2 through m+e−1. These are the valuation intervals in the periodic forcing law. Writing dep_j(u) for depositing the bits of u in the zero-bit positions of j, the exact worst binary entry is
```
1 + max_j (j + dep_j(M−2)).
```
The canonical prefix minimizer for a maximizing mask attains it. This includes the constant-drive archive as e=1. When m=27 and exact drive period is 8, the first three latest entry times (heights 2,3,4) are 35,64,96. The best mask changes from 34 to 31: the sparsest long-run trace need not give the latest first pulse. The result prices the synthetic drive, not its occurrence on the actual prime boundary.
