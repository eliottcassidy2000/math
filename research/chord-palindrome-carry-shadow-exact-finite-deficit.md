# The finite mass deficit of a geometric carry shadow

The [carry ladder](https://github.com/eliottcassidy2000/math/blob/3e967674246b68c9ec2c6745ff0b1fc8544187fd/research/chord-palindrome-macroscopic-geometric-carry-shadow.md) describes one selected side of a dominant pivot. Summing its **corrected** ratios, rather than extrapolating an infinite geometric sequence, gives the finite shadow factor
```
Σ_(j=1)^ℓ 2^(−j)[1−4^(−(ℓ−j+1))]
   = 1 − (3/2)2^(−ℓ) + (1/2)4^(−ℓ).
```
For the actual gaps an error bounded by O(2^(−(ℓ−s))+1/z) must be added, where s is the shorter carry length and z is the stripped-prefix value. In particular the 3/2 is a correction of the explicit model, not a separately resolved second-order asymptotic for actual gaps when the error is larger than 2^(−ℓ).

There is an exact finite replacement when the 3/2 correction is below that error scale. Use the [closed carry coefficient](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md). If g is the main gap, the sum S of the neighboring gaps on the selected side is K_shadow z + C_shadow, where its slope is
```
K_shadow = 2^(a-1) [8·4^b − 12·2^b + 4]       when b>a−1;
K_shadow = 2^b     [8·4^(a−1) − 12·2^(a−1) + 4] when a−1>b.
```
To verify the slope, the j-th shadow term has slope (8·4^(ℓ−j)−2)·2^(d+j), where d=a−1 for the left shadow and d=b for the right (the prefix extension lengths of the ladder proof). Sum the two geometric progressions: the result is 2^d(8·4^ℓ−12·2^ℓ+4). Every extended prefix ends after the original prefix P, so its final bit does not depend on z or on the last bit of P. Therefore C_shadow is a constant determined only by the marked pivot type. Compute it by taking P=10, setting z=0, and subtracting the Hamilton scores of the two shadow endpoints (the sum telescopes). This needs two short score reads rather than listing ℓ individual gaps. For the main gap g=Kz+C+2d_last, retain the final prefix bit separately. These identities allow exact comparison of shadow mass to the main gap even when the naive asymptotic cannot price the last rung.

Consequently for dominant carries with s fixed and z→∞, the ratio S/g approaches one as ℓ grows. Under the cited second-moment sampling, the main gap plus its deterministic shadow accounts for (2+o(1)) times the main gap in probability. This is an ordered local cluster mass, not a count of disjoint large gaps, an assertion about the other side, or new Chan–Pak attainment.
