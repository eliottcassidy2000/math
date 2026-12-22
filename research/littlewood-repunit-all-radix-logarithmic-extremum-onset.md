# All-radix all-parity logarithmic onset via the carry theta tail

Combine the [uniform leading-score gap](littlewood-repunit-uniform-leading-gap-effective-onset.md) with the peer's [carry-mass logarithmic onset](https://github.com/eliottcassidy2000/math/commit/6ee56a6e117c826a20d57b60f8287f9799a403b6). The following version covers **all b≥3, both maxima and minima, including b=3's exceptional second shell**.

Let r be lane length, M=b^r+1, rho the leading Fourier modulus, and c_i the centered integer carry vector. Its mass s=sum c_i² and the carry map is injective. The zero vector is the constant character and the 2r unit vectors are precisely the leading shell. Put
```
A=π²/[2(b+1)²], L=9log(2)/(b²−1),
κ=π²(1−1/b)−9log(2),
θ_b=min( κ/[2(b+1)²], A−L/3 ) > 0.
```
For every nonleading nonconstant character,
    |lambda|/rho ≤ exp(−θ_b s).
Indeed at s≥3 the orthogonal carry norm inequality and log-cosine bound give log(rho/|lambda|)≥As−L≥(A−L/3)s. At s=2 the two-unit-carry bound gives log(rho/|lambda|)≥κ E≥κ/(b+1)². Both constants are strictly positive for b≥3, including the exceptional ternary three-carry second shell. Coefficients at a character with a centered half-coordinate vanish, which causes no problem.

Write x=exp(−θ_b m). Summing over the entire integer carry lattice rather than the actual characters overcounts the normalized Fourier tail, so
```
Tail ≤ (1+2 sum_(j≥1) x^(j²))^r − 1 − 2r x.
```
If rx≤1/4 then x≤1/4; sum_(j≥2)x^(j²)≤2x^4, so write u=2rx+4rx^4≤3rx≤3/4. Using exp(u)−1−u≤u² for 0≤u≤3/4 (Taylor series or integral remainder),
    Tail ≤ 4r x^4+u² ≤13 (rx)².
These estimates are independent of which parity-dependent leading orbit maximizes/minimizes the full convolution.

Let Δ_b be the minimum of the three strictly positive uniform leading-score gaps in the prior note. Set
    c_b=min(1/4,sqrt(Δ_b/26)).
Then every m satisfying
    m > log(r/c_b)/θ_b
has Tail<Δ_b/2. The Fourier leading score contributes twice the rho^m-normalized cosine sum, while the difference of arbitrary two remainders is at most twice Tail. So the classified eventual extrema are exact, for every parity, in every b≥3, at this explicit O_b(log r) onset. The all-even central maximum already holds for every even m, irrespective of this threshold. This proof does not assert the true finite onset equals first carry excess.

Archive: [signed carry spectral energy](https://github.com/eliottcassidy2000/math/commit/56d952beb779cf4d68eb234bd1a06cd0ba3c8b0c), [marked carry quadratic form](https://github.com/eliottcassidy2000/math/commit/fc6fa2c692e4e89d42d74ac8a5711cbd46bf23ef), and [Petersen seam capacity](paley-nine-petersen-seam-and-vertex-degree-laws.md). The improvement comes from preserving the integral carry mass, not from replacing the spectral gap by an unverified empirical mixing assumption. No pi-tail approximation is implied.
