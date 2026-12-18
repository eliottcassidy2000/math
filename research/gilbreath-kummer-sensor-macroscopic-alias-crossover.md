# The growing Kummer sensor has a finite-alias crossover

[Hadamard's auxiliary-prime sensor](https://github.com/eliottcassidy2000/math/blob/f8da614cd6d4df382662576710fd52f69ed3d66a/research/gilbreath-signed-shell-kummer-auxiliary-sensor.md) sees 1−1/m of the leading signed shell signal for fixed character order m. [Shannon's exact cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/032b1d6a331fc805c2a4650f68e0da6c765f434d/abstract-concepts/gilbreath-kummer-growing-sensor-exact-cutoff.md) eliminates every alias when m exceeds the available exponent range. Between them there is a sharp crossover at m proportional to log X, with each surviving alias contributing a named facet slice.

Use the [exact face pairing](https://github.com/eliottcassidy2000/math/blob/175ee1c4f7978cbf1febfd1f60a582caadf79f05/research/gilbreath-primorial-shell-exact-sign-readout.md). Fix support of size k≥3, containing 3, and a sign pair where the expensive drift population is the cheap population restricted to e_3≥2. Write c for their common physical multiplier after pairing the exponents, a=log 3, T=log X. Use any fixed or shrinking log-width ℓ for which ℓT^η→∞ with the [power-saving exponents](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) of the bulk and the support with 3 removed (take the smaller η). For m coprime to all the support primes, pick any selecting auxiliary prime as in Hadamard's theorem. Its bit reads e_3≡1 mod m. This choice may vary with T.

Let L_m(T) be the fraction of the full sign variation missed by this single bit. The mixture identity makes L_m(T) exactly the fraction of the expensive population satisfying e_3≡1 mod m. Two regimes:

* If m=o(T), then **L_m(T)∼1/m**, even for m→∞. Leave two exponents other than e_3 free and use the [growing-register theorem](https://github.com/eliottcassidy2000/math/blob/42a3d8a58b8fa43750cea98cef1b2ace17a7a024/research/gilbreath-shrinking-shell-growing-exponent-registers.md) on e_3 alone. The shift e_3≥2 only changes which exponent is first in its named residue class. No equidistribution uniform in the size of the auxiliary prime is needed.
* If m/T→ρ∈(0,∞), then
```
T L_m(T) → (k−1) a Σ_(j≥1) (1−jρa)_+^(k−2).
```
Here each j names the actual alias e_3=1+jm; the sum is finite. In particular the missed fraction becomes o(1/T) as ρ approaches or exceeds 1/a, and for any fixed ρ>1/a it is exactly zero for all sufficiently large T.

For the macroscopic formula, fixing e_3=1+jm transforms the alias count into the (k−1)-prime shell of radius R_j=T−log c−(1+jm)a. If 1−jρa is positive, its leading count is ℓT^(k−2)(1−jρa)^(k−2)/((k−2)!∏_(p≠3)log p). If it vanishes, the same uniform error bound with R_{j,+} in place of T, plus O(1) at bounded radius, contributes o(ℓT^(k−2)); if it is negative there are no points. Divide by the bulk count ℓT^(k−1)/((k−1)!∏log p). This gives the formula without swapping two nonuniform limits. At k=3 the crossover is piecewise linear in ρ between the thresholds 1/(j log 3).

**Exact cutoff for a bounded drift population.** The first alias has e_3=1+m and all other exponents at least 1. Thus there are no aliases anywhere at h≤X if
```
log c + (1+m) log 3 + Σ_(p≠3) log p > log X.
```
Conversely, when that inequality fails, the smallest alias actually lies in the cumulative population (although not necessarily in a particular shell). This makes the fixed-face obstruction, crossover, and exact cutoff three separate statements. No bound on the auxiliary prime size or any actual-prime-run assertion is made.
