# Binary Grassmann circuits alternate at intermediate radical depths

For the image-circuit bank of length m≥3 over F₂, compare the two-plane chart to its complementary chart. Let ΔR_j be **original minus dual** rank of J^j on their modular permutation modules, with J the augmentation ideal from the named returns. Then
```
   ΔR_0=ΔR_1=ΔR_m=0,
   sign ΔR_j = (−1)^(j−1) for 2≤j≤m−1.
```
Consequently the comparison reverses strictly m−3 times as radical depth advances, already over F₂. This is distinct from [Ramanujan's m−2 reversals in the precision of the one full norm](https://github.com/eliottcassidy2000/math/blob/1905576abbcf741257e342fced11d5c75427d843/research/ramanujan_grassmann_binary_circuit_unbounded_precision_reversals_20261214.md). It extends the [three-return middle-image example](https://github.com/eliottcassidy2000/math/blob/7ea33f3ad9dc2ebec6e794d7db51b4050fa0d172/research/grassmann_circuit_radical_filtration_restores_fixed_return_count_20261214.md) to every bank length.

## Change the read by a polynomial substitution

Put C=2^(m−1), G=C−1. Let O(t) be the signed Smith orbit polynomial from Ramanujan, with t^i recording stabilizer size 2^i. The signed augmentation-layer polynomial is
```
    ΔP(z)=(1+z)^m O((1+z)^(-1)),
```
since stabilizer size 2^i means orbit size 2^(m−i), whose modular orbit module has Hilbert polynomial (1+z)^(m−i). The two chart dimensions are identical, so ΔP(1)=0. The generating polynomial whose z^r coefficient is ΔR_(r+1) is −ΔP(z)/(1−z), because image ranks sum the layers from the specified degree onward.

Substitute the published expression for O(t). The result is
```
    C[(1+z−1/C)(1−z)^(m−1) − (−1)^(m−1) z^m]/(1+z)
    − G(1+z)^(m−2).
```
In degree r≤m−1 the z^m summand contributes nothing, so coefficient extraction gives the exact integer difference
```
    ΔR_(r+1)
      = (−1)^r [ C binom(m−1,r) − sum_(i=0)^r binom(m−1,i) ]
        − G binom(m−2,r).
```
In particular r=0 or m−1 gives zero. For 1≤r≤m−2 the bracket is strictly positive, since the partial sum is strictly below C. All odd r therefore give negative coefficients. At even r in the same interval, Pascal's identity rewrites the difference as
```
    C binom(m−2,r−1) + binom(m−2,r) − sum_(i=0)^r binom(m−1,i) > 0.
```
This proves the strict alternating sign rule. All higher radical images vanish. For m=3,4,5 the rank differences excluding the common R_0 are (0,−8,0), (0,−34,10,0) and (0,−104,40,−64,0), respectively. The sign comparison changes even though each individual chart's images are nested.

## Archive transfers

- [Nested tournament spectral/parity clocks](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/chanpak_collatz_nested_spectral_parity_clocks_euclid_20261214.md) motivates two reads from the same finite polynomial: here the reciprocal substitution changes from precision thresholds to augmentation depth.
- [Golden/metallic Jacobian degree census](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/04-computation/jc2_golden_corner_census_and_metallic_stratification.py) distinguishes failure of an outer restriction from the finer intermediate filtration. The exact coefficient formula locates the alternating region rather than just displaying the end ranks.
- [Octahedral quotient script](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/05-knowledge/results/cubic_ogg_cycle_ports_20261130/octahedral.gp) uses a rational coordinate comparison whose numerator and denominator simplify jointly. Here an apparent rational substitution becomes finite because the orbit-size correction is kept before taking the rank tail.

This is a finite marked modular comparison, not an absolute shtuka or a canonical arithmetic frame.
