# Two ordered members turn the projective Frobenius read into a necklace read

The [F₁₆ two-mark effect](https://github.com/eliottcassidy2000/math/blob/a4ed41b3d80a0875227690c7daa0daf1478ef0f0/research/projective_quadratic_frobenius_fixed_density_prefactor_and_five_sets_20261214.md) has an exact fixed-power formula over every finite field. Let σ be q-power on P¹(F_(q^n)). For any a let s=q^g with g=gcd(a,n), and e=n/g, the order of σ^a. Write δ=1 if the characteristic is odd, else 0; put E_s=# roots of λ²−λ+1 in F_s. The numbers of projective **four-set classes** fixed by σ^a, with respectively zero, one, two ordered, or three ordered distinguished members, are
```
F₀=F₁=(s−2+3 b₂+2 b₃)/6,
b₂ = s if 2|e, and δ otherwise,
b₃ = s+1 if 3|e, and E_s otherwise;
F₂ = s−1 if 2|e, and (s−2+δ)/2 otherwise;
F₃ = s−2.
```
Inverting over the divisors of n gives the complete Frobenius cycle census for each marking policy. This is a fixed-count formula for marked geometric subset classes, not a statement about realizability of an absolute shtuka.

## What each mark removes

With no marks the parameter is the cross-ratio modulo its six transforms. A projective Klein four permutes the four members transitively, so one mark does not change the class space. Average over the six transforms composed with σ^a. The identity term fixes s−2 allowed parameters. A transposition or a 3-cycle τ commutes with σ^a, and (τσ^a)^e=τ^e. If the order of τ divides e, semilinear descent gives s+1 fixed projective points (as in the [all-degree coset argument](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md)); remove its fixed points in {0,1,∞}, one for a transposition and zero for a 3-cycle. Otherwise the only candidates are τ-fixed points defined over F_s. These are δ points outside the excluded triple for a transposition, or E_s for a 3-cycle.

Two ordered marks normalize to 0 and ∞; now the only residual projectivity is multiplication. For the two unnamed points the class is their ratio λ∈K^×∖{1} up to inversion, K=F_(q^n). Average over identity and inversion. The first count is s−2. The second counts roots of λ^(q^a+1)=1 except 1, namely gcd(q^n−1,q^a+1)−1. The gcd is s+1 if e is even and gcd(s−1,2) otherwise (use coprimality of a/g and e). This yields F₂. Three ordered marks normalize to ∞,0,1 and leave one unnamed point, giving F₃.

For example, over F₁₆ square Frobenius on unmarked four-sets has one fixed class and one exchanged pair. With two ordered marks it has one fixed class, one 2-cycle and one 4-cycle. Fourth-power Frobenius therefore has two exchanged pairs in the latter read, though zero in the former. Over F₆₄ square Frobenius gives unmarked cycle lengths **1,1,3,6**, while the two-mark chart has **1,3,3,6,6,6,6**.

## General two-mark bank: an affine clock on cyclic addresses

This normalization is not special to four points. For a bank with two ordered members and h unnamed members, identify K^× with Z/L, L=q^n−1, using a generator. The class is an h-subset modulo translations. Frobenius acts on addresses by multiplication by q. To count fixed classes under σ^a, average the fixed-subset polynomials of affine maps x↦q^a x+b over b∈Z/L. Every power is visible without point enumeration: the fixed count of the r-th power of this map is
```
gcd(q^(ar)−1,L)  if this gcd divides b·(1+q^a+⋯+q^(a(r−1))),
0 otherwise.
```
Use ordinary Möbius inversion on these fixed counts to get the cycle polynomial. Thus two marks replace the full projective coset by an exact multiply-and-translate clock; forgetting which two marks were chosen is not justified by the necklace calculation.
