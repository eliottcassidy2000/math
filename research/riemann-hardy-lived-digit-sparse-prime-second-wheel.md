# A sharp prime-color second-wheel test with at most p exceptional digits

The [three-color theorem](https://github.com/eliottcassidy2000/math/blob/7b5e7225e3a9010c3b205624815a29789ee98eb3/research/hardy-ternary-histogram-second-wheel-exact-obstruction.md) describes the second wheel for all ternary histograms. There is a direct prime-color extension for arbitrarily long words when at most p digits differ *in residue color* from a distinguished color.

Let p be prime, b≡1 mod p, and the variable upper word have length pR, where R≥1. Fix its exact digit histogram and any lower suffix. After translating the residue colors, let α_j count digits of color j∈{1,…,p−1}, and let d=Σα_j, with 1≤d≤p. The word's possible p lifts of its fixed residue from mod b−1 to mod p(b−1) have equal counts **if and only if**
```
Σ j α_j ≠ 0 mod p.
```
When the weighted sum is zero, the common nontrivial Fourier coefficient C is nonzero. If all α_j<p, its valuation is **v_p(C)=1+v_p(R)**. In the special case that a single nondefault color occurs exactly p times and all others are absent, **v_p(C)=v_p(R)**. Here counts refer to color words; a finer exact histogram contributes the same multiplicity to each color word.

## Fourier norm and the first surviving term

The enumerator for any nontrivial Fourier mode is the coefficient of X^α in
```
F(X)^R,       F(X)=∏_(i in F_p) (1+Σ_(j=1)^(p−1) ζ^(ij) X_j),
```
with ζ a primitive p-th root. The polynomial F has integer coefficients, and all nontrivial characters give the same coefficient by a permutation of the factors. Substituting X_j↦ζ^j X_j preserves F; thus a nonzero coefficient needs weighted degree zero. The fixed suffix only permutes the addresses.

Now restrict coefficient computations to monomials dividing X^α with α_j<p. Since F≡1+ΣX_j^p mod p, every nonconstant such coefficient is divisible by p. Also F has no degree-one terms. Consequently for total degree d≤p every term from binomial(R,l)(F−1)^l with l≥2 is divisible by p^(v_p(R)+2): at most floor(p/2) factors are possible, and v_p(binomial(R,l))≥v_p(R)−v_p(l)=v_p(R) when l≤R and l<p.

The target coefficient of F itself is congruent modulo p² to its coefficient in log F: higher terms in log(1+(F−1)) have p² as a factor in this same box, because their denominators l satisfy l<p. But the root-of-unity sum in log F evaluates exactly:
```
[X^α] log F = (−1)^(d−1) p (d−1)!/∏α_j!
```
when the weighted degree is zero, and is zero otherwise. Under α_j<p and d≤p the displayed quotient is a p-unit. The l=1 term in F^R therefore determines the claimed valuation. For a single color repeated p times the norm reduces to 1−(−X_j)^p in that variable; its target coefficient in the R-th power is ±R. For example, with p=5 and exceptional colors 1,1,3, the coefficient is exactly 10R, so the wheel is never balanced.

The norm here is the determinant of a generic prime-order circulant specialized at its constant color. The known [prime-power circulant support theorem](https://www.recercat.cat/bitstream/handle/2072/378033/1806.05905.pdf?isAllowed=y&sequence=1#page=6) treats the determinant itself. The valuation argument above gives a boundary slice of every power of that cyclic norm. It neither classifies interior histograms nor gives a prime-weighted estimate.
