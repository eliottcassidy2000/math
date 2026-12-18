# One-in-137 first-band escape for every period in a finite range

**PROVED for hypothetical positive cycles** of odd period 100,000≤k≤10^20. With m the minimum odd site and s the number of odd sites at or above 2m,
```text
s > k/137.
```
This combines the [shared-width argument on Banthia's listed periods](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md) with the earlier [finite-period rational certificate](https://github.com/eliottcassidy2000/math/blob/01b5894b635f790dbe5f1419c6f1a1b83087ae83/research/collatz-finite-period-dyadic-band-one-in-250.md). There is no dependence on completeness of the 447-period table, on the stated period-lower-bound input, or on a global logarithmic-form constant. It does not claim there are no cycles in this range.

## Uniform height, including the rational-equality case

Use A,B and the degree-200 log enclosures in the previous certificate. The cycle product implies m≤k/(3Δ) for Δ=h log 2−k log 3>0. If hB≠kA, integer separation gives Δ>log 2/(2B), hence m/k<2B/(3 log 2)<10^20. If hB=kA, write δ=A log 2−B log 3. Here Δ=(k/B)δ, so m≤B/(3δ). The same rational series actually gives m/k<10^20 in this case too: the displayed A and B are coprime, so k≥B, and δ>1/(3·10^20). The equality case otherwise would be precisely where the separation argument breaks.

## All chains pay from one interval

Let G=k−s−1 and let r≤3s+1 be the number of gap chains. Their adjacent original gaps are disjoint and all lie in [m,2m); together they use less than m. The jth gap of each chain uses at least 2·3^j with j starting at zero. Thus lengths ℓ_i sum to G, and Σ_i(3^ℓ_i−1)<m. For integer ℓ≥1 the chord through 45 and 46 is a *global lower bound on integer arguments*:
```text
3^ℓ−1 ≥ 3^45(2ℓ−89)−1.
```
(The interior of that chord has no integer arguments.) Summing and using the budget for r yields
```text
m > 3^45(2k−269s−91)−3s−1.
```
If 137s≤k, the last right hand side exceeds 10^20 k for k≥100,000, contrary to the uniform height bound. The affine constant is retained, not absorbed into an asymptotic term.

### Exact constants

With S=10^100, L2 the lower integer endpoint for S log 2, and Dlo the lower integer endpoint for Sδ from the [previous replay](https://github.com/eliottcassidy2000/math/blob/01b5894b635f790dbe5f1419c6f1a1b83087ae83/research/collatz-finite-period-dyadic-band-one-in-250.md):
```js
const C=10n**20n, P=3n**45n, k0=100000n;
let a=A,b=B; while(b) [a,b]=[b,a%b];
if(a!==1n || !(2n*B*S<3n*C*L2 && S<3n*C*Dlo)) throw Error("height");
const slope=5n*P-3n-137n*C; // multiply inequality by 137
if(slope<=0n || slope*k0<=137n*(91n*P+1n)) throw Error("shape");
```
These finite inequalities complement the per-period budget, which can be stronger when the actual period pair h,k is known.
