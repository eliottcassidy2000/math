# Unequal p-adic fold orders require extra mixed marks

Extend the [independent cube sharp generator count](https://github.com/eliottcassidy2000/math/blob/0844b7b43a4ac0045244fd7cc5a40967d6cebb77/research/independent_fold_cube_sharp_mixed_generator_count_20261214.md) and the [one-prime Witt coordinate repair](https://github.com/eliottcassidy2000/math/blob/1897c032d5f606177ddb142c1a427f6aabf2f4a5/research/rule90_single_prime_chamber_ideal_witt_coordinates_20261214.md). This is the **centered independent model** over Z_(p)[u_1,...,u_d] with coordinate-power lifts, not the dependent physical Gilbreath fan. Directions i have positive multiplicity valuations a_i≥1, possibly different. Put e_i for the Boolean chart bits. The separate marks are p^(a_i)u_i e_i.

**Exact count.** To generate the full edge-compatible algebra from the separate marks under ordinary ring operations and every divided Frobenius, the minimum number of extra marks, even arbitrary nonlinear tuples, is
```
Σ_(S⊆[d], |S|≥2) [max_(i∈S) a_i − min_(i∈S) a_i + 1].
```
Thus at equal valuations the answer is still 2^d−d−1. For two directions of valuations 1 and 2, one missing support needs **two** marks, not one. Unequal depths within the same support constitute independent obstructions.

## 1. The exact jump ideals

A single jump p^a u generates the divided p-repair
```
I_a(u)=(p^(a-j) u^(p^j) : 0≤j≤a).
```
For instance the coefficients of the Witt vector p^a[u] are c_j u^(p^j), where c_j are the Witt coordinates of the integer p^a in W(Z_(p)), with constant ghosts p^a. Recursion gives v_p(c_j)=a−j for j≤a: each earlier contribution p^k c_k^(p^(j−k)) has valuation k+p^(j−k)(a−k)>a for k<j≤a. All later terms are multiples of the last u-generator. This ideal is also stable for divided primes q≠p since their denominators are units and coordinate-power substitution preserves this monomial ideal. The separate marked algebra therefore has the product ideal ∏_(i∈S) I_(a_i)(u_i) as the coefficient ideal of e_S. One can alternatively get the individual generators just by successively dividing the pure monomials at p; the Boolean bit is idempotent.

For the edge-compatible algebra, Boolean inversion gives the coefficient ideal ∩_(i∈S) I_(a_i)(u_i). Its monomial generators are
```
M_(S,t) = p^t · ∏_(i∈S) u_i^(p^max(a_i−t,0)) · e_S,  0≤t≤max a_i on S.
```
The coefficient criterion is immediate by checking each individual monomial ideal at its required p-valuation. The mark with t=0 is already the product of separate generators. Let l=min a_i and h=max a_i on a fixed mixed support. Adjoin M_(S,t) just for l≤t≤h. For every 1≤t≤l, applying δ_p to M_(S,t) gives a unit times M_(S,t−1), because all exponents are multiplied by p and all of them are still on their active p-power staircase. This constructs every smaller t. Hence the displayed count is sufficient.

## 2. Independent lower reads, including at higher powers

For every mixed S and every t∈[l,h], read the coefficient of the precise exponent vector
```
E_i=p^max(a_i−t,0) on i∈S,  E_i=0 elsewhere,
```
on the Boolean support S, divide it by p^t, and reduce mod p. The read is integral because at least one i has a_i≥t and the edge condition there requires valuation t. Each target has an exponent 1, because some a_i≤t. The canonical M_(S,t) reads as that one coordinate; the exponent vectors for fixed S are distinct in the indicated range. Thus the simultaneous read is onto.

The separate product algebra reads zero. To hit this exponent vector, a product over S has at least t cost at one direction attaining the maximum and strictly positive cost at every other direction (each target exponent is smaller than p^(a_i), since t≥1).

More generally, in a product with at least two non-diagonal terms, one factor must supply the distinguished Boolean direction needing t, and any other nonempty Boolean factor contributes at least one, since its exponent in any carried direction cannot exceed the target there. Here the Boolean union is the target support, though a factor may also carry common polynomial exponents outside its Boolean support. The same cost argument still applies. Such products are invisible to the read. A product with exactly one non-diagonal factor can contribute only through the diagonal scalar constant: lowering an active target exponent within that factor raises its necessary valuation above t, and every inactive target exponent is already 1, the minimum for its direction. No exponent outside S can be lowered from zero. Thus ordinary operations create no new read direction.

For divided q, write a tuple as a common part plus its non-diagonal part. Coordinate-power substitution of a monomial, or the pure q-th power of a non-diagonal monomial, cannot hit the target, since at least one exponent is 1. Other multinomial terms in a q-th power have coefficients divisible by q, which cancels the divided denominator but does not erase the extra p-power in the product cost. Terms with a single non-diagonal factor therefore again only multiply the read by a scalar, and terms with at least two remain invisible. This also covers q=p without using a square-zero truncation that would discard the higher-exponent targets. Consequently any proposed extra marks can span at most one read direction apiece; the exact lower bound follows.

The result concerns independent centered directions with unequal divisibility budgets. It neither asserts the same count for actual dependent comparison chambers nor transfers to maximum run lengths in iterated prime differences.
