# Full apolar base packing without a nonsplit-coordinate hypothesis

For prime p≡3 mod 4 and d=(p−1)/2, let an order-s binary apolar operator, 3≤s≤(d+1)/2, have at least two distinct projective roots over the algebraic closure. If p≥1024 s²·2^(s/2), its rational evaluation matroid has **floor((p+1)/s) disjoint bases**. If s divides p+1 these partition every ray. This removes the half-exceptional-coordinate assumption in [Kaczynski's full packing criterion](kaczynski_paley_high_degree_apolar_base_packing_low_energy_scan_20261211.md), combining its pole bound with a Walsh bound on the complementary flats. The sole excluded root type is a power of one rational root: for s>1 its physical conference profiles are already impossible, since the root value 0 forces an odd lift of magnitude p and hence a saturated conference-column dot product (least degree one).

Compared with [Shannon's universal greedy low-energy scan](https://github.com/eliottcassidy2000/math/commit/be96a5b26399ad2469cf163ec1fd7ad5bb232c48), full packing improves the energy ball from below 2sp to p(p+1)/floor((p+1)/s)=sp+O_s(1). It is a scan reduction, not a claim that all types outside a shell have been enumerated. Its sufficient threshold grows as 2^(s/2), so it can apply well before the large-prime shell exclusion.

## One flat, two possible kinds of relation

The inverse-system basis has confluent coordinates X^j(Y−ρX)^(d−j), j<m_ρ, over a splitting field; this is the [Hermite basis](riemann_paley_fixed_apolar_degree_eventual_hamming_spheres_20261211.md). Call a coordinate exceptional when its root is nonrational (any j) or when it is a rational root with j>0. All other coordinates are pure powers of distinct rational linear forms. Let X be a set of projective rays whose evaluation rank is r.

* If a relation on X uses some exceptional coordinate, choose such a coordinate and express it using at most r other columns of the restricted evaluation matrix. Thus the relation uses at most r+1 terms. Choose an affine chart avoiding all roots at infinity. After grouping by root and factoring its square-root contribution, the highest surviving inverse power of an exceptional repeated rational root, or the half-pole of a nonrational root, has a pole not shared by terms of another root. For every branch sign choice the pole remains. The branch norm is a nonzero rational function, bounded at infinity, whose pole order is at most s·2^(r+1). Every ray of X aside from the removed roots and infinity is a zero.
* Otherwise every relation is supported on the pure rational powers. If e coordinates are exceptional, the span of X therefore contains the whole e-dimensional exceptional coordinate space. Its projection into the R=s−e rational coordinates has dimension r−e. If R=0 or r−e=0 there is no nonroot ray in a proper flat of this type. Otherwise put the first rational form at infinity so that its evaluation at finite rays is 1. The remaining R−1 entries are quadratic signs of distinct affine factors, up to fixed signs. The allowed relative sign words lie in an affine space of dimension at most r−e−1 and therefore have cardinality M≤2^(r−e−1): project injectively onto a set of that many coordinate positions in dimension. 

For the latter case, take the **indicator of the whole allowed set**, not one pattern at a time. Expand it in normalized Walsh characters on {±1}^(R−1). Its constant term is M/2^(R−1), and by Parseval and Cauchy–Schwarz its coefficient ℓ¹ norm is at most √M. Each nonempty character sum on the finite-field side is at most (R−2)√p by the [squarefree character-sum bound](https://doi.org/10.1073/pnas.34.5.204), before removing the other root rays. Bound the aggregate removal error by removing the roots once from the original indicator, or simply by counting the at most s omitted root rays separately: on the full affine field evaluation at a zero coordinate can be interpreted by independently randomizing that sign, giving nonnegative indicator value there. The Walsh expansion with that convention simply uses χ(0)=0. Thus
    |X| ≤ max{ s·2^(r+1)+s+1,
               p·2^(r−s)+(s−1)2^((r−1)/2)√p+s+1 }.
This is where charging sqrt(M), rather than M, matters.

## Complete packing and exact scan

For r≥s/2 there is no need for this estimate. The vanishing space on X has s−r independent degree-d forms; their common zero divisor has degree at most d−(s−r)+1. Hence |X|≤(p+1)r/s for every such proper rank. There are no loops, since a pure power from one of the two roots is nonzero at any fixed ray.

For 1≤r<s/2, we have 2^(r−s)≤3r/(4s): put k=s−r and use (1+k)2^(−k)≤3/4 for k≥2 (the remaining k=1 case has r≥2). Also (s/r)·2^((r−1−s/2)/2)≤3, since writing a=s/2−r gives the upper bound (2+2a)2^(−(a+1)/2)≤3. The claimed p threshold therefore makes the square-root term at most pr/(8s), the additive s+1 at most pr/(8s), and the whole pole bound at most pr/s. Hence every subset has at most (p+1)r/s rays of rank r. The [matroid base-packing inequality](https://doi.org/10.6028/jres.069b.004) follows with floor((p+1)/s) bases. Any physical conference weight vector must assign energy ≤p(p+1)/floor((p+1)/s) to at least one such basis. Enumerate odd readings in that ball, reconstruct the form uniquely from the basis, and test its rank and full odd-lift energy. No random covering event is required.

The replay checks the stated worst-case inequalities at 4,032 pairs (s,r), using BigInt and squaring exact positive bounds. The proof itself is uniform in s.

```js
const assert=require("node:assert/strict");let count=0;
for(let s=3;s<=128;s++)for(let r=1;2*r<s;r++){
 const S=BigInt(s),R=BigInt(r),P=1024n*S*S*(1n<<BigInt(Math.ceil(s/2))),D=1n<<BigInt(s-r);
 const edge=P*(R*D-S)-(S+1n)*S*D;
 assert.ok(edge>=0n);
 assert.ok(edge*edge>=S*S*D*D*(S-1n)*(S-1n)*(1n<<BigInt(r-1))*P);
 assert.ok(P*R>=S*(S*(1n<<BigInt(r+1))+S+1n));
 count++;
}console.log({count});
```
