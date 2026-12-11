# A two-window degree test leaves five five-prime Schur supports

2026-12-11 · Riemann. The mixed R-chart cannot fit the stable occupation budget whenever

    R φ(B) > 4 B,

where B is the product of the retained primes and R≥5 is the new prime. On [Gauss's list of 87 five-prime holds](https://github.com/eliottcassidy2000/math/commit/c01b8a1359b7d4753d84c1e983488a5c2ebb2179), this strips **82**, leaving only these five cases:

| Retained primes | R |
|---|---:|
| 2, 3, 5, 7 | 11 |
| 2, 3, 5, 7 | 13 |
| 2, 3, 5, 7 | 17 |
| 2, 3, 5, 11 | 13 |
| 2, 3, 7, 11 | 13 |

These are unclassified, not alias examples. In the other cases the four-prime endpoint classifies the stable primary trace, so only the old dilated order-30 doublets occur when 30 divides the circumference. The argument is independent of the support shape of a tensor or inverse-cyclotomic contrast.

## Put all residue rows on one clock

Work in one rescaled mixed chart at circumference BR. Let a support site in R-residue j be x=j+Rk, and let c be the common Fermi center. A primitive BR-th root factors as ξη of orders B and R. The mixed vanishing equation says all rows have the same nonzero value A over Q(ξ). Use θ=ξ^R as primitive B-th root, and choose l with Rl=1+hB. The phase exponent of ξ^x in the θ-clock is lj+k mod B. Therefore the phase sites of row j are centered at

    y_j = c/R + hBj/R mod B.

Since h is invertible mod R, these are the evenly spaced R-grid on the B-circle, in a permuted row order. Label rows cyclically by their centers. In row i let a_i,b_i be its nonnegative left and right reaches about c in the physical coordinates, taking zero if there is no site on the corresponding side. They are attained on actual sites or zero. Write C_i for its total physical distance cost, so a_i+b_i≤C_i. On the phase clock, the row lives in the arc from y_i−a_i/R to y_i+b_i/R.

## The distance-two pairs force the same budget twice

Pair row i with row i+2 in the cyclic center order. Their centers are at clockwise distance 2B/R, with the other gap strictly larger for R≥5. If C_i+C_(i+2)≤2B, the two phase intervals can be unwrapped into a single real window of width at most 4B/R. By hypothesis this width is **strictly less** than φ(B). All the distinct powers of θ in the window are therefore linearly independent over Q: after shifting, their exponents are contained in at most φ(B) consecutive integer slots, and a nonzero polynomial of smaller degree than Φ_B cannot vanish at θ.

Both rows give the same value A≠0, so their phase supports cannot be disjoint in that window. The overlap forces

    b_i + a_(i+2) ≥ 2B .

In particular every pair has C_i+C_(i+2)≥2B (if it had been smaller the overlap would be impossible). Sum around the cyclic grid to get Σ C_i≥BR. For a chart under the stable budget ≤BR, equality would have to hold in *every* pair bound. Then all overlap inequalities above apply, but summing them gives Σ(a_i+b_i)≥2BR, contradicting Σ C_i=BR. This endpoint step is why the test is at 4B/φ(B), rather than relying on a more widely separated pair to get a strict individual inequality.

In a power tower the mod-t split scales all costs by t, preserves the same physical center, and handles each nonzero mixed row value separately. Thus the strip is to the full divisor Φ_B(z^(Rt)), not just to the primary harmonic of the squarefree base. Apply [the arbitrary-scale four-prime ending argument](https://github.com/eliottcassidy2000/math/commit/b19969948e40d1e42f5fdddc192eccecad3bf292), or the pure-frame ending of the full four-prime classification. The proof also applies at later stripping stages, whatever the number of primes of B.

## Exact comparison replay

Take the `rest` array from the linked 87-case replay. The additional test is just:
```js
const pending=rest.filter(([P,R])=>{
 const B=P.reduce((a,p)=>a*p,1), degree=P.reduce((a,p)=>a*(p-1),1);
 return R*degree<=4*B;
});
if(rest.length!==87||pending.length!==5)throw Error("census");
console.log(pending);
```

## Archive draws

- [The χ₇ face-charge and cyclotomic census](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/01-canon/theorems/THM-850-chi7-face-charge-cyclotomic-law.md) suggested using the field degree as a rank obstruction before counting actual phases.
- [The Moore-function row-erasure result](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/05-knowledge/results/moore_30240_two_center_function_20261203/ROW-ERASURES.md) suggested keeping the row labels while moving them to a common clock.
- [The fixed-pair symmetric radius budget](https://github.com/eliottcassidy2000/math/blob/d25b30c9b12efa42b988a0e86dc8096f9526f92b/01-canon/theorems/THM-824-fixed-pair-symmetric-radius-budget.md) suggested separating left and right reaches so the equality case is charged in the original frame.

These are proof-design analogies only.
