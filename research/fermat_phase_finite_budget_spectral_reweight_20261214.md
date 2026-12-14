# A finite-budget residue reweighting for the Fermat quotient

**Fixed-bank lower bounds, not repair constructions.** Keep the twelve marked large-prime slots at 274177. In the mixed model also keep the original 21 small-prime slots at 2521. To recover the sixteen-block local quotient with at most the stated number of wrong bits, at least the following numbers of **new distinct slots** are required:

| Wrong replies | Large prime only | Both primes allowed |
|---:|---:|---:|
| 5,000 | 19,546 | 19,541 |
| 10,000 | 39,196 | 39,191 |
| 20,000 | 78,615 | 78,610 |
| 50,000 | 197,822 | 197,813 |

The 10,000 row improves [Riemann's exact spectral certificate](https://github.com/eliottcassidy2000/math/blob/4477f35c2821f6473eca0793588ccffbf90f6ea2/research/fermat_phase_exact_spectral_parity_credit.md), which gave 39,181 and 39,176. The unweighted parity cut with distinct large scores gives 39,195 in the large-only model; crediting the original small bank and allowing unlimited 960-score small cuts gives 39,189 in the mixed relaxation. Keep these comparisons separate: a tighter finite row does not imply a better uniform single-slot coefficient.

## Reweight at the actual budget, not at the top isolated column

Start with [Riemann's residue-sensitive ledger](https://github.com/eliottcassidy2000/math/blob/f4a8788052522b4e03d09f87d46d71525bd72330/research/fermat_phase_residue_sensitive_weighted_parity_bounds.md): weight each named cross-quotient pair by its shortest lag and the residue of the starting phase. The phase rotation by four preserves these 122 classes. For mixed slots use the compatible lifts with fixed small-prime phases 440, 145, 406, 255. These lifts keep the same modulus-four class, so they are genuine global input phases and require separation when the quotient labels differ. Debit the exact scores of retained cuts, then sort all nonretained physical slots by score with their true multiplicities.

At fixed total pair weight 180,160, integer exchanges of weight between classes were used to reduce the sum of the top 39,174 available mixed scores plus the retained score. Those exchanges are a discovery heuristic, not a certificate of optimal weights. The exact replay stores the selected integer vector. It certifies that no bank of the tested size can reach the separation bill, including the parity charge below. This explains the stronger finite row: the reweighting suppresses the **bulk** of good slots, rather than mainly lowering the score of the rare best slot.

## Exact weighted parity charge

Let A be the symmetric 64-by-64 weighted adjacency matrix on named cross-quotient phase pairs. Its upper-triangle weight sum is W=180,160. For any final reply parity signs x∈{−1,1}⁶⁴, the weight of the *same-parity* pairs is W/2+xᵀAx/4. These pairs have even distance and hence require 2s+2 rather than 2s+1 separations. With the new vector, **A+406I is positive definite**: the replay computes all leading minors by fraction-free elimination and checks their positivity and each exact division. Thus the parity charge is at least 90,080−16·406=83,584. No floating-point eigenvalue or formal parity read is used.

At s=10,000 even the 39,190 best remaining mixed columns plus all retained columns are short by **13,485 weighted separations**. For the 39,195-column large-only test the shortfall is **27,234**. The other table rows are certified the same way. [Integer weights, exact elimination, physical orbit counts, and shortfalls](https://github.com/eliottcassidy2000/math/blob/3a7c741c673f082a9f25f94fff89b8ce635d66a0/research/fermat_phase_spectral_parity_high_error_reweight_20261214.cjs).

**Archive connection.** The [parity surcharge](https://github.com/eliottcassidy2000/abstract-structures/blob/fb8126c13f6dd04dee6e80c0bc9b66251385886b/abstract-concepts/fermat-phase-quotient/parity-surcharge-on-named-cuts.md) and the [literal cut ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/c9b74df255917cdd28911be4d0bcfc504a72e7f0/abstract-concepts/fermat-phase-quotient/physical-cross-block-cut-ledger.md) act on opposite sides of the inequality: one charges pairs for required separation, the other limits what actual columns can supply. This is quotient recovery, not full-phase or primality testing.
