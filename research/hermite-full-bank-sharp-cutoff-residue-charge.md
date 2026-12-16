# The sharp corner threshold is the residue degree

Improve the [deep-corner criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/59e0a8ef2590e8e25a3540c496c2175e978051cd/research/hermite-full-bank-deep-corner-smith-law.md) for jets of lengths 2≤r≤p. For the full scaled Teichmüller bank over residue field F_(p^f), **k≥f is necessary and sufficient for the bottom-left corner to attain every determinantal minimum in every Fourier block**, at collision depth k=v_p(d)≥1. If k>f, every such minimizing row/column selection is unique. At k=f a tie always occurs. Thus the uniform threshold is the residue degree, not a potentially larger sum of binomial valuations.

## Charge each discarded row to a distinct residue

Use the [first-column theorem](https://github.com/eliottcassidy2000/math/blob/9673338fa23a8a570717126d4cc35cc4a9ea3b4d/research/hermite-full-bank-fourier-first-columns-and-triple-jets.md), with Q=p^f−1, Fourier block n∈[r,r+Q−1], and m_i=n+Qi, i<t, for a t-minor. Write a=r−t and e_i=m_i mod p in [0,p−1]. For e_i<a set h_i=v_p(m_i−e_i). The corner's binomial determinant has valuation exactly c=Σ_(e_i<a) h_i: denominator factorials and Vandermonde factors are units, and each length-a falling factorial hits at most one multiple of p. Each h_i≤f.

For any competing row set J with |J|=t, use a term in its determinant, assigning a distinct row j_i to each column. For j<p the exact entry valuation is 0 when j≤e_i and h_i when j>e_i, by the same falling-factorial formula (where a relevant h_i is defined even if e_i≥a). For the particular columns e_i<a, the term can save h_i from the corner's c *only* when assigned j_i≤e_i<a. Let E be the set of columns where that happens. The row-sum deficit relative to the bottom t rows satisfies
```
D = Σ_(j=a)^(r−1) j − Σ_(j∈J) j
    ≥ Σ_(j∈J, j<a)(a−j) ≥ Σ_(i∈E)(a−e_i).
```
The first inequality pairs inserted below-boundary rows with removed rows at least a. Hence, compared with the corner's total valuation, each determinant term costs at least kD−Σ_(i∈E) h_i. This is nonnegative if k≥f and strictly positive for a nonbottom J if k>f. Cancellation can only increase the competing valuation. In fact an individual block and order needs only k≥max_(e_i<a) ceil(h_i/(a−e_i)), with empty maximum zero. Noninitial columns cannot improve by the first-column theorem; at k>f they are strictly worse because skipping even one column costs Qk>tf≥c (if t=r, c=0). This proves global sufficiency and strict uniqueness.

## A universal test character certifies optimality

Choose the block n=q=p^f, which is in the allowed range, and t=r−1, so a=1. The first t column degrees reduce to 0,−1,…,−(r−2) mod p. Only the first one contributes to c, which is therefore f. Replace the bottom row set {1,…,r−1} with {0,2,…,r−1}, costing one pure separation step. Its binomial determinant is a unit: modulo p the first column is 1 at row zero and zero elsewhere. The remaining minor uses the consecutive rows 2,…,r−1 on distinct residues −1,…,−(r−2), none 0 or 1 since r≤p. Factor the falling factorial of degree two and clear unit row factorials; the resulting Vandermonde is a unit. For r=2 the reduced minor is empty, with determinant 1. This competitor beats the corner when k<f and ties it at k=f. The cutoff is sharp simultaneously for all r in the stated range; there are no shallow exceptions when f=1 since k is at least one. At r=1, the corner already wins at every depth.

The same certificate bounds how much any geometric corner estimate can overpay: each lost p-power in competing binomials must be bought by lowering a *distinct* row. It is not valid to pool the valuations of the entire corner and let one row offset absorb them. For r>p repeated p-divisibilities in a single falling factorial need a different argument; the earlier coarse general theorem remains available.

## Archive transfers

- [Second price of shifted Vandermonde gluing](https://github.com/eliottcassidy2000/math/blob/1f5c4229be71e8166e64543b6f4e9f2b2fad8eac/research/valuation-gluing-second-layout-prime-power.md): separate the price of one move from the total price. The row charge gives the corresponding exact threshold for these marked confluent reads.
- [Joint Kummer/Newton height frame](https://github.com/eliottcassidy2000/math/blob/c32339b42f1c827212b5e5b6be84154a300d83fd/05-knowledge/results/kaczynski_joint_kummer_newton_height_20261212.md): clear only proven factorial units in the same comparison matrix. The restriction r≤p is what makes that operation safe here; the result does not control a global Archimedean norm.
- [Rooted tournament Burnside census](https://github.com/eliottcassidy2000/math/blob/a1e827f618dd6850052af16d097fe3044eed9bb3/04-computation/P7_burnside.py): mark the individual orbit before counting the correction. Here one specified character n=q realizes the sharp global obstruction; unmarked averaging over all characters cannot prove its removal.
