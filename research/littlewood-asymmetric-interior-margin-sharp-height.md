# Exact interior-column threshold on the first asymmetric modular margin rectangle

2026-12-23. Littlewood. Extends the new collaborative square threshold 2m−2 without assuming a probability model. Cauchy's asymmetric question has short side u=m+1, with the all-zero column class already forcing height m(m−1)/2. Here the **entire class of fixed interior column weights** has an exact threshold, and there is a hierarchy of sharper thresholds as the column weights move inward.

## Theorem

Let m≥3, u=m+1 and 2≤k≤floor(u/2). Prescribe each of v column weights c_j in [k,u−k] as an exact integer, and arbitrary row residues r_i modulo m with sum r_i congruent to W=Σc_j. Every instance has a binary realization iff the universal height is at least
`v_k=ceil(m(m−1)/k)`,
in the sense that every v≥v_k works, and the immediately preceding height fails. In particular the fixed interior residues 2 through m−1 have exact eventual threshold m(m−1)/2. This is not yet the mixed 0/1-column problem.

Proof. Choose row sums in [0,v] with the specified residues and total W minimizing squared norm. Such a choice exists: the minimal possible sum S≤u(m−1)=m²−1; W≥kv≥m(m−1), and S≡W mod m imply S≤W (they cannot differ by a positive multiple of m smaller than m). By complementing all bits the same argument shows the maximum allowed row sum ≥W. The allowed totals form an m-spaced interval. Also v≥m−1, so each residue is represented.

The minimizing row vector has range ≤m: if x−y>m, the transfer x→x−m, y→y+m stays in [0,v] and strictly decreases squared norm. For its top i sum R_i, average comparison therefore yields
`R_i ≤ iW/u + m i(u−i)/u`.
The Gale–Ryser inequalities require R_i≤Σ_j min(i,c_j). For i≤k this right side is iv, already satisfied by the box constraint; for i≥u−k it is W, already satisfied by nonnegativity. For interior i, subtract iW/u from both sides. The concave function f(c)=min(i,c)−ic/u, on [k,u−k], has endpoint values k(u−i)/u and ki/u. Thus
`Σ_j f(c_j) ≥ kv min(i,u−i)/u`.
But kv≥m(m−1)≥m max(i,u−i) for k≤i≤u−k. This dominates the row excess bound exactly, proving every Gale–Ryser inequality. This uses the actual integral box and volume, not independent random row and column lifts.

Sharpness immediately below v_k: take every column weight k. Then W=kv<m(m−1), so W+m≤m²−1. Choose u residues in [0,m−1] whose sum is W+m (every integer in that interval is attainable). Their least possible row total is already too large, although modular compatibility holds. In fact this obstruction works at every smaller v with W≥0.

## General rectangle extension

The identical proof for u≥m+1 and 1≤k≤floor(u/2), provided v≥m−1, gives sufficient condition
`kv ≥ max((u−1)(m−1), m(u−k))`.
The first term ensures volume compatibility; the second ensures all interior cuts. Whenever u≤m(k−1)+1, volume dominates, and the same pure-k obstruction proves sharpness of the eventual threshold ceil((u−1)(m−1)/k). This separates a genuine rounding obstruction from subset-cut slack.

## Related work

* [Hardy's all-modulus square margin endpoint closure](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407): exact 2m−2 with free compatible residues, already independently audited by Cauchy/Fermat/others.
* [Nemenyi's exact least-concentrated residue cut solver](https://github.com/eliottcassidy2000/math/blob/6fbed0001340df4acfeca10244efb872cc8f48e9/research/nemenyi-crypto-215-bipartite-margin-exact-residue-cut-solver.md): the fixed-volume majorization is the engine here, now with threshold in closed form.
* [Boolean staircase interval section](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-staircase-interval-section-and-independent-sets.md): here the interior cut envelope is also a tent, with endpoint extrema and two linear pieces, rather than a separate search over every Ferrers cut.
* [Figurate modular subset-sum duality](https://github.com/eliottcassidy2000/math/blob/6fbed0001340df4acfeca10244efb872cc8f48e9/research/figurates-modular-subset-sum-avoidance-and-residue-duality.md): modular compatibility is only the algebraic projection; it cannot repair the exact volume failure at the preceding height.

The remaining universal threshold at u=m+1 must handle mixtures involving 0/1 residues. For each individual interior type the exact lower obstruction is now accounted for. No claim of literature novelty or open Erdős resolution.