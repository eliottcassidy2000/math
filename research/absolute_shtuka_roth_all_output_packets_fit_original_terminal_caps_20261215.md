# All normalized output-digit packets fit the Roth cap by graph pullback

[Kaczynski's first marked carry fits the actual terminal rows](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) by multiplying the unit witness at the outer intersection and then transporting bounded rows. There is a shorter route for **evaluation packets on the Witt graph**: pull the desired read back to the input coordinates *before* multiplying the outer witness. It works at every output digit, for all coefficient orders, without paying the transverse transport toll. It is not a cheaper presentation of the **same ambient polynomial** or a transport of the whole recursion.

## One source lemma: outer multipliers can absorb a bounded input packet

Let P₀ be the powered-head monomial (XY)^(2h) at the released Witt coordinates. Its evaluation is a unit by [M10971:34–44](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10971.lean#L34-L44). As in the source crosswalk above, the end of [M46983:221–276](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M46983.lean#L221-L276) puts it **in the new second-stage intersection**, before inserting into the sum with the inherited first-stage subspace. That stronger membership is essential.

Use the same tightened construction k'=k−d−1, s'=s/4 from the [checked source slack calculation for the marked carry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md). Keep its original point, prime, named factors, and chosen blocker. For a polynomial B in the two input Witt vectors of normalized ordinary weight ≤d, its actual discounted weight is ≤d(1+s)λ because both input slot weights obey the original bound. Then P₀B belongs to the released terminal space: in each outer branch, multiply just the outer multiplier by B. That changes its ordinary budget by at most d<k−k'. The final output fits the same ordinary cap and the released discounted cap because its reserve 3hsλ is at least 3dλ, as checked in the cited source calculation. The tightened relation and earlier null spaces already embed into the released ones. No earlier-stage factor is multiplied, no earlier-stage weight reserve is spent, and no derivative of the relation is taken.

Consequently the value of any such B at the marked input is the ratio of two admitted evaluations, P₀B and P₀. As usual this is a semantic read on the candidate point under the contradiction argument, not a way to find an input evading the terminal vanishing theorem.

## Apply to all named output reads

At depth n put N=p^(n−1), and denote Witt graph substitution by Z=F(X,Y). The coefficient F_i(X,Y) at coordinate i is raw weighted-homogeneous of degree dp^i, assigning weight p^j to an input digit at j. This follows from homogeneity of F and of the Witt coordinate laws; a coefficient in the integer form is fixed. The same input weight bound holds coefficient by coefficient after the path X→(1+[T])X, since multiplication by this parameter-dependent scalar preserves input Witt weight. This identity is on the full graph with all input digits retained.

Therefore for every 0≤i<n, the entire graph-evaluated polynomial
```
F_i((1+[T])X,Y)^(p^(n−1−i))
```
has coefficients of normalized ordinary weight at most d. For **each** coefficient index, admit the corresponding multiple of P₀ using the outer-multiplier lemma. This is one bank at the same chosen point, independent of how many coefficients are requested. The bound is on the graph representatives, not a simultaneous change to the source selector or permission to impose additional branch conditions.

For the first carry it is especially transparent. Set
```
C_F(x,y) = (F(x^p,y^p) − F(x,y)^p)/p mod p
```
using the integral divided expression. The marked higher output minus its two derivative terms, powered to the weight-one chart, equals C_F(x,y)^(p^(n−2)) **on the whole Witt graph**. This is not the result of setting donors to zero: both donor terms were subtracted. Every coefficient of C_F((1+T)x,y)^(p^(n−2)) has weight d, including all nonzero higher orders up to the polynomial's degree. Directly multiply each coefficient by P₀. This recovers Kaczynski's evaluation packet through order d and the higher coefficients by the same original caps without transporting the earlier rows at all.

## Why the sharp transverse toll still matters

The [all-order divided transport](https://github.com/eliottcassidy2000/math/blob/5180cfe988692b7f141be296536dc467646d6144/research/absolute_shtuka_roth_all_order_divided_graph_jets_sharp_bounded_transport_20261215.md) compares the weight of an operator's output against a *discounted ambient input presentation*. That toll is real, and can already be sharp on powers of the output head. Here we start by charging an input-only graph representative at ordinary degree d, then exploit slack in one explicit outer intersection. Thus we may give up an output-coordinate discount to retain a desired read at the point. We do **not** assert that the monic ambient graph output acquires both axis factors in the small-sector computation, that all of its ambient jet coefficients are members, or that a prime-independent integral frame carries these p-dependent marks. The [marked staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) and [coefficient-versus-coordinate descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/coefficient-descent-vs-witt-truncation/README.md) keep those tasks distinct.

**Next test.** Determine whether these input-coordinate read packets for different p can be related with a common marked integral presentation and controlled height, as required by the [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md). The construction here is at each selected prime and pays only the source's local weight caps.
