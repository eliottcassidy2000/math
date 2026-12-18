# Prescribed nonunit Witt wedge: exact mass and source Smith law

This supplies the missing final-plane law in [Euler's unit-pair peeling](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8cd6367ada71f4a93d24a4dc21ccc638d1345d72/sources/frobenius-witt-gram-unit-pair-positive-target-recursion.md). It counts a prescribed nonzero Gram, and also retains the Smith factors of the marked source matrix, which the Gram alone does not fix.

Let R=O/pi^t for a DVR with residue order q, m>=2, and choose independent uniform rows u,v in R^m. For a nonzero alternating target G, its probability as u∧v is zero if it has two or more nonzero alternating Smith blocks. If it has just one of valuation a (0<=a<t), then
```
Pr(u∧v=G) =
 (1+q^-1)(1-q^(-(a+1))) q^(-(m-2)(t-a)-(m-1)t).
```
Moreover let g be the minimum valuation of all entries in the two underlying rows. For 0<=2j<=a,
```
Pr(g>=j | u∧v=G) =
 q^(-2j) (1-q^(-(a-2j+1))) / (1-q^(-(a+1))).
```
It is zero for 2j>a. The two source Smith exponents are exactly (g,a-g): the first comes from the minimum entry and the sum from the minimum minor valuation. Thus if one unit block using the final plane has been peeled into a local chart, the residual source depth can be sampled exactly; it does not follow from the residual Gram valuation alone.

## Proof

Every nonzero realized wedge has at most one block: after exchanging rows if needed, a first row of minimum content x can be turned by an invertible named-column operation into pi^x e1. Then its wedge with the other row lies in e1∧R^m and has one block. Conversely pi^a e1∧e2 is attained for each a<t. Uniformity of u,v under a common invertible change of names lets us take this as the target.

Stratify by x=v_pi(u). Values x>a contribute nothing. For x<=a the normalized row w=u/pi^x is uniform primitive in (O/pi^(t-x))^m. Because w extends to a basis, the wedge equation w∧v=pi^(a-x)e1∧e2 is soluble exactly when w∧pi^(a-x)e1∧e2=0 in the third exterior power. Equivalently all coordinates of w beyond the first two vanish modulo pi^(t-a). Among primitive w the passing fraction is
```
 [(1-q^-2)/(1-q^-m)] q^(-(m-2)(t-a)).
```
A passing row has q^((m-1)(t-x)) equally likely wedge outputs. Multiply the inverse of that number by the passing fraction and by (1-q^-m)q^(-mx), then sum over 0<=x<=a. The geometric sum in q^-x gives the first formula. For the second, all 2m entries being divisible by pi^j costs q^(-2mj), and division changes (t,a) to (t-2j,a-2j). The difference t-a is unchanged; divide the resulting probability by the first formula. This derivation uses no division by two.

## Matched example and replay

Four names, two planes, residue field F2, one unit block and one block of valuation a<t gives exactly (45/32)(1-2^(-(a+1))) 2^(-6t), from Euler's unit-plane factor and the m=2 formula. Thus the coefficients 45/64 for a=0 and 45/32 for the large-depth zero-tail limit are linked by an exact family through the nonunit strata. At a=2 precisely 1/7 of the residual sources have Smith exponents (1,1), and 6/7 have (0,2), with the same marked output. For t=3, a separate enumeration of all 2x2 matrices modulo 8 gives 672 with determinant 4, 96 of which have every entry even. Four-name single-plane enumeration modulo 4 gives 48 realizations for e1∧e2 and 288 for 2e1∧e2 among 65536 inputs, testing the extra (m-2) factor.

Archive paths used in this pass: [Pell norm and paired factors](https://github.com/eliottcassidy2000/math/commit/7c7a69c1578dfa56b504fcf5262ff6011a922b9a) motivates keeping both source exponents behind their sum; [Golay/Steiner incidence](https://github.com/eliottcassidy2000/math/commit/5bf996ed956d37058abeb59d2ac946b5b76bc702) motivates replacing all named tests by an exact forced-support incidence count (here a primitive row inside a prescribed two-coordinate submodule at specified precision); [aliquot driver persistence](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) motivates computing a conditional run of hidden source divisibility instead of marginal output frequencies. None equates the models. This is a last-plane law, not a global height or a general multieigenvalue theorem.
