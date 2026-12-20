# The complete mod-17 rung tree for Fermat square tests

This extends the [two-rung exact disagreement law](https://github.com/eliottcassidy2000/math/blob/c2d8ab7058e64882fe87f6e471d210861e01a1ee/research/heraclitus-fermat-stable-odd-prime-test-disagreement.md) to a growing family of full p-adic trees. Number the standard Fermat rungs by F_n=1+2^(2^n). At a fixed trace depth the tested y is Haar-uniform in Z_17 (the coefficient of the trace parameter is a power of two). Count a rung as passing when y²−F_n is a square in Z_17. The first points of the ladder are F_3,F_4,…; including F_3 here only anchors a period and nothing assumes a factorization of it.

For any k≥0 take **8·17^k consecutive rungs from any n≥3**. Write L=8·17^k and
```
B_k = 8 · Σ_(1≤i≤k, i odd) 17^(k−i).
```
The complete count law is a mixture:
* A set of measure 7/17 passes all L tests.
* A set of measure 8/17 fails all tests.
* The remaining 2/17 consists of the two residue disks y²≡2 mod 17. On them put t=(y²−2)/17. The coordinate t is uniform. If t mod 17 is zero or a nonsquare (conditional measure 9/17), all tests fail. If t mod 17 is a nonzero square (conditional measure 8/17), exactly B_k or B_k+1 pass. The extra one has conditional probability 17/36 for k even and 1/36 for k odd.

In the root disks a full group of 8 gives at most one pass; 136 gives 8 or 9 in the occupied branches; 2312 gives 136 or 137 there. For the infinite suite n≥3, the common all-pass set is already exactly the seven ordinary residue classes. Any adjacent pair n,n+1 detects the same all-pass set: their first occupied root-disk children are different, so at odd valuation one cannot pass both. This is a limitation of the simultaneous local sieve, not a common integer factor trace.

## The full occupied tree

For n≥3 set j=n−3 and A_j=(2^(8·2^j)−1)/17, so F_n=2+17A_j. The unit 2 has order 8 modulo 17, and v_17(2^8−1)=1. Binomial expansion gives
```
v_17(A_j−A_l)=v_17(2^j−2^l).
```
Indeed factor off the smaller 2-power in the numerator and apply the elementary identity v_17((1+17u)^m−1)=1+v_17(m) for 17∤u. The same identity makes the order of 2 modulo 17^(k+1) equal 8·17^k. Thus the A_j of any full period occupy each lift of the eight first residues exactly once modulo 17^(k+1). Their first residues are 15·2^j, precisely the nonzero squares (15=7² mod 17 and 2 generates the order-eight subgroup).

Outside the two root residues, all y²−F_n have the same nonzero reduction. There are seven positive and eight negative unit signs, using Σχ(y²−2)=−1 (count (y−z)(y+z)=2) and the two roots. Within either root disk the map y↦y² is a measure-preserving bijection onto 2+17Z_17, by Hensel and its unit derivative. In coordinate t a rung asks if 17(t−A_j) is square. For unoccupied t mod 17, every such difference has valuation one. Otherwise follow the unique path of t down its occupied tree. At the first differing t digit i≥1, a whole sibling subtree has valuation 1+i, and its unit sign depends only on the two different digits. At odd i (even valuation) precisely eight of the sixteen sibling digits have square leading unit, contributing 8·17^(k−i). At even i none pass. After k+1 matched digits only one rung is left; its argument has the law 17^(k+2)u with u Haar-uniform. The probability of a square leading unit and correct valuation parity is 17/36 when k+2 is even and 1/36 otherwise.

## Finite replay

Computed the A_j by successive squaring of 256 modulo 17^(k+4), and checked the distinct occupied labels modulo 17^(k+1). At k=0 every t mod 17³ was checked, giving passing-count histogram {0:3817,1:1096}; at k=1 every t mod 17⁴ gave {0:44217,8:38080,9:1224}. At k=2, 521 marked t residues checked against all 2312 rungs gave {0:277,136:125,137:119}. The finite replay treats zero in the final residue ring as a square, so terminal frequencies have the obvious finite-depth truncation; the exact Haar law above uses the geometric tail.

The hierarchy is an exact digit-tree analogue of keeping a named branch in a Ferrers diagram: off the inherited root disk the entire mark vector collapses, while inside it the first differing digit controls a full sibling packet. This comparison does not give a bound on integer trace height or show that a Fermat rung is composite.
