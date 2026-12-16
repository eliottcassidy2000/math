# Exact integer diameter of a Gilbreath orientation word

At d+1 labels (the sharp boundary in the [d+2 catalogue theorem](https://github.com/eliottcassidy2000/math/blob/c816b9809f069516b917dfb1e61c0b814eaf5a19/research/gilbreath-sharp-d-plus-two-catalogue-rigidity.md)), every row-uniform strict up/down word is possible. Its **minimum integer diameter** is an exact prefix/suffix-sum calculation. Two extremal consequences:

- The cheapest mixed word has diameter **2^d+d−3**, for every d≥3. The only cheapest patterns, up to reflection, have a single reversal at the deepest comparison.
- Alternating comparison directions uniquely maximize the minimum diameter, up to reflection. The first worst-case diameters for d=2 through 8 are **3, 8, 23, 76, 293, 1308, 6663**.

These are for one selected integer block, not for a demand that every proper subsequence retain a prescribed profile, and not a claim about consecutive primes.

## Reconstruct upward, keeping every row minimum at one

The first positive row consists of d gaps. For a comparison row with next positive row a, its values are its least value plus the prefix sums of a (if increasing), or its least value plus the suffix sums of a (if decreasing). The top singleton and every least value are positive integers: strict comparisons prohibit zero in the next row. The gap diameter is a nonnegative linear function of these d independent minima. Setting them all to one achieves the coordinatewise smallest possibilities in the specified orientations, proving the minimum exactly.

Write each row in sorted increasing order. If two adjacent comparison directions agree, extending a sorted row a of length m applies

    P(a) = (1, 1+a₁, 1+a₁+a₂, …).

If they disagree, it applies

    Q(a) = (1, 1+a_m, 1+a_m+a_(m−1), …).

The first extension (length one to two) is always (1,2). Each next choice is exactly P or Q, and both maps preserve coordinatewise inequalities of sorted lists. Since Q(a)≥P(a) and their inequality is strict somewhere whenever m≥2 and the row is strict, all-Q maximizes the diameter. Any strict difference survives all later steps, at least in the final entry. All-P gives gaps 1,2,4,…,2^(d−1), hence uniform minimum 2^d−1.

## Cheapest reversal

Fix the position of the first Q, at a row of length m within 2≤m≤d−1. The incoming row is the all-P geometric row. The excess at the penultimate entry after Q compared with P is exactly 2^(m−1)−1. To minimize the rest, use P thereafter. Let t=d−m−1. A unit excess at that penultimate entry stays in the last two entries under t repetitions of P, with weights 1 and t (the latter is zero for t=0). The final diameter excess is therefore at least

    (2^(m−1)−1)(t+1) ≥ (m−1)(d−m) ≥ d−2.

If m>2 the first inequality is strict. At m=2 the only original excess is a unit at the penultimate entry, so equality is obtained by P thereafter. Since the first Q going upward switches the two deepest directions, the winning patterns are precisely the two reflected words claimed. For d=3 this gives labels (0,1,4,8) or their reflection. The minimum derivation can be applied to nonconstant words without choosing a geometric base.

## A local certificate for the already known d+2 cutoff

There is also a short alternate rigidity certificate using only earlier positive signed comparisons. At the first proposed reversal r, the first r+2 catalogue labels suffice. Let F be the signed order-r difference on (x₀,…,x_(r−1),x_(r+1)), and G the order-(r−1) difference on (x₁,…,x_(r−2),x_r,x_(r+1)). Then, with n=Δ^(r−1)x₀,

    F = G + (r−1)(x_r−x_(r−1)) − n.

Indeed use the defining difference for F and replace the penultimate point in its upper term. We have G>0 from the selection omitting x_(r−1), while omitting x_(r+1) supplies x_r−x_(r−1)>x_(r−1)−x_(r−2)>n. The last inequality follows by repeatedly bounding a positive higher difference by its right summand. The witness F uses the third deletion, omitting x_r. These are legal individual single deletions, keeping extra tail labels if d>r. Thus F>0 contradicts the first reversal. The diameter result above concerns only one selection, so does not weaken that barrier.
