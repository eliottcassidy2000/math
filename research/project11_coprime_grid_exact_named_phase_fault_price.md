# Exact fault price of one named phase on a coprime Frobenius grid

**PROVED for a supplied axis-only affine grid.** The [Singer named-phase price](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3b8595e69397d27fc1e6bf962853db67b29c33a8/notes/project11-singer-named-phase-and-elliptic-fault-frontier.md) counts all lines that miss the target. The [coprime-grid result](https://github.com/eliottcassidy2000/math/blob/2689a83306b8571e1bc69fb45874bce01a980039/research/project11_coprime_frobenius_grid_exact_erasure_and_affine_ratio_test.md) shows when every non-axis line meets the grid in at most two points: for example in characteristic two, if one side is two, or for 3-by-4 over every prime field. Here are the sharp named-target prices in those sectors, including with restricted prices.

Let 2<=A<=B be the grid dimensions. All phase evaluations are values of one affine form in the two marked coordinates. Fix target point Z. Use distinct reads only. With f erroneous replies and e erased replies, write b=2f+e. A chosen bank of n points protects the value at Z iff each line missing Z meets the bank in at most D=n−b−1 points. Indeed these are precisely the zero sets of nonconstant affine differences that differ at Z. Constant nonzero differences are supported everywhere and impose only n>b. Two candidate words at distance <=b are confusable by erasing up to e differing positions and assigning at most f residual mismatches to each, so the criterion is sharp.

## Exact unrestricted size

The maximum possible load is AB−B−1, since a non-target row contains B points even on the full board. For 0<=b<=AB−B−1 the minimum is:
```
b=0:                         1
1<=b<=B−2:                   b+2
b>=B−1, A=2:                 b+3
b>=B−1, A>=3:                max(b+3, ceil(((A−1)(b+1)−B)/(A−2))).
```
For the second branch buy b+2 points on the long row through Z. Each line missing Z meets that bank at most once, and any bank with at least two distinct points contains a point other than Z on some target-free line, proving the lower bound b+2. For b>=B−1, a bank with n=b+2 would need all its pairs to lie on lines through Z (otherwise a line missing Z contains a pair). Such a bank lies on a single line through Z and has n<=B, contradiction. Thus n>=b+3 and D>=2.

At D>=2 only non-target **axes** can violate the target-free cap. A largest bank under that cap may contain the full target cross (the union of the target row and column): add a missing arm point and remove one interior point on its constrained axis if necessary. This never reduces size, and the center needs no removal. After the cross, each constrained axis has remaining capacity D−1, on an (A−1)-by-(B−1) grid. Its maximum is (A−1) min(B−1,D−1), by the usual bipartite flow capacity and integrality. Thus the maximum bank size for D>=2 is
```
A+B−1 + (A−1) min(B−1,D−1).
```
The cap is hereditary, so every size up to this maximum is possible. Substituting D=n−b−1 gives the formula (and n<=AB). The A=2 branch uses only b<=B−1.

For the 2-by-3 model the named prices for b=0,1,2 are **1,3,5**, versus **3,4,6** for full recovery. For the 3-by-4 model the named prices for b=0,…,7 are **1,3,4,6,7,8,10,12**. At high load the named observer can cost exactly as much as full recovery. Direct mask enumeration checked the formula on ten rectangular sizes through 18 sites, treating every axis as a possible line and every nonaxial pair as a line with no third point.

## Restricted or weighted reads

At a proposed n, compute D=n−b−1. If D>=2, choose an integral min-cost bipartite flow of value n, capping every non-target axis at D and leaving the target row and column uncapped. Keep only offered edges. If D=1, purchase the n cheapest available points on one line through Z, minimizing over the target axes and possible non-axis spokes (the latter have at most two sites). If D=0, only a direct target read can work. Minimize over n when read prices are nonnegative and not uniform. A count of a single target evaluation is not an invariant prime-field coefficient or a full descent. None of these bounds makes the actual auxiliary select a grid or supplies a common bounded pivot.
