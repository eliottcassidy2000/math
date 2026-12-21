# Two-column nonzero literal height at every overlap defect

The [one-hole divisor census](https://github.com/eliottcassidy2000/math/blob/5433ee60c6722275d0467236a0be7dc684ebacd7/research/erdos-gilbreath-two-column-one-hole-all-widths.md) and [path-tensor minimum defect law](https://github.com/eliottcassidy2000/math/blob/747b617eb79ee92d1ba6cd94e5588e52d8fef1ad/research/littlewood-gilbreath-two-column-defect-path-tensor.md) concern how many cells can be used. The nonzero literal-height constraint can instead be counted exactly for **every defect** once L observed consecutive indices use k distinct levels with k<L≤2k and L≥4. Put q=2k−L. The answer is
```
binom(L+1,q) − Z(L,L−k).
```
Here Z(L,r) counts the length-L prefixes of eight periodic tapes with exactly r rises 01: the two constants, the two alternating phases, and the four rotations of repeated 0011. The eight-tape list is exact, not a bound on the correction.

## Column spacing collapses even with many holes

There is at least one old level used in both columns, since L>k. Normalize by the positive difference in affine slopes. Such a shared level forces integral column separation d; each old level occurs at an integer site in at least one column, so all can be taken integral after translation. A shared level also gives d<L. Write a_i=i−d b_i for binary column labels b, and g for the gcd of all differences among observed levels. The normalized third row has entries (d/g) times the literal binary third row of b, by the [binary cancellation identity](https://github.com/eliottcassidy2000/math/blob/771f1b630a9e30f100b9d0b35d548177e82f97e0/research/shannon-gilbreath-two-shore-exact-binary-depth-three-language.md). This uses absolute second curvatures after the affine background cancels; they are not second differences of a potentially nonmonotone residual taken in isolation. Nonzero binary height implies d=g. Every residue modulo d occurs among the consecutive observed sites and so among the representatives a_i. If d>1 this contradicts g=d. Hence d=1.

## The defect is a rise count

At d=1 the old levels a_i=i−b_i are nondecreasing, and the increment is zero exactly at a rise 01 of b. Thus the number of distinct old levels is k=L−r, where r counts rises. Every such tape is a marked chart; there is no free choice of A once b is given. Conversely, if b has any equal neighboring bits then the old level increment there is one, so g=1. Fully alternating b gives zero third row. Thus precisely the tapes whose third row is nonzero qualify.

Adjoin a leading 1 and a trailing 0 to b. This creates no new rises. The extended tape has exactly r rises and r+1 falls, so it is uniquely determined by choosing 2r+1 transition edges among L+1. This counts binom(L+1,2r+1)=binom(L+1,q). The literal third row is zero exactly when each four-bit window has even parity. Its first four bits then have even parity and the whole tape repeats them, yielding the eight listed prefixes. Subtract the ones with r rises. In particular q=1 and L≥5 gives L−1=2(k−1), since only the two alternating phases have that many rises among the eight zero-row tapes. For k=5 and L=8 (two defects), the count is 35: exactly one of the eight zero-row tapes, 10101010, has three rises.

The tensor coordinates retained in this count are the column switches and the two endpoint boundary labels. The classification concerns exact integer heights in the affine carrier; it does not assert unconditional prime realization or establish the Gilbreath leading column.
