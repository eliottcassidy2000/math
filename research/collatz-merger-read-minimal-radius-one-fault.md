# The minimal reading radius often has room for one wrong table report

Compare odd orders m and m+g for fixed even g>0; this includes the [actual Collatz merger progressions](https://github.com/eliottcassidy2000/math/blob/1685f279ef2617687979afad9c3f428eda292b98/research/collatz-actual-mergers-density-one-parity-crop-gap.md) at g=12. Take R=ceil(sqrt(m)), and allow both physical cells (i,j) and (j,i) as distinct reports. For all large m, every cell at radius R wraps at most once. If the low precision b satisfies 2^b not dividing g, its report distinguishes the two orders exactly when ij≥m, even if it wraps both. Put D=R²−m, so 0≤D≤2R−2. The exact number of distinguishing physical cells at this radius is
```
1                 if D < R,
3                 if R ≤ D < 2R−1.
```
Indeed write the two coordinates as R−a,R−b. Deficit zero occurs just at the corner (R,R), the next possible deficit is R at the two adjacent cells, and every other cell has deficit at least 2R−1. The latter follows by monotonicity: outside those three coordinates the largest possible product is at most max(R(R−2),(R−1)²)=(R−1)².

Thus radius R can correct one arbitrary bad report iff D≥R, or one can also trade its distance three for two erasures. If D<R, radius R+1 suffices: the new top corner and its two neighbors have products at least m. Therefore **one-error radius is exactly R or R+1**, with the stated criterion, for the three-low-bit read at gap 12. This is an exact finite result on distinct physical cells, not an asymptotic runtime or a Collatz proof.

In any fixed positive-density arithmetic progression of odd m, D≥R holds for asymptotically half the m. Each square shell has 2R−1 integers and its lower subinterval D≥R has R−1; progression counts in each differ from the expected interval length divided by the modulus by O(1). Summing shells gives an O(sqrt X) counting discrepancy. Intersecting with the concurrent density-one obstruction for two low bits preserves this half/half split relative to the progression: three low bits need at most one extra radius unit for one error, whereas a two-low-bit read typically cannot distinguish even once without a growing multiplicative radius penalty. The two transposed cells are separate only in the independent-report error model.
