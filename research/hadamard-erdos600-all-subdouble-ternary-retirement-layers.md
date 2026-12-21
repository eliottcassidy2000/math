# Every ternary retirement layer below twice the minimum

A retirement is a set R⊂{0,1,2}^d meeting each coordinate line in 0, 2 or 3 cells. Extend [Heraclitus’s third-layer classification](https://github.com/eliottcassidy2000/math/blob/0d615aa57986509de91d15372ce16210e440f57e/research/heraclitus-erdos600-third-ternary-retirement-seven-or-fourteen.md).

**The complete size spectrum below 2^(d+1)** consists of
```
k_j=2^(d+1)−2^(d−j),    0≤j≤d.
```
At j=0 the only shape is the binary box. For j≥1, up to coordinate and symbol relabeling, there are precisely two types:
- two binary (d−1)-boxes B,C differing in their coordinate supports at j−1 positions, and third slice B∪C;
- two such boxes differing at j positions, and third slice B△C. This is unavailable at j=d.

The first type has j active coordinates after independent binary-box axes are removed, and the second has j+1. They are consequently distinct. For j=3 these are the two 15/30-cell shapes, with the second requiring d≥4.

## Induction and exact shape

The minimum is 2^d: project onto a used coordinate, take two nonempty slices, and apply the bound 2^(d−1) in each. Equality requires two minimum slices with identical support, by the no-singleton rule. If every coordinate uses just two symbols, each occupied vertex forces its flip in every direction and hence the entire binary box. Otherwise take a coordinate with three nonempty slices. Write h=2^(d−1). By induction every slice larger than h has at least 3h/2 cells (a slice outside the subdouble interval has at least 2h). Since the whole board has fewer than 4h cells, at most one slice is larger than h, and even that slice is smaller than 2h. Call the two minimal slices B,C and the other one A; the latter can also have size h. Induction forces |A|=2h−h/2^(j−1) for some 1≤j≤d.

The vertical condition is B△C⊆A⊆B∪C. If B,C disagree in s supports, their intersection has I=h/2^s points. The size inequalities are
```
2h−2I ≤ 2h−h/2^(j−1) ≤ 2h−I.
```
Hence s=j−1 or j only. In the first case equality forces the union, in the second the symmetric difference. Conversely these are legal in their own slice: on any line two binary boxes contribute two identical pairs, two pairs intersecting in one point, one pair, or nothing; their union and symmetric difference never contribute a singleton. Independent coordinates with identical supports factor out and all remaining coordinates use three symbols.

## Edges and the large-d clone gap

Let e(B)=(d−1)h/2 and e(B∩C)=(d−1−s)I/2. There are sI cross edges between B∖C and C∖B: a cross edge chooses its one differing disagreement coordinate, all other disagreement coordinates must be common, and common-support coordinates vary freely. Each exclusive set also has sI edges to the intersection in its own box. Thus the large slice contributes 2e(B)−e(B∩C)+sI for a union, or 2e(B)−2e(B∩C)−sI for a symmetric difference. Vertical edges contribute 2h+I or 2h−I respectively. Including both small slices gives
```
e_union  = (d/2) k_j + (3j/2)·2^(d−j),
e_xor    = (d/2) k_j.
```
This recovers 3k/7 at j=2 and gives 3k/10 at j=3 as the advantage of union over XOR. In the same clone objective, prioritize excluded symbols on the independent binary axes. For a shape with a active axes the first lex word with fewer than two excluded symbols has index (3^(d−1)−3^a)/2, as in the third-layer proof. This supplies k_j unpenalized clone vertices for d≥max(7,a+3), so the lex rebate is added unchanged to either expression and the margin is exact there. The proof is for the prescribed ternary host, not unrestricted Erdős #600.
