# Height strengthens the binary–ternary carry bound

The [digit Hall obstruction](./square-sum-carry-free-hall-defect-25-32.md) forces at least 5n/6−O(1) carrying edges, and its matching bound is [sharp in unrestricted finite digit quotients](./square-sum-carry-hall-defect-sharp-all-finite-depths.md). On the actual integer interval a joint height score improves it.

Take n=2^k−1 and a power R of 3 with R≤n<4R/3; put ρ=R/n. A carry-free pair in binary has x+y≤n, since its sum is its XOR. If an endpoint belongs to I=[R/3,R), its ternary digit at place R/3 is nonzero. Every sum in [R,n] has zero in that digit. Thus an edge free of both carries and meeting I has x+y<R. For the score f(x)=x+(n−R)/2·1_{x in I}, every such edge satisfies f(x)+f(y)≤n, even if both endpoints lie in I.

Consider r directed matching edges, with distinct sources and distinct targets. Individual eligibility for the two bases has density e=3/16 among integers, so the normalized full score (divided by n²) on each side is

    e[1/2+ρ(1−ρ)/3] + O(1/n).

The named classes 4 and 25 mod 32, also eligible in base 3, form a set A of density a=1/24. Their targets are limited to eligible class 0 of density 1/48. Hence each shore must omit at least n/48+O(1) labels of A. To maximize the score lost to these mandatory omissions, discard the upper half of A by score. The dividing coordinate may be taken at n/2 up to O(1) labels: below it no score exceeds n/2+(n−R)/2, while above it no score is smaller, since R≥3n/4. The normalized score lost to the forced omissions is therefore at most

    a[3/8+((1−ρ)/2)(ρ−1/2)] + O(1/n).

Beyond that loss each shore omits n/6−r+O(1) labels of score at most n. These sum formulas use only finite periodic residue classes; the errors are uniform in the stated range. Subtract the two omission budgets from the full score and apply the edge score cap rn. The result is

    r/n ≤ 1/6+1/96−(1−ρ)(4ρ+1)/48+O(1/n).

At ρ→3/4 from above this is 5/32+o(1). There are infinitely many such n by density of the irrational rotation k log₃2; the adjustment from 2^k to 2^k−1 does not affect the limit and gives the required upper side. Orienting a spanning path gives a directed matching between two copies of the vertex set after retaining just its carry-free edges. Therefore every such path on this infinite sequence of boards has at least (27/32−o(1))n edges carrying in base 2 or 3. No existence of such paths, or matching sharpness on the restricted integer intervals, is assumed.
