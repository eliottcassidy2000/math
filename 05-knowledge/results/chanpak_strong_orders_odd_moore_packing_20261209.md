# Odd Moore cycles in Chan–Pak: strong orders and the first unavoidable overlap

Here “fully connected” means strongly connected: the undirected graph of every tournament is already complete. An individual directed odd cycle, with all other arcs forgotten, is the degree-two Moore graph \(C_{2j+1}\) for diameter \(j\). In a tournament the atoms are embedded cycles, not just lengths. Two copies are compatible if their vertex sets are disjoint, even when their lengths agree.

## The exact polynomial

For disjoint packs \(\mathcal P\) of nontrivial directed odd cycles, define
\[
P_T(z,\mathbf x)=\sum_{\mathcal P} z^{|\mathcal P|}
   \prod_{v\in V(\mathcal P)}x_v.
\]
The [Grinberg–Stanley identity](https://arxiv.org/abs/2307.05569) gives \(H(T)=P_T(2,\mathbf 1)\). In particular \(1+2c\) is correct exactly when all odd cycles intersect pairwise (or when there are no cycles). If the largest pack has size two, the exact formula is \(1+2c_1+4c_2\). The degree in \(z\) is the maximum number of disjoint cyclic triangles: every directed cycle contains a cyclic triangle on its own support, and triangles are themselves odd cycles. This is a literal Moore-cycle-to-packing dictionary, not a way to choose individual cycles independently.

**Strong components are the components of the cyclic-triangle hypergraph.** If a vertex outside a directed triangle sees both directions to that triangle, it forms a directed triangle with two of its vertices (look for an arc from a vertex it beats to one that beats it around the triangle). Thus any external vertex sees each triangle component uniformly, by propagation across overlapping triangles. Between components all arcs are therefore uniform, and the quotient cannot contain a directed triangle. The quotient is transitive. Conversely a chain of overlapping directed triangles is strongly connected.

It follows that \(P_T\), as a polynomial in the \(x_v\) over \(\mathbb Q(z)\), has one irreducible nonconstant factor per nonsingleton strong component. The factors over different components separate by definition of a disjoint pack. Every factorization of a multiaffine polynomial over a field allocates each variable to only one factor, because degrees add. Normalize the factors to have constant term one. They have no linear or quadratic terms: setting all other variables to zero in the product recovers each factor. Thus every cubic triangle monomial must lie within one factor, which propagates through the whole triangle component. **Strong is irreducibility before evaluating; the integer \(H\) can still be composite after evaluation.**

## Which sizes can carry a fixed count?

Write \(\mathcal S(h)=\{n:\text{a strong tournament on }n\text{ vertices has }H=h\}\) for \(h>1\). A fixed \(h\) cannot occur at arbitrarily large strong order. [Busch, Theorem 1](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) gives \(h\ge 5^{(n-1)/3}\), with sharper exact residue-class minima. Meanwhile \(h\le n!\). Thus an exact target has the finite search window
\[
 \min\{n:n!\ge h\}\le n\le 1+3\log_5 h.
\]
Adding transitive sources/sinks makes total order unbounded but never increases strong order. Without singleton padding, the possible total **active** orders are exactly
\[
 \bigcup_{h_1\cdots h_r=h,\ h_i>1}
       \bigl(\mathcal S(h_1)+\cdots+\mathcal S(h_r)\bigr).
\]
Indeed the strong components are an ordinal join and Hamiltonian paths concatenate independently. In particular the active order is at most \(3\log_3 h\). For each strong component on \(n\ge4\), Busch gives \(H\ge5^{(n-1)/3}>3^{n/3}\); on \(n=3\), \(H=3\). Equality in the active-order bound occurs exactly for an ordinal join of directed triangles, up to singleton padding. This is where the \(3^3=27\) model is extremal: a 27-path tournament can have nine active vertices (three triangles), but strong 27 only occurs on six or seven vertices. The exact active orders for 27 are 6, 7, 8, 9; for 25 they are 6, 7, 8.

Some exact small strong-order results:

| \(h\) | \(\mathcal S(h)\) | Meaning |
|---:|:---:|:---|
| 7, 21 | empty | Also absent without strongness, by factorization (7 is prime, and 21 can only split as \(3\cdot7\)). |
| 23 | 6 | One or two cycles can be packed, depending on the tournament. |
| 25 | 6, 7 | An additional active order 8 is possible via \(5\cdot5\), but is not strong. |
| 27 | 6, 7 | The cubic three-triangle model is not itself strong. |
| 29 | 6, 7 | **Two disjoint odd cycles are compulsory.** |
| 35 | 7 | Two disjoint odd cycles are compulsory here as well. |
| 63 | 8 | The factor 7 cannot be isolated, since neither 7 nor 21 is possible. Every realization has one nonsingleton strong component, and 63 does have a one-cycle-at-a-time realization. |

The exact minima at orders 7, 8, 9 are 25, 45, 75, respectively, by Busch. Every odd 23 through 73 occurs strongly: the 23 and 63 orders are as above; all other odd targets in this interval occur at order seven (25 through 61 and 65 through 73). This is a finite result, not an eventual-coverage proof.

## First compulsory pair and a replayable certificate

Read a mask on the nonconsecutive pairs in lexicographic order, low bit first, with the path \(0\to1\to\cdots\to n-1\) fixed. A 1 reverses the otherwise forward arc. Every tournament has a directed Hamiltonian path, so exhaustive masks in this gauge lose no isomorphism class. The census used the subset/last-vertex recurrence and independently counted odd cycles on the indicated masks, rooting a cycle at its least label.

| \(n\) | mask | \(H\) | counts of individual cycles of sizes \(3,5,7\) | disjoint pairs |
|---:|---:|---:|:---:|---:|
| 6 | 12 | 23 | 6,5,0 | 0 |
| 6 | 25 | 23 | 5,4,0 | 1 |
| 6 | 45 | 29 | 6,6,0 | 1 |
| 6 | 90 | 29 | 6,4,0 | 2 |
| 7 | 51 | 29 | 5,4,1 | 2 |
| 7 | 61 | 49 | 8,14,2 | 0 |
| 7 | 293 | 49 | 7,10,3 | 2 |
| 8 | 2094616 | 63 | 8,17,6 | 0 |

Here is a short self-contained census recipe (Python). For \(H=29\) it returns pair-count sets \(\{1,2\}\) at order six and \(\{2\}\) at order seven. Orders up to five were likewise enumerated; their strong counts are \(\{3\},\{5\},\{9,11,13,15\}\) at orders 3,4,5. Since 29 is prime, a realization with more than one nontrivial strong component is impossible. For all attained odds below 29, masks at orders 3–7 exhibit rank at most one. So 29 really is the first compulsory pair, not merely the first pair in a chosen construction.

```python
def board(n, mask):
    out = [0]*n
    slot = 0
    for i in range(n):
        for j in range(i+1, n):
            back = j != i+1 and (mask >> slot) & 1
            if j != i+1: slot += 1
            if back: out[j] |= 1 << i
            else: out[i] |= 1 << j
    return out

def bits(s):
    while s:
        b = s & -s
        yield b.bit_length()-1
        s ^= b

def strong(out):
    # The fixed spine makes reachability from its last site sufficient.
    n = len(out)
    s = 1 << (n-1)
    while True:
        t = s
        for i in bits(s): t |= out[i]
        if t == s: return s == (1 << n)-1
        s = t

def count(out):
    n = len(out)
    dp = [[0]*n for _ in range(1 << n)]
    for i in range(n): dp[1 << i][i] = 1
    for s in range(1, 1 << n):
        for i in bits(s):
            for j in bits(out[i] & ~s):
                dp[s | (1 << j)][j] += dp[s][i]
    return sum(dp[-1])

def triangle_pairs(out):
    n = len(out)
    from itertools import combinations
    ts = []
    for i,j,k in combinations(range(n),3):
        a,b,c = (out[i] >> j)&1,(out[j] >> k)&1,(out[k] >> i)&1
        if a == b == c: ts.append((1 << i)|(1 << j)|(1 << k))
    return sum(not (a & b) for a,b in combinations(ts,2))

def census(n, cap=73):
    result = {}
    for mask in range(1 << ((n-1)*(n-2)//2)):
        out = board(n,mask)
        if strong(out):
            h = count(out)
            if h <= cap:
                result.setdefault(h, {}).setdefault(triangle_pairs(out), mask)
    return result

assert set(census(6)[29]) == {1,2}
assert set(census(7)[29]) == {2}
assert count(board(8,2094616)) == 63 and strong(board(8,2094616))
assert count(board(8,3617)) == 343
```


### Full order-eight check through 73

An independent capped cycle census over all \(2^{21}\) spine masks gives the exact strong order-eight support and presentation counts:
 
| \(H\) | 45 | 49 | 51 | 53 | 57 | 59 | 61 | 63 | 65 | 69 | 71 | 73 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| masks |225|49|204|318|171|236|244|126|195|414|284|803|
| possible numbers of pairs |0,1,2|4|0,5|0,4,6|2,8|4|0|0|0,7|0,5,6|4,5|0,2,4,6,8|

There are no triple packs on eight vertices. In the capped replay, generate all odd cycles once, rooted at their least vertex; when a new one is found add two plus four for each earlier disjoint cycle. Stop as soon as the sum exceeds 73, since later additions are nonnegative. This gives the same quantities as the subset census with substantially less work on large counts. The table shows the contrast between 49 and 63 on eight vertices: all \(49\)-path boards there have four disjoint pairs, while all \(63\)-path boards there have none. At order seven, 49 also has a pairwise-intersecting realization, so it is the **order and height together** that force the packing arrangement.

Across all orders, the attainable odd totals at most 73 that force a pair are exactly \(29,35,41,43,55,57,59,67,71\). A tournament with two nontrivial strong components already has a disjoint pair across them, so adding such components cannot remove any of these obstructions.

## What remains of the nonconstructive program

The first useful relaxation is **quadratic**, not linear: look for support of \(c_1+2c_2\) over tournaments with no three disjoint cyclic triangles. Two apices above a transitive spine are a tractable subfamily. Here is the exact overlap kernel for this subfamily, connecting directly to the [three-run capacity obstruction](chanpak_dyadic_unit_forks_and_three_run_capacity_20261209.md). A pack of two must use one apex per cycle. Fix the four distinct first/last spine endpoints marking an inversion on each apex row. Excluding those four sites, let \(a,b\) count eligible intermediate spine sites on only the first or only the second interval, and \(c\) count their intersection. Each cycle must take an even number of intermediate sites. The number of pairs on these endpoints is
\[
\frac14\sum_{\epsilon,\eta\in\{-1,1\}}
(1+\epsilon)^a(1+\eta)^b(1+\epsilon+\eta)^c.
\]
Here \(0^0=1\); independent private sites have two choices, shared sites have three (first, second, or unused). Thus where both private regions are nonempty the kernel is exactly \(2^{a+b}3^c/4\). Summing this over endpoint inversions gives \(c_2\), with no independence assumption between cycles. In particular, the degree-one subfamily is defined by avoiding disjoint inversions on the two apex rows, a finite forbidden-subsequence condition. If one row has two disjoint inversions then each inversion of the other must use endpoints drawn from their four vertices, forcing the other row's entire first-1 to last-0 interval to have length at most four.

More generally, the true degree-one model outside bounded order can always be put on a two-apex spine. If all triangles intersect and two vertices do not hit all of them, choose a triangle \(D\), and for each \(v\in D\) a triangle \(E_v\) avoiding \(v\). Their union has at most nine vertices. Every triangle contains some \((v,w)\) with \(v\in D,\ w\in E_v\). For each of these at most nine pairs choose a triangle avoiding both endpoints; any triangle containing the pair must take its third vertex from that witness. This puts all active vertices in at most \(9+27=36\) places. Hence above 36 active vertices a pairwise-intersecting model has a two-vertex transversal, and deleting it leaves a transitive tournament. The finite 29 obstruction already rules out universal coverage by this linear model.

Finally, ordinal joins and the seeds 49, 63, 343 show that it suffices to prove existence at all odd primes except 7, and at \(7p\) for odd primes \(p\notin\{3,7\}\). The residual powers of 7 of exponent at least two are generated by \(49=7^2\) and \(343=7^3\); a lone 7 with only powers of 3 next to it is handled by \(63=7\cdot3^2\) except at 7 and 21. Both required families must use a single strong component. A nonconstructive theorem that the quadratic packing support covers these two families, in the finite order window above, would prove Chan–Pak. Neither the kernel nor the finite census gives that theorem yet.
