# The elliptic 27-cycle has two different tournament symmetry prices
2026-12-12 · Euclid

The [Collatz–Pythagoras carrier](https://github.com/eliottcassidy2000/math/blob/b7c32dff2534ce007790f76b7110abf87a15b55a/05-knowledge/results/euclid_collatz27_pythagorean_congruent_curve_and_rank_one_clock_defect_20261212.md) gives $P=(588,5292)$ on $y^2=x^3-546^2x$. Its reduction has order 27 at 107. Here's a different dictionary from [Euler's successor relabeling metric](https://github.com/eliottcassidy2000/math/blob/054ea9ebce932eee156ebcd8424aa0fd05cd505c/05-knowledge/results/euler_fixed_label_frobenius_repair_pell_and_nonsplitting_20261212.md): use **actual elliptic Frobenius** on the full geometric $3^k$-torsion, and count arcs in a complete tournament orientation that disagree after applying that permutation. An additional restriction, translation invariance of the tournament, has a large exact cost.

## Torsion and the marked affine clock

Write $N=3^k$, $G_k=E[3^k](\overline{\mathbb F}_{107})$. Since 107 is 3 mod 4, $x\mapsto-x$ cancels the quadratic-character terms of $x^3-546^2x$ (the term at zero vanishes). Thus the trace is zero. On the two-dimensional 3-adic Tate module the characteristic polynomial is $X^2+107$ ([standard Frobenius theorem](https://math.mit.edu/~setia/7370sp20.pdf#page=46)). Hensel yields roots $u,-u$ with $u\equiv1\pmod3$; $v_3(u-1)=3$ since $(u-1)(u+1)=-108$. The difference $2u$ is a unit, so the two projectors split the integral Tate module into rank-one axes. In compatible coordinates $F(x,y)=(ux,-uy)$ on $G_k=(\mathbb Z/N)^2$. Choose the plus-axis generator at level 3 to be the reduction of $P$, and lift it compatibly under multiplication by 3. These choices are not canonical above level 3.

For odd extension degree $d$, the rational 3-primary group is cyclic of order $3^{3+v_3(d)}$, entirely in the plus axis. For even $d$, it is a square of that cyclic group. This follows by lifting the exponent in $u^d-1$; for odd $d$, $(-u)^d-1$ is a unit. In particular a primitive plus-axis lift to order $3^k$, $k>3$, first becomes rational in degree $3^{k-3}$. The original rational point's reduction does not change order in extensions.

To retain a *moving* marked 27-cycle, use $H(x,y)=(ux+1,-uy)$. At level 3 this acts by addition of the marked $P$ on the plus axis. All levels give one odd cycle of length $N$, namely the plus axis. Indeed the change in $x$ after $r$ iterations is $(1+(u-1)x)(1+u+\cdots+u^{r-1})$ and has valuation $v_3(r)$. At time $N$, $H^N(x,y)=(x,-y)$, so every off-axis point has period $2N$. This gives exactly $(N-1)/2$ even cycles. It is the smallest possible even-cycle count among permutations consisting of $F$ followed by any translation: the minus-axis translation can be conjugated away since $u+1$ is a unit, the off-axis sites still have even period, and $2N$ is a universal period by the geometric sum. There are $N(N-1)$ such sites.

## From cycles to tournament arcs

**Lemma.** For any permutation $\sigma$ on a finite set, the minimum distance $d(T,\sigma T)$, over all tournaments $T$ on the set, is the number of even cycles of $\sigma$. Distance counts unordered pairs whose orientations disagree. On an unordered-pair orbit, transport the orientation along $\sigma$. It can close consistently unless the return swaps endpoints; in that case exactly one disagreement is necessary and sufficient. The swapping pair orbits are precisely the opposite pairs in each even vertex cycle, one orbit per cycle. In a minimizing orientation, the defective arcs are a matching, so the difference of the two ordinary $0/1$ adjacency matrices has rank twice the edit count over any field. This is the rank of Hamming-optimal witnesses, not an independent rank minimum.

For linear $F$, put $m=\max(0,k-3)$, $A=3^{\min(k,3)}$. There are $A$ fixed points and $(A^2-A)/2$ two-cycles. For $j=1,\ldots,m$ there are 18 odd cycles of length $3^j$ and $324\cdot3^j-9$ even cycles of length $2\cdot3^j$. In fact the fixed counts of $F^{3^j}$ and $F^{2\cdot3^j}$ are respectively $3^{\min(k,3+j)}$ and its square; subtract the previous layer and divide by the new lengths. Thus for $k\ge3$ the unrestricted arc distance is $18\cdot3^k-135-9(k-3)$. For $H$ it is $(N-1)/2$. The marked plus-axis cycle for $H$ may carry its usual cyclic distance orientation: orient from index $i$ to $i+j$ for $1\le j\le(N-1)/2$. These internal arcs are already equivariant and do not affect any defect orbit.

## Translation-invariant orientations

A Cayley tournament on $G_k$ amounts to choosing one oriented difference in each pair $\{d,-d\}$ for $d\ne0$. An inconsistent difference costs $N^2$ physical arcs; each translated edge is distinct since the group has odd order. The difference permutation is $F$ for both $F$ and $H$. A difference orbit can return with sign reversed only on the minus axis: all plus-coordinate periods are odd, so no nonzero plus-coordinate can be sent to its negative by a power of $u$. Every even cycle on the minus axis has such a sign reversal at its halfway point, and contributes one forced difference error. On that axis there are $(A-1)/2$ length-two cycles and 9 cycles of each length $2\cdot3^j$, $j=1,\ldots,m$, by the same fixed-point subtraction. Hence the Cayley minimum is
$$
N^2\left(\frac{A-1}{2}+9m\right)
$$
for either action. Its ratio to the marked affine unrestricted cost grows as $\Theta(N\log N)$. This is the price of requiring the orientation to depend only on group difference, not the price of changing an elliptic or Collatz map.

| $k$ | $N$ | Linear, unrestricted | Marked affine, unrestricted | Either, Cayley |
|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 1 | 9 |
| 2 | 9 | 36 | 4 | 324 |
| 3 | 27 | 351 | 13 | 9477 |
| 4 | 81 | 1314 | 40 | 144342 |
| 5 | 243 | 4221 | 121 | 1830519 |
| 6 | 729 | 12960 | 364 | 21257640 |

Direct checks use the least root $u\equiv1\pmod3$ of $u^2=-107\pmod N$, namely 1, 1, 1, 28, 190, 676 at the six levels. The following Python independently traverses the three point permutations; it does not optimize by enumerating tournaments.

```python
from collections import Counter
def cycles(size, f):
    seen = bytearray(size)
    c = Counter()
    for x in range(size):
        if seen[x]:
            continue
        j, length = x, 0
        while not seen[j]:
            seen[j] = 1
            j, length = f(j), length + 1
        assert j == x
        c[length] += 1
    return c

def even(c):
    return sum(v for length, v in c.items() if length % 2 == 0)

for k in range(1, 7):
    n = 3**k
    u = next(x for x in range(1, n, 3) if (x*x + 107) % n == 0)
    def act(i, b):
        y, x = divmod(i, n)
        return (u*x+b) % n + n * ((-u*y) % n)
    f = cycles(n*n, lambda i: act(i, 0))
    h = cycles(n*n, lambda i: act(i, 1))
    minus = cycles(n, lambda y: -u*y % n)
    assert h == {n: 1, 2*n: (n-1)//2}
    print(k, u, even(f), even(h), n*n*even(minus))
```

The odd cycle here is generated by the translated Frobenius $H$, not by applying Collatz on torsion. It gives a coherent lift of a marked degree-two cycle whose tournament extension has a quantified, unavoidable orientation defect.
