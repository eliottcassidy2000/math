# Gilbreath's orange wall: charge the sibling, not the staircase area

Let (g_r(i)) be the r-th absolute-difference row of the half-gaps starting at 3:
g_0(i)=(p_(i+3)-p_(i+2))/2, with primes numbered from 1 and i starting at 0.
The full prime difference row r+1 has leading value a_r followed by 2g_r.
It starts at a_0=1 and a_(r+1)=|a_r−2g_r(0)|. The **first** failure is therefore exactly the first r with g_r(0)≥2, followed by the next full row. We do not need to cover every orange cell, only rule out live paths into this column.

## A bound from one measured row

Fix a measured row s, or just upper bounds U_s(i) of the correct parity. Let b_r(i)=g_r(i) mod 2. It is calculated from the measured row's parity by staggered Rule 90. Then
```
U_(r+1)(i) = max(U_r(i) − b_r(i+1), U_r(i+1) − b_r(i)).
```
This is an upper bound of the correct parity, since |a−b|=max(a−b,b−a) and each cell is at least its parity. In particular every orange cell must receive a directed path whose starting budget minus the number of odd siblings encountered is at least 2. The path claim also follows by following the larger parent backwards and telescoping the true sibling magnitudes. The displayed bound is the longest-path relaxation that pays only this parity toll; it does not assume independence or equate path reachability with survival.

A finite replay using the first 1,538 primes and thus 1,536 normalized half-gaps finds:
* Depth 0 as the only measured row: just 12 of 1,536 wall cells certify; the first failed certificate is at depth 8. This is a failure of the bound, not a violation.
* Measuring depth 12 is still insufficient for this panel. Depth 13 is the **first** single measured row whose actual values let the bound certify all remaining 1,523 wall cells. Directly check depths 0 through 12 for the leading ones.
* If one retains only the parity and a **uniform** upper cap rather than the individual magnitudes, depth 28 with cap 2 certifies every remaining wall cell. The array at that depth can still contain orange.

## Exact cancellation in the cap-two strip

For g in {0,1,2}, store b=g mod 2 and h=1[g=2]. The cap is invariant. For a child with parents L and R,
```
b' = b_L XOR b_R,
h' = (1−b_L)(1−b_R)(h_L XOR h_R).
```
If an input is odd, its value is 1 and the output is never 2. Otherwise the inputs are in {0,2} and the upper bit XORs. Thus once parity is known, the upper register is a linear operator over F2 with a known mask at every row. Every entry is the parity of the number of open paths from its named seed. Erase a seed's upper bit by designating it as unknown (only even seed parities can be unknown). A target is determined from the known upper bits if and only if its path parity is zero from **each** unknown seed: if not, toggling one such seed toggles the target. For a whole wall the rank of the restricted transfer matrix is exactly the number of independent linear reads needed. The all-even three-site tape (0,2,0) illustrates why reachability is insufficient: the middle 2 has two paths to the depth-two target, and they cancel. One can equally designate the middle bit unknown and conclude that target is identically zero.

On the 1,536-gap cap-two strip above, all 1,508 wall cells starting at depth 28 are fixed by parity and the cap alone. This does not assume a known high-bit seed. It follows either by the charged upper bound, or by propagating seed basis vectors and finding every wall coefficient zero.

## Why parity plus a long successful prefix is not enough

Start an increasing integer tape with 2,3 and choose each subsequent raw gap as twice its normalized half-gap. Compare the tape with all half-gaps 1 to the tape with all half-gaps 1 except a single 3 at position j. Their entire half-gap parity triangles agree. At any j≥1, the larger tape's excess first reaches the boundary at normalized depth j, with value 2 there; it has not reached that column earlier by locality. The next full row has leading value 3. The example can postpone failure arbitrarily while keeping even the whole parity triangle identical. These are increasing integer tapes, not consecutive primes. An unconditional route needs arithmetic input controlling either the initial height budgets or the side charges in the actual prime array.

## Archive transfers

* [Rule 150 aligned discrepancies](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/rule150-all-aligned-window-lengths-exact-discrepancy.md) illustrates why digit transport and its threshold need separate registers. Here the nonlinear difference rule supplies a parity-controlled *linear* high-bit register after the cap.
* [Square-sum radial cuts](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md) distinguishes a geometric cut from the score it certifies. For the wall the score is accumulated sibling cost, not covered area.
* [Zeckendorf prefix selection](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/session313_zeckendorf_target_selection_20261113/PREFIX_SELECTION.md) charges named ancestry; the staircase here is a DAG with merging, so parity of paths, not a count of distinct ancestors, is the exact cap-two read.

## Replay (Python 3)

```python
from math import isqrt
p = []
n = 2
while len(p) < 1538:
    if all(n % q for q in p if q <= isqrt(n)):
        p.append(n)
    n += 1
rows = [[(y-x)//2 for x,y in zip(p[1:],p[2:])]]
while len(rows[-1]) > 1:
    a = rows[-1]
    rows.append([abs(x-y) for x,y in zip(a,a[1:])])

def bounds(a):
    a = list(a)
    while a:
        yield a[0]
        a = [max(x-(y&1),y-(x&1)) for x,y in zip(a,a[1:])]

assert sum(x <= 1 for x in bounds(rows[0])) == 12
assert next(s for s in range(14) if max(bounds(rows[s])) <= 1) == 13
assert max(row[0] for row in rows[:13]) <= 1
a = rows[28]
assert max(a) == 2
assert max(bounds([2-(x&1) for x in a])) <= 1

b = [x&1 for x in a]
v = [0 if z else 1<<i for i,z in enumerate(b)]
while b:
    assert not v[0]
    v = [0 if x or y else h^k for x,y,h,k in zip(b,b[1:],v,v[1:])]
    b = [x^y for x,y in zip(b,b[1:])]
```
