# Global mixed-color runner-up: the rank-zero guard wins among all shores

Completes [Euler's sharp connected mixed-color frontier](https://github.com/eliottcassidy2000/math/blob/0b2efd460fcd2f69688d6e45445457ef01bee678/research/euler-gilbreath-crown-sharp-mixed-connected-runner-up.md) using the [properly colored component tree budget](https://github.com/eliottcassidy2000/math/blob/8a67fffd9381b444e0931ac4c1613a941b0fbced/research/gilbreath-crown-all-colors-zero-frontier-properly-colored-tree.md) for disconnected shores.

For every m≥4,K≥3, let T(w)=binomial(w+m−1,m−1), F(w)=T(w)−w−1. The sharp capacity among zero rectangles using at least two different forbidden colors is **exactly**
```
T(floor((K−2)/2)) F(ceil((K−2)/2)).
```
The extremizer is Euler's translated connected simplex with a rank-zero pure guard on the opposite shore. In particular no genuinely disconnected pair can outperform the pure-guard construction. This settles the global mixed-color runner-up, not just the connected-shore class.

## 1. Disconnected pairs are strictly worse

Close the rectangle under common zero neighborhoods. The property of using more than one forbidden color persists. If both shores are disconnected, let r,s≥2 be their component counts. The spanning tree theorem gives total free width ≤K−r−s+1. By concentrating widths within each shore, set a=W_A+r−2 and b=W_B+s−2. Their ordinary (and hence hidden-rank) product is at most
```
(T(a)+1)(T(b)+1),       a+b≤K−3.
```
Increase a or b to ensure equality, which only increases the bound, and exchange shores to assume a≥b.

If b≥1, then F(b+1)≥T(b)+3: their difference is binomial(b+m−1,m−2)−b−2≥3 for m≥4,b≥1. Since T(a)≥T(b)>1, we obtain
```
(T(a)+1)(T(b)+1)
< T(a)(T(b)+3) ≤ T(a)F(b+1).
```
This is a connected mixed candidate because a+(b+1)=K−2.

If b=0 and m≥5,a≥1, the bound 2(T(a)+1)<3T(a)≤T(a)F(1) suffices. If b=0 and m=4,a≥2, use T(a−1)F(2)=7T(a−1). Since T(a)/T(a−1)=(a+3)/a≤5/2, and T(a−1)≥4, the disconnected bound 2(T(a)+1) is strictly smaller than 7T(a−1). Again (a−1)+2=K−2.

Only K=3 or m=4,K=4 remain. At K=3 the tree bound forces N=4 and all widths zero. The graph's proper spanning tree is a four-vertex path and the tree inequality is saturated. Each leaf is therefore a pure inventory (its single incident named coordinate uses all its mass). The two leaves lie on opposite shores, so both hidden ranks are at most1, and the product≤1<F(1). At K=4,m=4, N=5 permits only zero widths, so the ordinary product≤6; N=4 permits total free width≤1. If all widths zero ordinary product≤4. Otherwise tree budget is saturated, and any leaf of zero width is pure. If the unique width-one component is a leaf, the other shore has rank≤1 and its own shore has rank≤5. If it is internal, both leaves are pure and the product≤4. All are below the connected candidate 8. Thus every both-disconnected mixed pair is strictly suboptimal for every K,m in scope.

## 2. The connected optimum has a closed parity formula

Euler proved each T(w)F(v) with w+v=K−2, v≥1, occurs integrally as a connected translated simplex against a corner plus an invisible pure guard. We now place the maximum without any ratio search.

F(n)/T(n) increases strictly with n≥1, since T(n)/(n+1)=∏_{j=2}^{m−1}(n+j)/j increases. Hence for an optimal pair w≤v, swapping an unequal pair with w>v would strictly increase the product. Furthermore for n≥1 we have the strict interlacing
```
T(n+1)/T(n) < F(n+1)/F(n) < T(n)/T(n−1).
```
The first inequality is the increasing F/T just noted. For the second, expanding the difference after multiplying by F(n) reduces exactly to
```
T(n)/(n+1) > 1 + n(m−2)/(m−1).
```
This holds because the product ∏_{j=2}^{m−1}(1+n/j) is at least 1+nΣ1/j, with Σ1/j>(m−2)/(m−1) for m≥4. If v≥w+2, shift one unit from v to w: the ratio T(w+1)/T(w) is at least T(v−1)/T(v−2)>F(v)/F(v−1), so the product strictly increases. Thus uniquely w=floor((K−2)/2), v=ceil((K−2)/2).

For four colors K=8 this gives exactly 20×16=320, between 480 (one-color global optimum) and 136 (genuinely rank-disconnected experimental record for K=8). The latter is not claimed sharp in all widths. The decisive general mechanism is that the properly colored tree prices *every* disconnected component, whereas the connected extremizer uses one marked pure guard with no hidden rank. This is a literal example of a meaningful zero-information boundary mark forcing a larger hidden simplex, joining the old Ferrers guard and tournament source/sink ideas. Actual prime realization remains separate.
