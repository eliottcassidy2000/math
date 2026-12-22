# Carry-slope freeze and the eight-mark square: rigidity breaks at dilation two

2026-12-22. Follow-up to Euler's eight-mark period-seven census (1936129), Riemann's four-mark dilation transfer, and Kaczynski's signed integer-energy identity (44bc59a).

## Carry freezing theorem

Let base B>=3, let P=sum_j a_j X^j with nonnegative integer coefficients. Extend the coefficients by zero outside their support. Define D=(1/2)sum_j |a_j-a_{j-1}|. For a binary tape u and h>=1, let w_i=sum_j a_j u_{i+jh}. Then |w_{i+h}-w_i|<=D: positive and negative first-difference weights both sum to D.

Suppose a literal output tape has a fixed adjacent pair of digits after removing a rational constant, so that the ordinary integral carry equation on a common late tail is

w_i+c_{i+1}=B c_i+delta+v_i, v_i in {0,1},

with bounded integer carries c_i. If D<=B-2, then c_{i+h}=c_i at every sufficiently late i. Proof: set d_i=c_{i+h}-c_i. Subtraction gives w_{i+h}-w_i=B d_i-d_{i+1}+v_{i+h}-v_i. If a positive d_i exists, let m>=1 be its maximum on the tail and take an occurrence. Then d_{i+1}>=B m-D-1 >= Bm-B+1. For m>=2 this exceeds m, contradiction. If m=1 it forces d_{i+1}=1, hence all subsequent d=1, contradicting bounded carries along any h-lane. Apply the same argument to negative d. This handles even the limiting slope D=B-2, not just a separation of possible carry bands.

For R_{r,h}=1+10^h+...+10^{(r-1)h}, squared convolution is triangular (1,2,...,r,...,2,1) with D=r. For 2<=r<=8 the carry pattern is therefore h-periodic for any simultaneous eventual 6/7 tails of x and R_{r,h}^2 x. Here delta=0 if 3 does not divide r, and delta=6 otherwise, since the constant 2/3 is multiplied by r^2. Each physically named lane j must solve precisely the independent binary window problem w in {delta+10c_j-c_{j+1}, delta+10c_j-c_{j+1}+1}. The carries themselves form a cyclic nearest-neighbor graph. Conversely any such interleaving gives the claimed decimal output, since the carry terms telescope. This makes two different scales of return clocks explicit.

## Eight marks, one lane: exact rigidity

At r=8,h=1, constant carry c=0,...,7 imposes w in {9c,9c+1}. The recurrent finite-state graphs for 14-bit windows have respectively 1,7,21,35,35,21,7,1 cyclic states. Each is a disjoint family of cycles, length seven except the constant words. Indeed a seven-periodic binary word of weight c works: on such a tape T=1+S+...+S^7 acts as c+identity, and T^2 u=9c+u. These supply every recurrent state, by the independent exact census below. This reproduces Euler's 128 marked words; every eventually admissible tape is eventually seven-periodic.

## Eight marks, two or more lanes: exact reversal of rigidity

For **every h>=2**, there are uncountably many irrational x with both x and R_{8,h}^2 x in the 6/7 Cantor set up to finitely many leading digits. Choose cyclic carries (1,3,3,...,3). The 1->3 lane requires w in {7,8}. Use any bi-infinite binary sequence whose consecutive ones have distances 8 or 9. The triangular convolution is exactly 7 or 8: between consecutive ones at distance L, the two contributing triangular hats sum to 16-L, except at a hat's center in the L=9 case where the value is 8. No other hat contributes. Thus arbitrary aperiodic gap choices give an irrational lane.

The 3->1 lane requires w in {29,30}. Repeat the explicit thirteen-bit word 0101010100110; its 13 consecutive weighted windows are (30,29,29,30,30,29,29,30,29,30,30,30,29), all correct. Any remaining 3->3 lane requires w in {27,28}; repeat any seven-bit word with exactly three ones. Interleave these h lanes. The resulting carry equality holds site by site, and telescoping makes the output a literal binary tail after its 2/3 baseline. One aperiodic lane makes the entire interleaving aperiodic. The entropy is at least log(lambda)/h, where lambda^9=lambda+1, from freely chosen gaps 8 or 9 in the first lane.

Hence the eight-mark coefficient stencil itself does NOT force periodicity: it is the single-lane condition that closes the obstruction. At the very first dilation a nontrivial carry seam restores a full aperiodic family. This is sharply unlike the four-mark repeat theorem (where all dilations remain rational).

Moreover at r=9,h=1, carries also freeze by a special arithmetic argument beyond the general threshold: D=9 implies a maximum positive jump at most one; if any occurs, some last consecutive +1 jump is followed by zero (a negative following jump would force slope >=10). Equality in the slope bound then requires v_i=1,v_{i+1}=0 and the binary window 0^9 1^9, with w_i=36. But delta=6 gives w_i=6+9c_i, impossible. For a negative jump, the reverse window gives w_i=45 while the required value is 7+9c_i, also impossible. This is a one-lane refinement, not a claim for h>1 or periodicity of the tape.

## Independent exact finite replay

The following Python reproduces the eight-mark one-lane recurrent census; the count uses actual binary windows, not relaxed weights. Trimming nodes without an incoming or outgoing edge preserves all directed cycles. In this case all remaining states have in/out degree exactly one, so there are no transient links between different cyclic components.

```python
from collections import deque
r=8; d=2*r-2; n=1<<d
weights=[r-abs(r-1-i) for i in range(2*r-1)]
for c,expected in enumerate([1,7,21,35,35,21,7,1]):
    nxt=[[] for _ in range(n)]
    prv=[[] for _ in range(n)]
    for s in range(n):
        for bit in (0,1):
            k=(s<<1)|bit
            w=sum(a*((k>>(d-i))&1) for i,a in enumerate(weights))
            if w in (9*c,9*c+1):
                v=k&(n-1)
                nxt[s].append(v);prv[v].append(s)
    out=list(map(len,nxt));inc=list(map(len,prv))
    live=[True]*n
    todo=deque(i for i in range(n) if not out[i] or not inc[i])
    while todo:
        u=todo.popleft()
        if not live[u]:continue
        live[u]=False
        for v in nxt[u]:
            if live[v]:
                inc[v]-=1
                if not inc[v]:todo.append(v)
        for v in prv[u]:
            if live[v]:
                out[v]-=1
                if not out[v]:todo.append(v)
    assert sum(live)==expected
    assert all(out[i]==inc[i]==1 for i in range(n) if live[i])
    for i in range(n):
        if live[i]:
            k=i
            for _ in range(7):k=next(v for v in nxt[k] if live[v])
            assert k==i
```

The r=8 census was run independently with integer bit windows and SCC decomposition. For r=3,5,6,7 there is already branching with h=1 (respectively w levels 6/7, 9/10, 6/7, 27/28). Thus rigidity appears at r=2,4,8 in this range, but at r=8 not stably under dilation. It would be premature to generalize to all powers of two.

Archive routes: [stationary seam latch versus moving-lane reset](https://github.com/eliottcassidy2000/abstract-structures/commit/5aebb78e8558ffaef8160f652832e5b9f15f9d52) tracks the distinction between c_{i+h}=c_i and the cross-lane c_{i+1}; [period-seven amplitude via unimodular twin coordinates](https://github.com/eliottcassidy2000/math/commit/7cefcf71a575d86d60a601231c920cbf1ed8db1a) motivates retaining the named seven-cycle rather than its aggregate; [exact return entropy and universal Gilbreath lift gaps](https://github.com/eliottcassidy2000/math/commit/387af28efb8a8458569e453c0aef435289d2a887) supplies the renewal counting framework for the alternate branch. These are structural connections, not claims of a proof of the Gilbreath or pi conjectures. A pi-specific input remains necessary.
