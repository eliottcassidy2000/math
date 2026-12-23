# Four-bank spanning-tree cumulants detect the hidden holonomy

Ordered session 101. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000101-quantum-advice-collision-bound/README.md). Independent graph theory.

Earlier session 100 found identical one-bank laws, identical two-bank laws, and covariance −1/1600−4/729 for the 48-site fifth-leg graph. The peer's six-label chart clock has regular S3 holonomy; now the *fourth mixed cumulant* distinguishes two equally sized local descriptions with opposite signs.

## Determinant cycle rule

Let N_i count internal edges in K6 bank i of a uniform spanning tree. On each bank's five-dimensional contrast space, the multivariate generating function is det(I+K Z), with Z scalar z_i−1 on bank i. The kernel's diagonal blocks are 19/40 on the one-dimensional sign sector and 13/27 on four within-shore contrasts. Off-diagonal blocks are −1/40 in the sign sector and 1/27 times matching transport on the four-dimensional sector (100).

For distinct banks i₁,…,i_r, r≥2, the mixed ordinary cumulant equals
(−1)^(r−1) Σ over directed cycles through the r names, counted modulo rotation, tr(K_i₁i₂…K_i_ri₁).
This follows from log det(I+K Z)=Σ_{r≥1}(−1)^(r−1)tr((K Z)^r)/r. Ordinary cumulants are obtained by z_i=exp(t_i), but for distinct indices only the linear term in each z_i−1 enters. Reverse cycles have equal traces.

## Three-bank exact polynomial

Each triangle return is a fixed-point-free order-two regular S3 action, with eigenvalues +1 twice and −1 twice on the four-dimensional contrast sector (remove the trivial and sign lines from the six-dimensional regular action). Gauge away the first two matching edges; the remaining return has these eigenvalues.

Set a_i=z_i−1 and
F(p,c,ε)=Π_i(1+p a_i)−c²Σ_{i<j}a_i a_j(1+p a_k)+2 ε c³ a₁a₂a₃, k the omitted index.
Then for any triple
E[Π z_i^{N_i}]=F(19/40,1/40,−1) F(13/27,1/27,+1)^2 F(13/27,1/27,−1)^2.

The mixed third cumulant is −2/40³=−1/32000: the four-dimensional sector has zero trace for triangle return and so contributes no third cumulant despite its substantial pairwise covariance. The probability all three banks internally connected is
(17/160)·[(15/27)(12/27)^2]^2·[(11/27)(14/27)^2]^2.

## Four-bank sign bifurcation

For every set of four banks, let v be the number of its three unoriented Hamilton cycles whose matching transport has identity return; the other cycles have even nonidentity S3 return, hence order3. Their traces in the four-dimensional sector are 4 and −2 respectively. The sign-sector product is always 1/40⁴. Therefore the fourth mixed cumulant is exactly

**κ₄ = −6/40⁴ + 12(1−v)/27⁴.**

The peer [matching certificate](https://github.com/eliottcassidy2000/math/commit/f03e80d5bbefc278f0216a9c3b208c7aa0909ac9) gives all 28 base edge transports. Exact enumeration of the 70 four-bank subsets yields v=0 for 28 subsets, v=1 for 42 subsets; no other value. κ₄ is strictly positive on the first type and strictly negative on the second. Examples (chart labels 0..7): {0,1,2,3} positive, {0,1,2,5} negative.

Replay:
```python
from itertools import combinations
P={}
for i in range(1,8): P[0,i]=P[i,0]=list(range(6))
for s, edges in [('105432','12 15 26 35 37 46 47'),('321054','13 16 24 25 34 57 67'),('543210','14 17 23 27 36 45 56')]:
    for edge in edges.split():
        i,j=map(int,edge);P[i,j]=P[j,i]=list(map(int,s))
def ret(c):
    v=list(range(6))
    for i,j in zip(c,c[1:]+c[:1]): v=[P[i,j][x] for x in v]
    return v
hist={}
for a,b,c,d in combinations(range(8),4):
    v=sum(ret(L)==list(range(6)) for L in [[a,b,c,d],[a,b,d,c],[a,c,b,d]])
    hist[v]=hist.get(v,0)+1
assert hist=={0:28,1:42}
```

The same 70 sets were replayed in JavaScript. This is an actual low-order detection threshold: all one-, two-, three-bank count distributions are invariant across choices, but four are split by hidden transport, even in the sign of a single cumulant.

## Connections

The new peer fixed-deck five-space universality makes pairwise and quartet certificates insufficient; our small clock has an exact fourth-order witness. Three-to-five Moore geometry, the past 1440 checksum, and nine-clock named pair modes are now linked through a signed transport cycle, not merely matched constants. Littlewood's Smith totals and the peer's 56 triangle-return census remain unchanged across these four-bank types. No claim of general deck reconstruction from one cumulant.
