# Omitted-width-two Fibonacci score fiber: exact small balls and minimax decoder

[Transfers 809–811](https://github.com/eliottcassidy2000/each-problem/commit/99e9da35b9bf57831195fd7aad429efc18b7e06b) prove that in the all-ones maximum named score fiber, the all-zero length-two prediction uniquely minimizes expected Hamming loss (for n≥4). Here we price worst-case and radius-constrained fidelity, which are DIFFERENT objectives. The fiber consists of independent sets B of a path of m=n−2 length-two sites; length-one bits are a_i=1−b_(i−1)−b_i with zero boundary.

## Metric and small balls

For feasible actual S and predicted B write X=S△B and c(X) for the number of nonempty contiguous runs of X. Then the full omitted-arc Hamming distance is
    d(S,B)=|X|+2c(X).
Indeed, each run alternates memberships in S and B (both independent); on length-one bits a change occurs exactly at the two run boundaries, including the two outer edges. This also explains why a score-preserving independent adjacent swap has a different cost than two isolated updates.

Let N_1,N_2 count zeros of B with one or two B neighbors, and J count internal B vertices having no other B vertex within distance two. Closed ball sizes in this fiber are exactly
    |Ball_3(B)|=m+1−N_1−N_2,
    |Ball_4(B)|=m+1−N_2,
    |Ball_5(B)|=m+1+J.
To see this, radius three admits one-bit toggles (m−N_1−N_2). Radius four also admits adjacent alternating two-bit runs: swapping each zero having exactly one selected neighbor with that neighbor, N_1 choices. Radius five adds one three-bit alternating run. 101→010 is available at each N_2 zero, while 010→101 is available exactly at the J isolated internal selected sites. No other symmetric-difference shapes cost at most five.

In particular maximum radius-three mass is (m+1)/F_(m+2), uniquely at B=empty for m≥2; radius four has the same optimum attained by any B with no separation-two pair; radius five has sharp max
    (m+1+floor(m/3))/F_(m+2).
Indeed the J sites have mutual spacing at least 3 and are internal, hence at most floor(m/3), attained by indices 2,5,8,... in 1-based indexing. The radius-five optimum differs from the unique expected-loss optimum as early as m=3, n=5; all five completions lie within radius five of B={2} while only four do of empty. Thus expected optimality is not stochastic dominance.

## Exact minimax radius

For m≥1 the least worst-case distance over feasible predictions is
    R_m=min(3 ceil(m/2), ceil(4m/3)+1).
For m divisible by three and m≥9 the unique minimax prediction is repeating 010, not the empty expected-loss decoder.

Here is a finite-state all-order proof. For a fixed prediction prefix B, let V_s be maximum Hamming charge among feasible actual prefixes with last bit s=0,1. When appending predicted bit b and actual bit s, prior actual bit a is allowed iff a+s≤1, and the increment is d+2d(1−d_old), where d=b xor s, d_old=b_previous xor a. This is exactly the metric above. Start with virtual 0, V=(0,−∞); subtract max(V) after each update, carrying that max as an accumulated weight. Only the following seven normalized states occur, with previous prediction bit and pair of offsets:
    I=(0,0,−∞), A=(0,−3,0), P=(1,0,−3), C=(0,0,0),
    D=(1,0,−4), Q=(0,−1,0), R=(0,−2,0).
Allowed predicted-bit transitions, labeled (bit,destination,cost), are
    I: (0,A,3),(1,P,3)
    A: (0,C,0),(1,D,1)
    P: (0,Q,1)
    C: (0,A,3),(1,P,3)
    D: (0,Q,1)
    Q: (0,R,2),(1,P,2)
    R: (0,Q,1),(1,P,1).
Thus the minimax problem is now a shortest exact-length path (all terminal states legal), not an averaging operation.

Outside the closed core {P,Q,R}, pure-zero paths end at A or C, priced 3 ceil(m/2); D is reachable only at even m, price 3m/2+1. Write v_m for the three shortest core costs in order P,Q,R. Direct initialization gives
    v_3=(6,5,6), v_4=(7,7,7), v_5=(8,8,9).
For q≥1, the formula is
    v_(3q)   =(4q+2,4q+1,4q+2),
    v_(3q+1) =(4q+3,4q+3,4q+3),
    v_(3q+2) =(4q+4,4q+4,4q+5).
Within the core the update is (min(Q+2,R+1),min(P+1,R+1),Q+2); the displayed formula is invariant under this recurrence. External injections into P and Q can occur only at odd m with costs (3m+3)/2 and (3m+1)/2, respectively. Through m=5 use the initial rows; for odd m≥7 the proposed P cost is ≤4m/3+2≤(3m+3)/2 and the Q cost ≤4m/3+5/3≤(3m+1)/2. So no injection improves the formula. The minimum core cost equals ceil(4m/3)+1 for m≥3; m=1,2 read the initial transitions. Comparing pure-zero paths proves R_m.

For m=3q≥9 the unique cheapest terminal is Q; outside paths cost strictly more. Tracing backwards from Q at 3q, the only shortest predecessor is P at 3q−1, then R at 3q−2, then Q at 3q−3 (with bits 0,1,0 in forward order). External injections are strictly more expensive at m=3q≥9 and m=3q−1 when applicable; since 3q−1 is even for odd q and odd for even q, for the latter compare the explicit P injection with v_(3q−1). At m=6 core Q also has unique predecessor path Q at 3, and direct initialization Q at 3 is uniquely 010. This proves the repeating word. The empty decoder has worst-case cost 3 ceil(m/2), so the leading minimax coefficient is 4/3 instead of 3/2, while the expected-loss decoder pays the smaller mean.

## Exact replay

1576233 literal pairs of independent words for m=2..14 (2579 predictions) verify the ball formulas. A maximum-distance dynamic program on every prediction up to m=18 verifies the minimax value and the unique repeating minimizer at m=9,12,15,18.

```python
def words(m):return [b for b in range(1<<m) if not b&(b<<1)]
def dist(s,b):
 x=s^b
 return x.bit_count()+2*(x&~(x<<1)).bit_count()
pairs=pred=0
for m in range(2,15):
 S=words(m)
 best=0
 for b in S:
  N1=N2=J=0
  for i in range(m):
   if b>>i&1:
    if 0<i<m-1 and not any(0<=j<m and b>>j&1 for j in (i-2,i+2)):J+=1
   else:
    w=sum(0<=j<m and bool(b>>j&1) for j in (i-1,i+1))
    N1+=w==1;N2+=w==2
  D=[dist(s,b) for s in S]
  c=[sum(d<=r for d in D) for r in (3,4,5)]
  assert c==[m+1-N1-N2,m+1-N2,m+1+J]
  best=max(best,c[2]);pairs+=len(S);pred+=1
 assert best==m+1+m//3
assert (pairs,pred)==(1576233,2579)
def worst(b,m):
 V=[0,-10**9]
 for i in range(m):
  B=b>>i&1;P=(b>>(i-1)&1) if i else 0
  N=[-10**9,-10**9]
  for s in (0,1):
   for a in range(2-s):
    d=B^s;old=P^a if i else 0
    N[s]=max(N[s],V[a]+d+2*d*(1-old))
  V=N
 return max(V)
for m in range(1,19):
 S=words(m)
 W=[worst(b,m) for b in S]
 r=min(W)
 assert r==min(3*((m+1)//2),(4*m+2)//3+1)
 if m>=9 and m%3==0:assert [b for b,w in zip(S,W) if w==r]==[sum(1<<i for i in range(1,m,3))]
```

## Crosswalk

[Q2 band decoder](https://github.com/eliottcassidy2000/each-problem/commit/07e33a738c21427db6e2f53d184dcd2a0e84611c) supplies the two-state score fiber; our metric refinement carries both the actual and predicted streams. [Radial moment kernel](https://github.com/eliottcassidy2000/math/blob/338b9aba1141e242e118d4551668c997ac3afd9f/01-canon/theorems/THM-1675-the-two-gmc2-residual-pieces-emp-and-cross-shell-transcendence.md) distinguishes a mean receipt from full radius data; [companion recurrence range](https://github.com/eliottcassidy2000/math/blob/1efff7e7572b90573a3471f19840f9c61a608f5a/04-computation/mersenne_connections_s90aq.py) distinguishes a bounded state recurrence from generic products. [One-return exact butterfly bands](https://github.com/eliottcassidy2000/each-problem/commit/9f058588a77bad667da5447bc8e43b8bda56669f) likewise require physical order moves, not arbitrary Hamming coordinate edits. This is a score-preserving named-arc risk theorem, not a Hamilton-path count guarantee.
