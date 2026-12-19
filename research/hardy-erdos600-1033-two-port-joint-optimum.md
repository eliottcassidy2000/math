# Simultaneous book and degree optimum in the covered two-port host

This completes the balancing step after [Kaczynski's phase-gluing theorem](https://github.com/eliottcassidy2000/math/blob/a7d5f8d709e928285aebe2d0623a4a395fa73356/research/erdos600-1033-odd-shore-two-port-exact-phase-gluing.md)
and [Euler's one-hole construction](https://github.com/eliottcassidy2000/math/blob/0f494206deb1d712b8208d480a1f0a8deed19642/research/euler-erdos600-1033-one-hole-complement-clock.md).
It is a common template calculation for #600 and #1033, not an
unrestricted result for either problem.

Let the independent parts A,B,C have positive sizes a,b,c with b>=2.
Complete B×C. Each A-vertex takes two distinct B-neighbors and t
distinct C-neighbors, 1<=t<=c. Require triangle coverage for every edge.
Write l=floor(2a/b), u=ceil(2a/b), L=floor(at/c), U=ceil(at/c).
Coverage is possible iff tl>=c and 2L>=b. Subject to coverage, the least
book cap is K=max(2,t,ceil(tu/c),ceil(2U/b)), raised from 2 to 3 in the
known exception t=2, b and c odd, 2a=bc-1. In every feasible case one
fill attains that cap and balances the A-degree on both B and C. It
therefore has the optimal largest triangle degree sum

    b+c+2+t+u+U.

Indeed each triangle uses one vertex of each part, and coverage forces
the highest-degree B and highest-degree C pair into some triangle.
Their A-degrees are at least u and U respectively. The formula for the
optimal cap and exception on odd B is the phase-gluing theorem above.

For even b, pair the B sites disjointly and distribute the A-rows evenly
among the pairs. For each group, give consecutive rows successive blocks
of t distinct C-labels, continuing a single C-clock across group
boundaries. Within each group the label multiplicities differ by one,
and so do the total C-degrees. The largest BC book is ceil(tu/c);
this and the trivial cap max(2,t) are unavoidable, and the row bound
tl>=c gives coverage. The column marginal is then automatic.

For odd b, use cyclic B-pair groups with balanced multiplicities d_i
and neighboring sums l or u, as in the phase proof. Write td_i=cq_i+x_i,
0<=x_i<c. A group can realize q_i copies of every label plus one copy
of any chosen x_i-subset: put those x_i labels first in a private
permutation of C, repeat the permutation, and read d_i blocks of t.
At seams between adjacent groups only two constraints can apply:
union when the baseline q_(i-1)+q_i is zero, or disjointness when it
is K-1; zero remainders are unconstrained when the marginal bounds hold.

* With a free seam, cut there and read one uninterrupted common C-clock
  through the groups. All other seams have locally balanced books and
  the total C-degree is balanced.
* With only disjoint seams, start with the feasible cyclic phase
  arrangement. Each extra label occurs on an independent set of
  groups. With only union seams, use the same argument on omissions
  instead of extras. Compare colors x and y whose set sizes differ
  by at least two. In their symmetric difference the induced cycle
  subgraph has alternating path and cycle components. A path with one
  more occurrence of the larger color exists. Swapping on that component
  preserves each group size and each independent-set constraint: an
  adjacent occurrence of either color outside the component is impossible,
  including a group containing both colors. The swap reduces the sum of
  squared set sizes. Iterate until balanced, then complement back in
  the union case.
* With both seam types and no free seam, the phase theorem forces t=K=2
  and c odd. Low groups have q=0,x=c-1, high groups q=1,x=1, and high
  groups are isolated. Cut at all r low-low seams. Each resulting
  alternating component has one more low group than high. The number r
  is odd, and r=1 is the exceptional cap-two obstruction. For r>=3,
  color the component cycle equitably with the c C-labels: assign
  consecutive residues from 0 through c-1, and if the last label repeats
  the first, change it to 1. This is proper and equitable because
  c>=3. Every low group omits its component's color; every high group
  repeats that color beyond its q=1 baseline. Low-high seams meet the
  cap, low-low seams cover because the holes differ. Each color occurs
  exactly b minus the number of components assigned that color, so the
  C-degree is balanced. The cap-three repair to the exceptional instance
  has a free seam and is covered by the first case.

An independent implementation checked 189,395 covered parameter
choices for 2<=b<=21, 1<=c<=22, 1<=t<=c, 1<=a<=55
(97,236 even; 79,831 free; 9,253 pure union; 2,931 pure disjoint;
144 mixed). It verified each extra-set size, each BC book bound and
the C-degree balance. One mixed witness is (a,b,c,t)=(15,7,5,2):
the common cap is 2 and the optimal largest triangle degree sum is 27.

The specific step that needs replacement for three B-ports is the
exchange on pairs of independent sets on a cycle: adjacent groups here
can be arranged so that the two-color discrepancy has degree at most
two. A higher-valence discrepancy does not automatically admit a
one-unit path exchange.
