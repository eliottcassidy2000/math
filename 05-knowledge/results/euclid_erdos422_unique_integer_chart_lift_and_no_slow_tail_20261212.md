# Hofstadter Q: exact affine-chart lifts and no eventually slow tail

Two reductions for the [#422 contact-graph program](https://github.com/eliottcassidy2000/math/commit/43062836b227247237ce4f8706fb71ea36f9ffae). Neither assumes that the original Q orbit is known to exist indefinitely. For terminology, a slow sequence has increments 0 or 1, as in [Fox's work on a different recurrence that does admit slow solutions](https://cs.uwaterloo.ca/journals/JIS/VOL20/Fox/fox2.html).

## A residue chart determines at most one affine tail up to translation

Fix L=2h. An affine tail Q(n+L)=Q(n)+h is specified by Q(Lm+r)=hm+v_r+Lz_r with 0≤v_r<L. Fix the visible chart v and set q(Lm+r)=hm+v_r on integer arguments. For n=0,…,2L−1, let a and b be the classes of n−1 and n−2; set I=n−q(n−1), J=n−q(n−2), E_n=q(n)−q(I)−q(J). Subscripts of z below are modulo L.

The old binary carry test is the reduction mod 2 of the **exact** equations
```
2(z_n−z_I−z_J)+z_a+z_b=−E_n/h .
```
Indeed Q(n−Q(n−1))=q(I)−h z_a+L z_I, not just a congruence, and likewise for J. As n advances by 2L, all chart indices and E_n return to their original values. Thus these equations with integer z are necessary and sufficient for a formal affine tail satisfying the recurrence at all sufficiently large n: the true parent positions grow as n/2+O(1), so both are positive and in the affine range eventually. They do not impose the original seed.

Every matrix row sums to zero, so addition of a constant k to all z is a gauge (equivalently, translate the tail in time by 2Lk). Fix any z_r=0 and take any L−1 consecutive equations. The remaining square matrix has **odd determinant**: modulo 2 the equations are successive edges (a,b) of one cycle, with one edge omitted. This is a tree; deleting the gauge column makes its incidence matrix invertible by leaf elimination. Thus there is one rational candidate for the normalized lifts. It is valid if and only if it is integral and satisfies the other equations. In particular:
- no search over higher lift digits is needed after a chart passes the binary test;
- any rational candidate has odd denominator, but **binary consistency alone does not certify integrality**;
- every chart has at most one integer affine tail up to time translation.

This also explains why the one-dimensional gauge is the only freedom in the binary test and the exact test: the mod-2 tree minor forces full rank after fixing the gauge in both.

## No positive infinite Q solution is eventually slow

For an eventually well-defined positive integer solution, put Δ_n=Q(n)−Q(n−1) and I_n=n−Q(n−1). If Δ_n and Δ_(n−1) are both 0 or 1, the recurrence gives the identity
```
Δ_(n+1) = (2−Δ_n−Δ_(n−1)) · Δ_(I_n+1).
```
The two parent addresses at time n are I_n and I_n+Δ_(n−1). At time n+1 they are I_n+1−Δ_n and I_n+1. Each parent therefore either stays in place or reads the *same* one-step increment at I_n+1.

Suppose all sufficiently late increments are 0 or 1. Two successive zeros there would force another zero by the identity, since twice an integer can only be 0 among {0,1}. Induction would force Q to become a positive constant, impossible: eventually both parents would read that constant, making Q twice as large. So there are no successive zeros in the tail. If zeros occurred only finitely often, all late increments would be 1, making both parent addresses eventually constant and hence Q eventually constant, again impossible.

There are therefore infinitely many isolated zeros. Since I_(n+1)−I_n=1−Δ_n, I_n increases without bound, one at a time, and every sufficiently late plateau lasts at least two steps: its length is the distance between successive zeros. Choose a sufficiently late zero increment at index k. The plateau I_n=k−1 then has at least two consecutive times in the tail; the identity gives Δ_(n+1)=0 at both. This contradicts the absence of successive zeros.

Consequently an infinite positive trajectory of the actual recurrence must have infinitely many negative increments or jumps of at least two (or both). This does not say which, does not settle indefinite existence for the genuine seed, and does not rule out affine tails whose within-period jumps are not slow.
