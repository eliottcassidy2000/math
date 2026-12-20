# A rational deficit machine for every reciprocal-base ticket bank

This extends [the two overlap carry tables](https://github.com/eliottcassidy2000/math/blob/76e2472783c67c6b1011c0fbc7fdb9c8d880f987/research/gilbreath-ferrers-overlapping-ticket-carry-counterexample.md) and [Euler's global stochastic optimum for nine tickets](https://github.com/eliottcassidy2000/math/blob/8c8db701b30a80e1ab4e5d2a477e1ca6734ebe36/research/euler-ferrers-nine-ticket-overlap-global-optimum.md). It gives exact averages for every bank without enumerating indefinitely deep spend words or assuming separation.

Let r=1/b for integer b>=2, N be total tickets, D the distinct subset digits. First work in digit units, so U=sum_(i>=1)b^(-i)D is in [0,N/(b-1)]. Let M=floor(N/(b-1)). On a usual base-b digit a update the subset of possible carries by
```
S'={b e+a-d : e in S, d in D} intersect {-1,0,...,M}.
```
For each unit block k=0,...,M start at S={k}. A subset state S describes the compact set F_S of f in [0,1] for which e+f is representable for some e in S. The update follows by multiplying by b, retaining a bounded remaining digit sum. Conversely an infinite walk in the subset graph has a compatible infinite carry path (the finitely branching path tree has vertices at all depths), and the bounded remainder tends to zero. Keeping -1 allows an ordinary residual equal to one at terminating endpoints. Include either digit expansion at such endpoints.

## The complete hole register

Discard states that have no infinite path by repeatedly deleting states with no surviving child. For each remaining S let L_S,R_S be the endpoints of its hull. Choose the smallest viable digit for L_S or the largest for R_S at every step. This is lexicographically optimal, hence numerically optimal. The resulting digit stream is eventually periodic in the finite deterministic graph, so both endpoints are rational.

The child on digit a contributes the scaled copy (a+F_(S'))/b. Distinct child hulls are in distinct ordinary base-b cells, so their interiors never overlap, even when the *original ticket-digits* overlap. List their positive intervening gaps H_S, with multiplicities, in the parent scale. Between consecutive nonempty root hulls in their unit blocks also list their intervening gaps. Every open hole then occurs once, either as a root gap or as a named member of H_S scaled by b^(-j) along a path of j deterministic transitions from a root. A positive-length hole cannot stay inside nested cells forever. Thus this finite register gives every hole exactly; it preserves the positions of the two endpoints when a rejected digit cylinder alone would lose them.

Let A_ST count digits taking S to T, and let g_S(s)=sum_(ell in H_S) ell^s. For s>1 the vector of sums of s-th powers of all holes within hulls is precisely
```
G(s)=(I-b^(-s)A)^(-1) g(s).
```
The inverse exists since each row of A sums to at most b. Scale lengths back by (b-1)/N and include root gaps. For a uniform budget in [0,1], the positive q-th moment of its deficit is then the hole sum at s=q+1 divided by q+1. In particular every integer-order moment is rational and exactly computable with just a finite linear system; the tail at any positive rational tolerance is also exact, since once b^(-j) times the largest possible hull gap drops below that tolerance, all later terms vanish. Each retained contribution is (length-tolerance)_+.

The zero-deficit mass can be computed separately by ordinary uniformly random base-b digits. The probability of surviving indefinitely is the probability of reaching a closed surviving component from the initial state, with the deleted states treated as failure. This uses a finite Markov chain with digit probabilities 1/b; in a closed surviving component every digit continues, so it supplies an actual interval. Conversely if no such component is reachable, the survival probability tends to zero (in finitely many states there is a uniform positive chance of failure in a bounded number of steps). Thus positive mass is equivalent to having interior in this model. This is another finite rational calculation, not a dimension argument.

## All nine-ticket means, without a cutoff

Exact endpoint periods and rational elimination at b=8 give the following means (all compared on the same normalized [0,1] budget):
```
(1,1,7)    10985/153009
(1,2,6)      130/8217
(1,3,5)       65/11826
(1,4,4)       65/2124
(2,2,5)     3025/286578
(2,3,4)       25/4941
(3,3,3)        2/45
```
The previously established generating functions at s=1 also give a sharp geometric distinction: (1,3,5) has total hole length one, so no interval at all; (2,3,4) has total hole length 2/9 and therefore zero-deficit mass 7/9, despite the identical first-digit gap multisets. This is an exact synthetic within-class comparison. It says nothing about prime gaps or the weights of unrelated panels in a different observation model.
