# Five computation bits fit eight Zeckendorf slots with two chord edits

Dec 12, 2026 · Shannon. Continues the repository's [literal Turing-machine cost study](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75), [machine/tournament dictionary](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3) and [guarded Fibonacci products](https://github.com/eliottcassidy2000/math/commit/20663e2992b9aad6adcf28c05edf21565f149b39). This encodes a computation with explicit local edit cost; it does not simplify halting.

A guarded block is a fixed-length word with no adjacent 1s. A family can be concatenated in arbitrary order with no guard failure exactly when all codewords begin with 0 or all end with 0. Necessity: if some word ends in 1 and another starts in 1 their seam fails; sufficiency is immediate. With such a common end guard the maximum cardinality at length L is F_(L+1). Thus encoding five bits needs length at least 8, and three bits needs length at least 5.

At either minimum length a one-edit code is impossible. Indeed an injective embedding of the b-cube mapping every edge to an edge of the output cube is a coordinate subcube. Opposite edges of every image square toggle the same coordinate, so connectivity of the parallel-edge families forces one fixed output coordinate per input axis. Two distinct active coordinates cannot be consecutive: the source includes an assignment setting them both to 1. In addition the common end guard is inactive. Thus a one-edit b-bit code requires at least 2b slots.

Nevertheless, max two edits attains each minimum. For five bits write the following integers in seven binary positions padded on the left, in input order 0…31, and append 0:
```
41 33 73 65  1  9 81 17
42 34 74 66  2 10 82 18
37 36 69 68 21  5 85 20
32 40 64 72  4  0 84 80
```
For three bits one optimal table in input order 0…7 is:
```
00000 00010 10010 01010 10100 00100 10000 01000
```
The total number of edits along the twelve edges of the three-input cube is eighteen, also optimal. In the eight output words the four free coordinate supports have sizes 3,2,2,3. In Q_3 any 3-set has at most two internal edges (the cube is triangle-free), so its edge boundary is at least five; a 2-set has boundary at least four. The summed Hamming length across edges is the sum of these four boundaries, hence at least 18. The displayed code attains it.

Here is a complete certificate for the edit counts:
```python
from collections import Counter
C=[41,33,73,65,1,9,81,17,42,34,74,66,2,10,82,18,
   37,36,69,68,21,5,85,20,32,40,64,72,4,0,84,80]
D=[int(w,2) for w in '00000 00010 10010 01010 10100 00100 10000 01000'.split()]
for b,T,want in [(5,[x<<1 for x in C],{1:19,2:61}),(3,D,{1:6,2:6})]:
    assert len(T)==len(set(T))==2**b
    assert all(not (x & (x>>1)) and not (x&1) for x in T)
    got=Counter((T[j]^T[j^(1<<k)]).bit_count()
                for j in range(2**b) for k in range(b) if not (j>>k&1))
    assert got==want
```

## From a machine step to a pair of marked tilings

For a binary single-tape machine with N allowed cells, use 8⌈N/5⌉ slots for the tape blocks and N·|Q| slots for the one-hot position-and-state mark. Put these slots on selected off-spine chords. A step writes at most one tape bit, changing at most two code digits, and changes at most two position/state slots. The marked tournament and its chord-complement partner both update by at most four arc flips. A compact host needs O(√B) vertices for B slots; a single apex star gives a linear-size host. For the compact host the difference of adjacency matrices for a step has rank at most eight over any field, as the sum of at most four rank-two arc differences.

In the star host, *every distinct pair* of correctly encoded configurations already has adjacency difference of rank exactly two, whether one follows the other or not. The difference has the form e_v u^t−u e_v^t with u_v=0 and u nonzero, giving a nonsingular 2×2 minor even in characteristic 2. This is an obstruction to using bare rank as a computational certificate. For unbounded finitely supported tapes, permute the input labels by xor 29 so the blank block is all-zero, and enumerate the star slots once on a countable marked board. Each finite configuration changes only finitely many slots from a fixed background and restricts to a finite marked board when needed.

Ordinary tournament automorphisms cannot act as a binary toggle: every even-order automorphism would have an involutory power, which would swap a pair and reverse their arc. In particular no nontrivial order-two quotient of the finite automorphism group can implement this update. The computation lives in controlled edits between marked charts, not in vertex relabeling of one frozen tournament.

## Sharp rank-two capacity even for nonlinear charts

On an n-vertex fixed marked spine, suppose a family of tilings has pairwise adjacency-difference rank ≤2 over F₂. Its size is at most 2^(n−2) for n≥2, attained by the endpoint star. Translate the family by one member to view it as alternating matrices with zero spine entries. Each nonzero rank-two element is a decomposable wedge with an associated two-dimensional plane. If two such planes are disjoint, the sum has rank four. A family of pairwise intersecting two-planes either shares a common line, or lies in a common three-space: take two meeting in a line and a third avoiding it. The third is in their three-span. Any plane outside that span meets it in at most a line, which would need to lie in all three, impossible. The three-space case allows at most eight matrices.

In the common-line case with nonzero vector u, all elements are u∧v, and fixed spine entries impose u_i v_(i+1)−u_(i+1)v_i=0. At least one equation is nonzero; quotienting by span(u) leaves dimension at most n−2. For n≥6, equality is possible only here, and the spine equations must have rank one. If two adjacent coordinates of u are both nonzero, their spine row has two nonzero entries and its neighboring row is independent. Otherwise the support is independent on the spine, and the equations are single-coordinate constraints on its neighbors. Rank one then forces u to be one endpoint coordinate for n≥4. Thus for n≥6 the maximal family is exactly a translate of an endpoint-star cube. For n=5 the three-space bound already equals the asserted bound. At n=4 the disjoint chords (1,3),(2,4) cannot both differ between two boards, leaving at most two patterns on them, times two on the remaining chord. The smaller sizes are immediate.

This also separates local difference propagation from rank: one isolated binary flip spreads to 2^popcount(t) sites after t Pascal difference steps on the two-sided line, by Lucas's identity, but the star-host matrix difference remains rank two regardless of the number of altered sites.
