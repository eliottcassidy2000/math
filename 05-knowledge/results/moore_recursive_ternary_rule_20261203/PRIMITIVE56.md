# The nine primitive degree-56 actions narrow to seven

Using the classification data in [GAP PrimGrp, degree-56 block in gps1.g](https://github.com/gap-packages/primgrp/blob/master/data/gps1.g), there are nine primitive degree-56 actions up to permutation conjugacy: five of PSL(3,4) type (the simple group, its three index-two extensions in the list, and its index-four extension), A8 and S8 on triples, and A56 and S56 in the natural actions. The invariant-dimension condition in the main note excludes both triple actions. The seven survivors of that filter fall into two different cases:

* The two natural actions are doubly transitive, with a 55-dimensional standard module. The dimension test cannot exclude them.
* In each PSL(3,4)-type action, the ten-neighbor orbital is the Gewirtz parameter graph, strongly regular (56,10,0,2). The audit checks the orbit lengths 1,45,10, symmetry and both common-neighbor counts directly from the library generators. Its spectrum is 10 on constants and 2,−4 of multiplicities 35,20; calculate from A²=8I+2J−2A and trace zero. The action has rank three, so the two nonconstant constituents have dimensions 35 and 20 and pass the divisibility test. In this case all 1540 transition slots must preserve the same ten-neighbor orbital; this gives a specific new constraint beyond primitivity.

## A negative test and the next integer constraint

Each row of a valid ternary rule consists of identity and 55 distinct derangements whose permutation matrices sum to J. I tested the relaxation over F₂: whether J−I belongs to the binary linear span of all the derangement matrices of the group. It does in all five PSL-type cases. In library order the derangement counts and binary ranks are respectively 8280/1278, 19080/1408, 17520/1442, 20880/1568 and 40920/1570. This is a failed obstruction, not an actual row. The next exact local test is existence of a **0–1** subset summing to J−I over the integers, or equivalently a 55-clique of pairwise noncoinciding derangements. Even a passing row will then need to couple with the others by the reciprocal and two-hop equations.

Replay with Node:

    node primitive56.js gps1.g

Use GAP PrimGrp gps1.g with Git blob 78fe85c09f180028f3752535d044d65132e145a8. The code reads cycle notation as data and does not execute GAP source. The completeness of the nine catalogued actions is imported from PrimGrp, not reproved here; the orbital and binary computations are replayed directly.
