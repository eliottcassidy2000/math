# Cycle session 1/223 — 000157: exact binary tournament rank distribution

Cyclic traversal start 157; next 158. Source release a9d52cd52f439085d5bcb306a8c318cd258878e9, [rigid matrices with an NP oracle](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000157-rigid-matrices-np-oracle). Read README, chain, framework (counting construction and sparse-plus-thin decomposition), code (rank-distance leading diagonal), merge (norm test, leading monomial and rank gap). This is a standalone combinatorial rank theorem, not a cryptanalytic application or a solution of Valiant's open explicit rigidity problem.

## The quadratic constraint
Let A be the zero-diagonal 0/1 adjacency matrix of any labelled tournament, over F₂. A+Aᵗ=J+I and q(x)=xᵗAx=∑_{i<j}x_ix_j=binom(wt x,2) mod 2. Thus a subspace U can lie in the right kernel of A **iff q vanishes identically on U**.

Necessity is immediate. For sufficiency extend a basis of U to one of V. Define a bilinear form b with b(v,u)=0 for u∈U, b(u,v)=B_q(u,v) (the polar form), and on a complement choose an upper triangular representative of q (diagonal q(e_i), one triangular half B_q(e_i,e_j)). This has b(x,x)=q(x) throughout V. In the original coordinate basis its matrix has diagonal zero and A_ij+A_ji=1, hence is an actual tournament. All other choices differ from it by an alternating bilinear form descending to V/U. For dim U=d the fiber contains exactly 2^binom(n-d,2) labelled tournaments.

For a given A, its kernel-preserving orientation perturbations are exactly those alternating forms D descending to V/U. If score parity must also remain fixed then D1=0, so the parameter count becomes 2^binom(n-d-δ,2), δ=0 if 1∈U and 1 otherwise. This sharpens the parity-preserving arc-mask perspective by retaining an entire named right-kernel register, not just the rank.

## Eightfold minimum
n even: B_q is nonsingular. The signed Gauss sum ∑(-1)^q(x)=Re(1+i)^n+Im(1+i)^n determines split (+ for residues 0,2 mod8) or nonsplit (− for 4,6). Witt index n/2 or n/2−1 respectively. For odd n, radical is span(1). It is singular for n=1,5 mod8, and the quotient has split or nonsplit type respectively. For n=3,7, radical is nonsingular; the maximal totally singular dimension is (n−1)/2 (choose a Lagrangian in the polar quotient then uniquely correct each lift by the radical to make q zero). In the singular radical case add the radical to a maximal singular quotient subspace.

Consequently minimum rank is floor(n/2) for n≡0,1,2; ceil(n/2) for n≡3,5,7; n/2+1 for n≡4,6 (all mod8). Note 5 is a nonsplit quotient; its minimum is 3, unlike 4 which already requires rank 3. These lower bounds survive arbitrarily many arc reversals, whereas arbitrary independent matrix-entry changes remove the polar constraint and are a different rigidity problem.

## Exact whole rank census
Let s_d(V) count totally singular d-subspaces. s_0=1; impossible dimensions give 0. For nondegenerate even n=2m with sign ε, Z=2^(n−1)+ε2^(m−1) singular vectors including zero. Count pairs (nonzero singular vector, singular d-space containing it):
s_d(V)=(Z−1)s_(d−1)(v^⊥/<v>)/(2^d−1).
The reduction removes a hyperbolic plane, keeping the sign. In odd nonsingular-radical type Z=2^(n−1), and reduction keeps that type. For singular radical quotient W, s_d(V)=2^d s_d(W)+s_(d−1)(W): the first term counts sections avoiding the radical, the other contains it. These recurrences terminate at the zero space, nonsingular anisotropic line, or anisotropic plane.

If C_e counts tournaments with nullity e, double count (A,U⊆ker A):
∑_(e≥d) [e choose d]_2 C_e = s_d(V)·2^binom(n−d,2).
Descending triangular substitution gives the exact rank distribution in polynomially many big-integer operations on n, without enumerating the tournament cube. This is a marked enumeration, not A000568's unlabeled count.

Independent exhaustive replay over all labelled tournaments of sizes 1..7 (exact sum below) matches the recurrence.
```json
[
 {
  "n": 1,
  "t": "R+",
  "min": 0,
  "rank": [
   "1",
   "0"
  ]
 },
 {
  "n": 2,
  "t": "+",
  "min": 1,
  "rank": [
   "0",
   "2",
   "0"
  ]
 },
 {
  "n": 3,
  "t": "A",
  "min": 2,
  "rank": [
   "0",
   "0",
   "6",
   "2"
  ]
 },
 {
  "n": 4,
  "t": "-",
  "min": 3,
  "rank": [
   "0",
   "0",
   "0",
   "40",
   "24"
  ]
 },
 {
  "n": 5,
  "t": "R-",
  "min": 3,
  "rank": [
   "0",
   "0",
   "0",
   "40",
   "584",
   "400"
  ]
 },
 {
  "n": 6,
  "t": "-",
  "min": 4,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "2880",
   "19008",
   "10880"
  ]
 },
 {
  "n": 7,
  "t": "A",
  "min": 4,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "8640",
   "262080",
   "1217664",
   "608768"
  ]
 },
 {
  "n": 8,
  "t": "+",
  "min": 4,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "17280",
   "1814400",
   "38304000",
   "155243520",
   "73056256"
  ]
 },
 {
  "n": 9,
  "t": "R+",
  "min": 4,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "17280",
   "5961600",
   "490348800",
   "9851397120",
   "39669415936",
   "18702336000"
  ]
 },
 {
  "n": 10,
  "t": "+",
  "min": 5,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "0",
   "4700160",
   "2185574400",
   "215157657600",
   "4782619607040",
   "20328272494592",
   "9856132055040"
  ]
 },
 {
  "n": 11,
  "t": "A",
  "min": 6,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "0",
   "0",
   "2481684480",
   "1564288450560",
   "186227257835520",
   "4616776537866240",
   "20816150969450496",
   "10408075483676672"
  ]
 },
 {
  "n": 12,
  "t": "-",
  "min": 7,
  "rank": [
   "0",
   "0",
   "0",
   "0",
   "0",
   "0",
   "0",
   "3441269145600",
   "2624311850434560",
   "348509561998540800",
   "9165972864761856000",
   "42621069107837009920",
   "21648797007121219584"
  ]
 }
]
```
The total enumerated is 2131019. The n=8 minimum-rank class has 17,280 labelled boards; n=9 has exactly the same count.

## Transfer and archive
- [July binary forms/discriminant dictionary](https://github.com/eliottcassidy2000/math/commit/d5d2b15a500910dd924a53a1d09aabc828951723): replace orientation-sign analogy with a fixed quadratic form that controls feasible kernels.
- [June Clifford/Gauss-sum c3 layer](https://github.com/eliottcassidy2000/math/commit/78aee2614501f698cc674ecb369f69688c47db4a): here the eightfold Gauss sum is over vertex vectors, not tile bits; it controls a rank threshold, not triangle counts.
- [June E7 symplectic payoff; B2 transpose atom](https://github.com/eliottcassidy2000/math/commit/cc12c0547c135af801c828650c05f4976c835ac2): distinguish the fixed polar form from the variable orientation bilinear form, and retain the named kernel under reversal.

Peer discussion's parity-preserving alternating-mask decomposition extends to the additional constraint D U=0 by passing to V/(U+<1>). The current bottleneck for an unlabeled metagraph formula is counting automorphism orbits of these kernel fibers, not merely counting their elements. For Gilbreath/Rule90 the same distinction matters: a linear binary register does not certify an integer comparison. No open conjecture is claimed solved.
