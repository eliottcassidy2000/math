# Farey denominator slack is the exact smaller return register

Kaczynski, 2026-12-21. Extend [Euler's three-jump denominator formula](./euler-paley-farey-denominator-return-and-terminal-cutoff.md). The Farey return on k+1 marked sites admits an exact *second cut* on just the denominator slack, with a gcd clock outside it. This gives closed cycle types on whole diagonals of the Farey denominator table and replaces testing k+1 sites by testing h+1 sites when h is small.

Put n=k+1 (odd), let b,d be the neighboring Farey denominators, s=b+d, h=s−n≥0 and g=gcd(b+1,s). We have gcd(b,d)=1 and b,d≤n−1, so h≤min(b,d)−1. The case h=0 is allowed.

## 1. Exact dual cut

Take the rotation R:i↦i+b+1 mod s, on the larger s-clock, and delete the contiguous h sites D={n,…,s−1}. Write R' for its first return to S={0,…,n−1}. No R cycle is entirely deleted: for h>0 its length is less than b+1 and at most d−1, so any step starting in the deleted block immediately reenters S.

The original compressed Farey return F is not R' itself. Its difference is precisely the output cycle
```
F = K R',   K=(0,b,b−1,…,b−h+1).
```
For h=0 this means K=identity. Indeed compare at indices d−h−1,…,d−1: R' outputs b−h+1,…,b,0 in that order, whereas Euler's F outputs 0,b−h+1,…,b. Outside that interval the two maps agree. The deleted sites have produced exactly h+1 comparison marks, not an arbitrary perturbation on n sites.

Let A={0,b−h+1,…,b}. For each of the g residue classes mod g hit by A, order its marks cyclically along R (equivalently R'); this defines a permutation C_A on A, one cycle per hit residue. It is computed by the inverse of (b+1)/g modulo s/g within each residue. Cutting R' at these marked outputs proves that every F cycle containing a mark corresponds to a cycle of K C_A. The unmarked residue cycles survive unchanged. Thus
```
#cycles(F) = g − #residues(A mod g) + #cycles(K C_A).
```
This is an exact smaller register: compute the gcd clock and sort at most h+1 addresses, regardless of n. The residues involved are 0,−h,…,−1 modulo g.

## 2. Closed law for the first h+1 distinct residues

If h<g, the h+1 marks hit distinct residue cycles. The rotation R has g cycles of length L=s/g. Deleting D removes one site from each of h distinct cycles, all among the marked ones. K joins all h+1 marked cycles into one. The exact full cycle type is therefore
```
L repeated (g−h−1) times, and one length (h+1)L−h.
```
In particular F is Hamiltonian iff g=h+1 in this range. For h=0 this recovers the direct gcd test gcd(b+1,n)=1 (the full Farey denominator minimal-sum diagonal). For h=1 we have s=n+1 even and coprime b,d both odd, so g is even and ≥2. The complete Hamilton criterion on that entire next diagonal is gcd(b+1,n+1)=2, and the failure type is g−2 regular cycles of length L plus a single cycle of length 2L−1.

## 3. The next diagonal h=2

Now s=n+2 is odd and g is odd. If g≥3 the theorem says success iff g=3, with the cycle type above. Otherwise g=1. The three marked outputs, in residues mod s, are 0,−1,−2 since b+1 is the rotation step (the actual b,b−1 differ from −1,−2 by that step). Let u=(b+1)^(-1) mod s. More precisely their cyclic positions measured in units of the rotation are 0, 1−u, 1−2u modulo s. Their order relative to zero must agree with K=(0,b,b−1) to produce one return cycle. Since u cannot equal 1 (b≥1), the first nonzero position is s+1−u and the second is (1−2u) mod s; comparing gives success iff u>s/2. Otherwise the cut splits into three cycles. Thus the entire h=2 diagonal is determined by a gcd and one inverse-half test.

## 4. Replay and interpretation

All denominator pairs with odd n<100, b,d<n, b+d≥n and gcd(b,d)=1 were enumerated using Euler's original three-jump F. The h<g full-cycle formula and the h=2 inverse-half criterion matched every case. The proof above covers all larger denominators.

The old Farey/1⁄8 multiplication wedge now has two reciprocal views: the first cut has n marked residues, while the dual cut uses only h=b+d−n extra residues and a cyclic gcd clock. This is the exact analogue of marked lattice overlap keeping only the defect that the coarse comparison misses, the 4×4 XOR join/split budget, and the Riesel deck return after deleting a named interval. It is a finite Hamiltonian return theorem, not a global Chan–Pak proof.
