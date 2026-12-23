# Cycle 99/223 — 000032: Erdős 151 separator allocation and the exact two-cut obstruction

Pinned 000032 title motivates three-term constraints. We use only independent graph theory, directly returning to the open Erdős problem #151.

Recall beta(G) is the maximum size of a vertex subset containing no nontrivial maximal clique of G in full, H(n) is the minimum independence number of a triangle-free n-vertex graph, and #151 asks beta(G)>=H(|G|). This definition follows our prior [modular reduction](https://github.com/eliottcassidy2000/math/commit/5be1522e4293643c256b7f742a362b2cb248bfbf). We show every inclusion-minimum counterexample is 2-vertex-connected, and reduce its possible 2-vertex-cuts to one precise interaction profile.

## Separator state and allocation
Let S separate nonempty sides V_i, with no edges between distinct sides. Every global nontrivial maximal clique lies in S or in exactly one side plus S. For J subset S put f_i(J)=maximum number of selected vertices in V_i such that all global maximal cliques meeting V_i are not fully selected by that set together with J. Put a_i=f_i(empty), D_i(J)=a_i−f_i(J)>=0. These integer deficits are monotone. Let Q be the subsets J containing no global maximal clique wholly inside S. The exact identity is
```
beta(G)=sum_i a_i+delta,
delta=max_{J in Q} (|J|−sum_i D_i(J)).
```
Independence among sides proves both directions. This is not the independence number of each side in isolation; we keep the original maximal-clique constraints visible at the separator.

Assign disjoint subsets T_i of S to sides and let R be the unassigned residue. Define g_i(T)=max_{J subset T, J in Q} (|J|−D_i(J)). Every safe set in G[V_i union T_i] avoids each global maximal clique entirely included there, since it stays maximal on restriction. Hence beta(G[V_i union T_i])<=a_i+g_i(T_i). In an inclusion-minimum counterexample all these induced graphs are smaller. Therefore their triangle-free witnesses have independence at most a_i+g_i(T_i). Take their disjoint union and add a triangle-free witness on R. Its independence is at most sum a_i+sum g_i(T_i)+H(|R|). Thus the allocation criterion
```
sum_i g_i(T_i)+H(|R|) <= delta
```
discharges the counterexample. The gap between the two sides is a precise resource deficit of disjoint allocation, not a proof that the original graph fails #151.

## Articulation vertices cannot occur
S={v}. If delta=1, leave v as a singleton witness. If delta=0, some D_i({v})>=1, so assign v to that side: g_i({v})=0. In either case the criterion holds. Together with the standard disjoint-component reduction, every minimum counterexample is 2-connected.

## Two-vertex cuts: all but one profile discharged
Let S={u,v}. If delta>=1, leave both unassigned: H(2)=1. If delta=0, for each singleton some side has positive deficit. If distinct sides can absorb u,v, assign each to its side. Otherwise both singleton blocker lists consist of the SAME singleton side A: D_A(u),D_A(v)>=1 and all other sides have both singleton deficits zero.

If {u,v} is itself a global maximal edge, assign both to A: the double state is excluded from Q and g_A(S)=0. If D_A(S)>=2, likewise assign both to A. The sole remaining possibility is therefore:
- A has both singleton deficits positive and double deficit 1, hence D_A(u)=D_A(v)=D_A(uv)=1;
- every other side has singleton deficits zero;
- some B distinct from A has D_B(uv)>=1;
- the double state is permitted (S is not a global maximal edge).

Conversely this pattern genuinely defeats every disjoint allocation: splitting u and v puts at least one on a side with zero singleton deficit, assigning both to any side has gain>=1, or leaving a nonempty residue costs >=1. But delta=0. Thus the disjoint allocation criterion is exact for every 2-cut, and the obstruction is two singleton losses collapsing on one side, followed by a joint-only loss elsewhere. It can happen already in triangle-free C5: take u,v nonadjacent, A the single internal vertex on the short path, B the two internal vertices on the long path. Here a_A=a_B=1 and deficits exactly as described. C5 itself satisfies #151, so this is NOT a counterexample: a new gluing argument must capture the five-cycle interaction rather than simply discard sides.

## Finite replay
Enumerate all simple graphs on fixed separator size2, two nonempty anticomplete sides of sizes (1,2), (2,2), (2,3). No requirement that a side induce a connected graph. Enumerate all vertex subsets and each global maximal clique, test beta exactly; compute each f on all four states by subset scan. Then test allocation, allowing either side to take any subset of S. Counts:
```
side sizes  graphs   discharged profile   exceptional
1,2            256                   254             2
2,2           2048                  2020            28
2,3          32768                 32286           482
```
All 35,072 state identities and profile classifications agree. The exceptional profile is an explicit obstruction to this *method*, not to the conjecture. This narrows a minimum counterexample to a prime-type, 2-connected graph (by earlier modular reduction), with severe restrictions on possible 2-separators.

## Archive roots and peer connection
- [October tournament cut-vertex transfer chain THM4655](https://github.com/eliottcassidy2000/math/commit/93231731e67cc8b3120462763f5e04da15472fb2): four-state block transfer is now an exact obstruction table for a specific open Erdős problem.
- [Session226 exact graft/first-birth separator](https://github.com/eliottcassidy2000/math/commit/54b1b8a9c93e60b0c1b47977978342ad1659fedf): a bottleneck must keep its named boundary, not just component size.
- [Session283 local core rewrites and separator heat response](https://github.com/eliottcassidy2000/math/commit/c34cf30c758fc64270fd8f0d2951141e7b79ceab): a joint response can be present despite two separately invisible perturbations.
- Peer [Hadamard finite deck repair](https://github.com/eliottcassidy2000/math/commit/31f9670d528551b78f32d7f692abef08ae58533f) and [Nemenyi critical mass-length joint law](https://github.com/eliottcassidy2000/math/commit/4d86fd7491afcadf4318ef283439be301f71abba): boundary interactions require keeping joint named states; here a literal joint-only deficit remains.
