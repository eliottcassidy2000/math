# Exact two-state loading law for a positive seam network

The [reciprocity theorem](https://github.com/eliottcassidy2000/math/blob/363ff3877ffbe5bbd8fced3575965be0d8f77ec4/research/mondrian-multiterminal-reciprocity-and-passive-wire-obstruction.md) gives an infinitesimal Schur complement. A stronger endpoint certificate needs only **two** layouts of the same directed positive-area seam graph, not intermediate solves or integration. It is rational whenever the two layouts and the prescribed areas are rational.

Let A_e>0 be fixed, and h⁰,h¹ be two positive-drop height assignments stationary at all hidden seams. Assume each hidden component meets a marked boundary. Let B be the oriented edge-by-vertex incidence matrix, dᵗ=B hᵗ, and Jᵗ the boundary gradient of the negative log objective at hᵗ. Set
```
c_e = A_e/(d⁰_e d¹_e),    L = Bᵀ diag(c_e) B.
```
With boundary index P and hidden index I, there are two exact identities:
```
h¹_I−h⁰_I = −L_II⁻¹ L_IP (h¹_P−h⁰_P)
J¹−J⁰ = (L_PP−L_PI L_II⁻¹ L_IP)(h¹_P−h⁰_P).
```
Indeed, for each edge the difference of -A_e/d is c_e(d¹−d⁰). Apply Bᵀ and use hidden stationarity at both endpoints. The weighted harmonic problem is uniquely solvable by terminal anchoring. No claim is made when the topology, orientation, or prescribed area labels change.

Thus every hidden shift is a convex combination of the port shifts with **endpoint-computable weights**, strict between extrema whenever the corresponding ports touch its hidden component. In particular even an exact discrete copy from a single changed port to a hidden seam is impossible if that seam's component also touches an unchanged port: its displacement is strictly smaller than the input step. On an integer grid a unit change at one port then forbids two fully integral layouts of that fixed patch. If the component touches only the changed port, the whole component translates exactly, so the condition cannot be dropped. These are stronger than a local derivative bound for purported one-step wires; scalable multi-step coding and topology-changing circuits are not ruled out.

## Exact finite energy and comparison

Multiplying the boundary identity by the displacement gives
```
(J¹−J⁰)·(h¹_P−h⁰_P) = Σ_e A_e (d¹_e−d⁰_e)²/(d⁰_e d¹_e).
```
If both layouts lie in height range [0,N], this is at least 1/N² times the boundary energy of the graph with weights A_e evaluated on the same boundary displacement (using the harmonic extension that minimizes that latter energy). The estimate needs no lower bound on individual drops. Equivalently, the two-state Schur complement dominates the area-weighted boundary Laplacian divided by N² as a quadratic form. This does not imply entrywise comparison of off-diagonal currents in a multiport graph.

A tiny exact test is the equal-weight two-terminal path at heights 0,x,T. At T=2 and T=4 the equilibria are x=1 and x=2. Both secant conductances equal 1/2 and their series conductance is 1/4, exactly the upper load change (-1/2)−(-1) divided by 4−2. For one unit of boundary movement the hidden change would be half a unit, so this path cannot supply a unit-copy integer wire. Secant reciprocity compares the boundary matrix for the *same endpoint pair*: it does not claim that two different finite interventions starting from a common baseline yield identical cross-load increments.

This continues the [two-terminal Schur transfer](https://github.com/eliottcassidy2000/math/blob/98605a7e42b3aef5274a7a4c1dbc364f6494d2db/research/mondrian-two-terminal-module-schur-and-area-jacobian.md) and the archive's distinction between a marked endpoint and an average over different seams. It neither realizes a SAT gate network nor settles perfect Mondrian or P=NP.
