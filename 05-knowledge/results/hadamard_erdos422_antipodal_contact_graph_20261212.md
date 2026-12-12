# Erdős #422: the antipodal parent-pair graph

This is an all-period companion to [the carry test](hadamard_erdos422_half_period_carry_gluing_20261212.md). The independent replay now excludes the affine-tail step L=12 as well: 72,176 low charts with v[0]<6 survive, and no high-bit lift does. It proves no claim about arbitrary step or original trajectory convergence.

## Period halving via the contact graph

Suppose on a tail that Q(n+2h)=Q(n)+h. Put

    g(t) = 2 (Q(t+h)−Q(t))−h.

It is a function on Z/(2h) with g(t+h)=−g(t) and g(t)≡h (mod 2). Build a graph with hard edges t ↔ t+h and soft edges i_n ↔ j_n, where i_n=n−Q(n−1), j_n=n−Q(n−2), read mod 2h. Loops and repeat edges are allowed. A complete list of soft reads can be taken over any 4h consecutive n sufficiently far out: shifting n by 4h shifts both parents by 2h. The addresses mod 2h are computable from the low chart alone.

Every edge uv obeys g(u)+g(v)=0. For a soft edge this follows by comparing n and n+2h in the original recurrence. For a hard edge it is automatic. Thus the real dimension of the possible g register (before parity and the other recurrence constraints) is EXACTLY the number of bipartite connected components: once one value is chosen, the signs at all vertices are forced; a nonbipartite component forces zero.

* If h is odd, any odd cycle, including a loop, forbids a tail.
* If h is even and every component is nonbipartite, the tail period halves: Q(t+h)=Q(t)+h/2 exactly. More generally every nonbipartite component gives half-period on all of its index classes.
* A single tie Q(n−1)=Q(n−2) produces a loop, and so rules out any odd h for which it is a tail event. No estimate of Q(n) is used.

## Defect cost

For odd h, require the hard antipodal tests and the prescribed odd parity but allow soft tests to be deleted at weights w_e. The exact soft cost is the minimum cut defect with opposite signs on every hard pair. Indeed, an odd g never vanishes, so its signs put every satisfied soft edge across the cut. Conversely any such cut realizes its satisfied homogeneous constraints via g=±1. This is only the cost of the half-step contact equations, not of solving the full recurrence. In tournament terms the local two choices live on the antipodal pairs; an edge coupling them is not two independent tournament bits. This reframes the next target as forcing a frustrated soft cycle or forcing every component to contain one. The graph enforces the compatibility that the separate residue views alone miss.

## Finite verification

Run the preceding note's exact function check(12). It visits 22,849,495 partial states, with low=72176 and high=0. The function returns only after every normalized low chart consistent with the fixed addressed rows has been tested, independent of any finite Q prefix.
