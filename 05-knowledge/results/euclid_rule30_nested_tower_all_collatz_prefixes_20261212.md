# One nested Rule 30 carrier visits every finite odd-start Collatz prefix

2026-12-12. There is one selected strong tournament at every odd order, each induced in the next, with an increasing marked physical Rule 30 core. The Hamiltonian-path counts along this **single** nested chain realize every finite odd-start shortcut-Collatz parity word infinitely often. An entire length-\(b\) sweep, including both possible second bits, costs \(2^{b-1}+O(b)\) additions of two vertices. By the end of that sweep the order is at most \(2^{b+1}+O(b^2)\). The carrier changes only by induced extension, but it is **not** the unadorned \(2t+1\)-vertex physical fold: physical rows grow more slowly than the carrier order.

The new ingredient is a mod-four switch made by the same \(+2\) move as the row growth, so no skipped odd orders or temporary disconnected stages are required.

## A vertex can be thickened in two ways

For any tournament \(T\) and marked vertex \(v\), replace \(v\) by a three-vertex module with uniform exterior contacts. Let \(T_{\rm tr}\) use the transitive triple, and \(T_{\rm cyc}\) the directed triangle. Identify \(v\) with one of the three vertices so either output contains \(T\) induced.

For a Hamilton path of either output, consider the number \(r\) of maximal runs in that module. Fix the exterior skeleton, keeping run placeholders in their order. The numbers of ways to fill these placeholders are the ordered spanning \(r\)-path-cover counts on the triple. The two profiles are \((1,6,6)\) and \((3,6,6)\): a two-cover chooses a directed edge and orders it and the leftover singleton, and a three-cover permutes the singletons. The number of one-run skeletons is exactly \(H(T)\), by contraction of the run to \(v\). Therefore
\[
 H(T_{\rm cyc})-H(T_{\rm tr})=2H(T).
\]
By oddness of tournament Hamiltonian-path counts this is \(2\bmod4\). The two extensions thus select either odd residue modulo 4. Both retain strong connectivity if \(T\) is strong with more than one vertex: paths between external vertices lift through module vertices, and any two module vertices can be joined along a directed cycle through \(v\) in the old quotient. This switch is not a statement that cloning multiplies all Hamiltonian-path counts by three.

## Grow a single universal carrier

Start with the one-vertex physical seed, and apply the two-sentinel wrapper \(a\to T\to b\to a\) once. All subsequent boards are strong. At each stage keep the marked physical fold \(T_t\) as a module. The surrounding oriented quotient, with this module replaced by a single point, is strong.

For \(b=3,4,\ldots\), do the following campaign:

1. Add the next physical shell of two vertices **inside** the marked module, with the physical Rule 30 cross-edge bits and inherited uniform exterior contacts. Keep the same quotient.
2. To sweep the class 1 modulo 4, choose the appropriate thickening of an **exterior** vertex. This keeps the marked inner module unchanged and its quotient strong.
3. Apply the two-sentinel wrapper repeatedly. The [exact odd-order wrapping clock](https://github.com/eliottcassidy2000/math/blob/3ee9787bd676ae429baf9c9569aa903d94357658/05-knowledge/results/euclid_two_sentinel_height_dyadic_clock_20261212.md) visits every residue of that class modulo \(2^b\) after the first \(b\) wraps, with period \(2^{b-2}\). Use \(b+2^{b-2}-1\) wraps so that the stages from the \(b\)-th to the last give a whole period. The congruence class is that of the chosen seed because its order is odd and at least three.
4. Thicken another exterior vertex to select class 3 modulo 4, then repeat the same sweep.

All operations add precisely two vertices and preserve every old arc. The marked module does not obstruct strong connectivity when it grows: from any of its vertices one can follow the strong quotient, and an outside return route connects any two vertices inside it. The countable union is likewise strong. Each campaign has \(2^{b-1}+2b+1\) moves. Any shorter parity word can be extended to length \(b\), so it recurs at arbitrarily high stages. The bridge uses the [shortcut Collatz parity-word bijection](https://doi.org/10.4153/CJM-1996-060-x), which identifies length-\(b\) words with starting residues modulo \(2^b\).

One order supplies one residue, so an entire length-\(b\) odd-start sweep needs at least \(2^{b-1}\) distinct odd orders in any tower. The per-campaign budget is optimal to lower-order terms. This does **not** assert intrinsic recovery of the unmarked core, that the pure physical rows already have this parity property, exact integer height coverage, or convergence of any family of Collatz orbits.
