# Ten contacts select all odd residues mod 32 after any tournament prefix

Continue the [uniform mod-16 suffix](https://github.com/eliottcassidy2000/math/commit/1a54bdfd98f731d04d904f473160eb3d043932a8). On the same strong tournament family, fix *any* word w of singleton contacts. A word u of exactly ten contacts followed by B^b, with b≥8 divisible by 8, can place the lower Hamiltonian count in any odd class mod 32. The literal reversal continues to give +2. The key is to pair residual words whose discrepancy is a constant 16 under **every** earlier prefix, rather than exploring the full mod-32 graph of subsets. Ten is a sufficient length, not claimed minimal.

## A compact exact state read

On the 1227-state bin automaton use row-vector arithmetic modulo 32. Start from the row that reads all empty bins and close its span under the two forward letter maps. A pivot calculation keeps 48 row probes. To use this reduction it suffices to certify (i) that the initial row lies in their span and (ii) that the image of each probe under either letter does too. The replay verifies the coordinate decompositions directly modulo 32, so no field assumption is made about pivoting.

A backward state is now just the vector x of its 48 values against these row probes. By (i)-(ii) the empty-bin read f(x) and both predecessor maps M_A x,M_B x are exact. The B^8 initial state suffices for every permitted tail: the commuting bin idempotents have bases 0,…,4, and at such lengths the even bases vanish while the odd bases are periodic of period dividing eight. The generated observable graph has 32,768 states. It maps consistently to the earlier mod-16 minimized graph by following the same words; the replay verifies agreement both on outputs and on every transition.

## A constant high-bit lift

Two reachable states x,y with the same pair
```
(M_A x − x, M_B x − x)
```
have difference x−y fixed by both predecessor maps. In particular if f(x)−f(y)=16 mod 32 now, it stays exactly 16 after adding *any* earlier word. These pairs can provide the top bit independently of their behavior in the lower four bits.

Take the 890 states reached by all ten-letter suffixes immediately ahead of the B tail. Group them by the displayed pair and keep a state if its group contains a read differing by 16. Their projections occupy 106 distinct classes mod 16. Starting from that subset of the mod-16 graph, iterate both predecessor maps on the entire subset. The set graph closes after 32,783 subsets and every one reads all eight odd residue classes, as the replay verifies. So for any preceding word w, every odd low-four-bit residue is represented by a retained state. Its partner has the same low bits and the opposite fifth bit after w. This proves all sixteen odd mod-32 residues at one fixed length.

This gives a uniform fifth-bit suffix on the B-tail branch. It does not by itself certify the compatibility of every mod-32 residue with the separate higher-bit A/B run-length dial: that asks for a low residue and the derivative guard simultaneously.
