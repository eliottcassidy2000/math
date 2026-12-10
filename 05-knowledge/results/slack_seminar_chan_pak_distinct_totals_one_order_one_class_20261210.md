# Many distinct exact Hamilton counts at one prescribed order and residue

Dec 10, 2026. This strengthens [Euler's two-completion diversity bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796945800735899) for the [equal-content exact-order construction](slack_seminar_chan_pak_mixed_moduli_exact_vertex_orders_20261210.md). Instead of choosing one of two nearby orders after a pigeonhole argument, a single chosen closure separates **all integer pairs** relevant to the count.

For \(a\ge1\), let \(B=8a+20\) and \(N_0=O((a+1)^2)\) be the vertex costs from the exact-order construction. For every odd target mod \(2^a m\), m odd, and every sufficiently large prescribed order N, the number of distinct actual Hamilton counts in that same class at that same order is at least
\[
 70^{\,\max(0,\lfloor (N-2N_0-O(1))/(2B)\rfloor-\lceil C\log(2m)\rceil)}.
\]
For positive exponent the bound holds on strong tournaments. In particular at fixed a and m it grows exponentially with N at the same leading exponent supplied by the earlier two-order pigeonhole. It does not say that these exact totals fill intervals.

## Close injectively without changing the target class

All calibrated prefixes can be padded to \(N_0\), before mixing, on the off-axis rail at 3. For a prefix of \(N_0\) vertices and n positive blocks (each costs B), the rooted pair coordinates satisfy
\[
 0<D<2^{N_0+nB+C_0}
\]
for an absolute \(C_0\). Indeed, \(L_s\) costs \(s+2\) vertices and its maximum row sum is \(2^{s+2}\) for \(s\ge1\); multiplying U by ordered-sink padding costs one vertex per factor two. The finitely many base prefix choices admit one absolute multiplicative slack. No factorial bound is needed.

Choose n as large as possible subject to \(S=N-N_0-nB-1\ge N_0+nB+C_0\). After n blocks append exactly S transitive sinks and then one strong singleton. This reads
\[
 H=D+2^S U .
\]
Its low S bits recover D exactly, and the quotient recovers U; thus the final readout is injective on the integer pairs, with one fixed closing rule at the prescribed order. The dyadic target remains frozen. Over the odd modulus, choose the desired terminal pair for the row \(D+2^S U\) **rather than** for \(D+U\). The two coefficients are units at all odd primes. Away from 3 use \(U=1\); at 3 choose one of the two nonzero U residues so that D is also nonzero (possible for every target), then lift and use CRT. The terminal pair is primitive and on the off-axis rail. Thus the final H is in the exact prescribed residue class, not in a class shifted by a second readout.

Reserve \(\ell=\lceil C\log(2m)\rceil\) blocks for mixing. From each of the \(70^{n-\ell}\) earlier words, one of the reserved completions reaches the same chosen terminal odd pair. Their integer rooted pairs are distinct: from a positive \(L_s\) output, \(v_2(U_{\rm new})=s+1\) since \(D+U\) is odd, distinguishing \(s=a,a+1\); invert that numerical matrix, and repeat. This decodes the entire word, including equal-content block boundaries. The injective closing then preserves all these distinctions at the same order and residue. For smaller n, use the ordinary exact-order theorem for congruence existence; the nontrivial diversity inequality is the regime \(n\ge\ell\).
