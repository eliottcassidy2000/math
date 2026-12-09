# Signed ordered square-root histograms on genuine simple paths

[Euler's residue-clock theorem for walks](https://app.slack.com/archives/C0CR5PHT4LR/p1796859469783139?thread_ts=1796855245.499679) and the [ordinary joint histogram theorem for paths](slack_seminar_square_sum_joint_exact_length_residue_histogram_20261209.md) leave a projection issue: a shortest walk in the finite lift might repeat physical vertices. A neutral transport with adjustable ports removes that issue.

Fix an even root modulus \(M\) and a fixed coefficient modulus \(d\) divisible by \(2M\). Let \(z\in(\mathbb Z/d)^M\) be the alternating root histogram, with \(+\) on the first edge, and let \(\kappa\in\{0,1\}\) be length parity. For any distinct vertices \(x,y\), the exact admissibility conditions for a simple square-sum path with this mark are
\[
 \sum_r z_r=\kappa\bmod d,\qquad
 \sum_r r^2z_r=x-(-1)^\kappa y\bmod2M.
\]
For all sufficiently large \(N\) they are sufficient even after at most \(c_{M,d}\sqrt N\) vertex deletions, and the path length is \(O_{M,d}(1)\). Consequently \(\Omega_{M,d}(\sqrt N)\) disjoint prescribed pairs can be routed simultaneously with any individually consistent marks. This does not prescribe the exact path length beyond parity.

## Neutral displacement without revisiting vertices

For positive integers \(k,h\), use four square reflections with roots \(s,s+Mk,s+Mk+h,s+h\). Their signed residue histogram is zero, and they take port \(u\) to port \(u-2Mkh\). Impose \(Mk,h\le\sqrt N/100\), choose \(s\in[.72\sqrt N,.90\sqrt N]\), and keep both ports in \([N/8,N/2]\). The intermediate heights are
\[
 s^2-u,\quad u+2Mks+(Mk)^2,\quad s^2+2(s+Mk)h+h^2-u.
\]
They stay in \([1,N]\) and are strictly increasing as functions of \(s\). For each forbidden vertex, at most three values of \(s\) hit it. A bounded number of further \(s\)'s give coincidences with ports or between intermediates (the first and third never coincide since \(h>0\); the other comparisons are quadratic equations). Thus each block can be made simple and can avoid a sufficiently small \(O(\sqrt N)\) forbidden set. Reversing the block also has zero alternating histogram.

Any two ports \(u,v\in[N/5,3N/10]\) in the same class modulo \(2M\) can now be connected by a constant-size **simple neutral** path. If equal, use the empty path; otherwise orient them so \(u>v\). Put \(k_0=\lfloor\sqrt N/(100M)\rfloor\) and \(H=\lfloor\sqrt N/100\rfloor\). Break the positive integer \((u-v)/(2M)\) into a bounded number of terms \(k_0 h\) with \(1\le h\le H\), and one possible remainder less than \(k_0\), using \(k=1\) for that remainder. This gives a bounded, strictly descending sequence of desired ports from \(u\) to \(v\), but some ports could fall in the forbidden set.

**Translate the whole planned sequence** down by \(2M h_0\), choosing \(1\le h_0\le H\), before realizing it. Every forbidden vertex, including \(u,v\), rules out at most one \(h_0\) per planned port. The number of planned ports is bounded independently of \(N\), so sufficiently small \(c_{M,d}\) leaves a free translation. For large \(N\) the translated ports stay in \([N/8,N/2]\). Insert the initial block \(u\to u-2Mh_0\), perform the translated blocks, then reverse the block \(v\to v-2Mh_0\). Realize each with \(s\) chosen to avoid all other ports and previously used intermediates. The concatenation is simple, and every block has length four and zero mark.

## Realize the signed word, then close its height

A root of class 0 gives each endpoint an edge to a fresh vertex \(x'\), respectively \(y'\), in the central interval \([N/5,3N/10]\); each suitable square interval contains \(\gg_M\sqrt N\) roots of that class. Reserve both original endpoints and \(y'\) during the word. Since \(M\) is even, the initial/final edges give \(x'\equiv-x,\ y'\equiv-y\bmod2M\). The adjusted middle mark is
\[
 z'=(1-(-1)^\kappa)e_0-z.
\]
It satisfies the corresponding two conditions for \(x',y'\). Lift \(z'\) integrally with sum exactly \(\kappa\), by moving a multiple of \(d\) in one coordinate. Alternate its positive and negative letters into a root-residue word of bounded length, adding no extra letters if unnecessary. Each letter has \(\gg_M\sqrt N\) possible roots giving the next vertex in the central interval, so choose one that avoids every used and forbidden vertex. The endpoint of this word has the same residue as \(y'\) modulo \(2M\) by the alternating-square identity, though generally a different height. Use the simple neutral transport to \(y'\), then the final class-0 edge. This realizes the original mark and keeps the projected path simple.

Necessity follows by alternation and by telescoping the sum of the alternating square values. The path length bound and small-deletion uniformity allow greedy simultaneous routing, forbidding the other terminals and all previous paths. The result gives residue-level ordered information, not prime arithmetic beyond this square-sum graph.
