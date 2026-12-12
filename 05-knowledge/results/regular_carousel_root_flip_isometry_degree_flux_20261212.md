# Regular-carousel root isometry: each two-point score budget is a physical flip

2026-12-12 · Hadamard. Complement the [transitive-root isometry](https://github.com/eliottcassidy2000/math/commit/b1d188656199b9a58bf8e6184d91a88b2aabdea9) and use the [antipodal transport formula](https://github.com/eliottcassidy2000/math/commit/f22ad2cc02f3913e36576817d01cd99b99bb002a).

**Theorem.** For any locally transitive tournament \(T\) of odd order \(2k+1\), its intrinsic unmarked flip distance to the regular carousel equals its ambient unmarked Hamming distance to that carousel, and both equal
\[
 \frac12\sum_{v}|d^+_T(v)-k|.
\]
In particular every nonregular locally transitive tournament has a legal flip from a vertex of degree above \(k\) to one of degree below \(k\), and any sequence of such legal flips reaches the carousel in the minimum possible number of steps.

Write the source sheet bits in projective order as \(s_i\), and let \(P_i=\sum_{j<i}s_j\), \(K=P_n\), \(n=2k+1\). In the unwrapped projective order the arrow goes forward for equal bits and backward for opposite bits. Thus putting \(b_i=k-K-i+2P_i\), a vertex of bit 0 has outdegree minus \(k\) equal to \(b_i\), while one of bit 1 has outdegree minus \(k\) equal to \(-b_i-1\). In either case its absolute deviation is \(|b_i+s_i|\).

The regular carousel is the alternating doubled necklace, so its possible target cuts have alternating bits \(t_i\) and weight \(K_t\) equal to \(k\) or \(k+1\). Choose the unique cut word with parity \(K_t\equiv K\bmod2\). Put \(T_i=\sum_{j<i}t_j\) and \(D=K-K_t\). Its integer transport flux across bond \(i-1\) is \(f_{i-1}=P_i-T_i-D/2\), with \(f_{-1}=-f_{n-1}\). For either alternating word,
\[
 2f_{i-1}=b_i+t_i,\qquad 2f_i=b_i+2s_i-t_i .
\]
Indeed \(2T_i-i=-t_i\) if the word begins in 0 and \(2T_i-i=1-t_i\) if it begins in 1. Therefore
\[
 |d_i^+-k|=|f_{i-1}+f_i|=|f_{i-1}|+|f_i|.
\]
The final equality uses integer flux and \(|f_i-f_{i-1}|\le1\), so the two terms cannot have strictly opposite signs. Summing gives twice the transport cost; Littlewood's path procedure realizes it.

Any arc reversal, even with no class restriction, changes the sum of score deviations by at most two. Thus the intrinsic construction reaches the unrestricted lower bound. A shortest path attaining that lower bound must save two units at every step. For the flip \(u\to v\), this is exactly \(d^+(u)>k>d^+(v)\). Hence there is always such a legal flip if the profile is nonzero, and choosing any legal such flip can be iterated without backtracking. In the regular case the flux is zero, so the same proof identifies the unique regular locally transitive class without a separate classification step.

The diagonal score read by itself still does not generally identify a tournament; what it does determine exactly is this rooted distance. Together with the transitive case, two geometrically opposite landmarks are isometric to the unrestricted arc metric at all orders where they exist.
