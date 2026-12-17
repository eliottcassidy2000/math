# Simultaneous chord and odd-parent square gates select the penultimate cooling site

Use the positive Collatz shortcut (T(n)=n/2) for even (n), (T(n)=(3n+1)/2) for odd (n). Let (n) be the original odd seed and (u) an odd state on its path. Write (3u+1=2^e w) with (w) odd. After the odd shortcut and then (r) halving shortcuts, (0\le r\le e-1), the landing is (v_r=2^{e-1-r}w). Keep the incoming edge marked. We ask for a fresh one-step odd parent (z=(2v_r-1)/3<n), and **both** (z) and (n+v_r) to be squares. The result below concerns precisely their joint local test over the 2-adic integers; integer squares must pass it but need not follow from it.

**Only one cooling site can pass.** For (r=0) the odd parent is already the main path's parent, so it is not fresh. For (r\ge1) the main parent is (2v_r); a fresh smaller even parent is impossible while (v_r\ge n). Since (2^{r+1}v_r=3u+1), modulo 3 the odd parent exists exactly when (r) is even. Its value is odd, so being a 2-adic square is equivalent to (z\equiv1\pmod8), or (v_r\equiv2\pmod4) (with its integrality already ensured). Hence (r=e-2) and (e) is even with (e\ge4). In particular the **terminal odd landing cannot pass**, even when its raw chord is a square. At the penultimate site (v=2w), the remaining square gate is (n+2w\equiv1\pmod8). This is possible exactly when (n\equiv3\pmod4), and then it specifies one of the two values of (w\bmod4). All conditions apply to the same cooling block and the same seed.

## Exact conditional mass, and how the wall sharpens it

Fix a forward shortcut word of length (t\ge2), with (a) odd steps, and pin its final state (u) to be odd. On that entire parity cylinder,
$
 n=n_0+2^{t+1}j,\qquad u=u_0+2\cdot3^a j.
$
Indeed a length-(t) parity word selects one class modulo (2^t) and its endpoint varies by (3^a) across consecutive lifts; pinning endpoint odd selects one parity of that lift index. Thus the seed is fixed modulo 8, while (u) is Haar-uniform among odd 2-adic integers. The variable (3u+1) is then uniform among even 2-adic integers: (\Pr(e=k)=2^{-k}) for (k\ge1), and given (e) the odd (w) is uniform. The probability that any positive halving site passes both local square gates, **without yet imposing the two height inequalities**, is zero if (n\equiv1\pmod4) and otherwise
$
 \tfrac12\sum_{e=4,6,8,\ldots}2^{-e}=\tfrac1{24}.
$

For the pre-drop height test require (v>n) and (z<n), i.e. (n<v<(3n+1)/2). Put (\lambda=3^a/2^t). For large positive lifts at a fixed (e), the ratio (v/n) tends to (3\lambda/2^{e-1}). The possible even (e)'s are separated by a factor four in that limiting ratio, so **at most one even (e\ge4) fits** the near-wall band ((1,3/2)). Neither endpoint can equal the ratio, by powers of 2 versus powers of 3 and (t\ge2). Only finitely many (e) could enter the band for large lifts, since (u/n) is bounded and then (v/n) falls uniformly below 1 as (e) grows. Thus outside finitely many positive seeds of the word the conditional proportion of the combined local gates and height band is either zero, or exactly (2^{-e-1}\le1/32). To enforce *first* drop globally also retain the starting word's earlier no-drop condition. If that history survives, the monotonic cooling steps up to (v>n) cannot introduce an earlier drop. These are masses on a fixed word's free dyadic lifts, not measured frequencies of actual square joins.

The upper value (1/32) occurs for the prefix of three odd shortcuts with the next state pinned odd: (n=16j-1), (u=54j-1), (a=t=3), (e=4). The simultaneous local gate is precisely (j\equiv25\pmod{32}). One actual square witness is (j=1049): (n=16783), (u=56645), (v=21242), (z=14161=119^2), (n+v=195^2). This is the [earliest cooling rail](https://github.com/eliottcassidy2000/math/blob/b416b4af30f3a07fcce50a0b5d74e808e5d55b1c/research/littlewood-collatz-first-live-cooling-square-and-pell-veto.md) with the odd parent itself now square; its raw-chord-only terminal-odd witnesses do not satisfy that stronger gate.

The terminal-run mark therefore adds information beyond a square chord plus a fresh-edge flag when the reverse source itself must be square. This does not reject longer reverse words that join at the same landing, or replace the shared-history tests for ordinary rivals.
