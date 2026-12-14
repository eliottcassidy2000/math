# Two time blocks and their XOR give a stronger terminal Gilbreath toll

The [low-phase gate dictionary](https://github.com/eliottcassidy2000/math/blob/bf66f503d92ffe81414daa97bb0b1e61bbb86496/research/gilbreath_terminal_pascal_gate_dictionary_toll_20261214.md) prices one block of high Pascal slots. The [borrow-alignment atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md) explains which reads across phases really refer to the same slot. This extends the alignment across time blocks as well: a pulse uses the same low gate in every block it reaches.

**Actual-prime certificate.** On every cone of length at least **49,247** half-gaps, any backward route ending at one of the newest **32** gaps pays at least **1,245** odd skipped siblings. An even first orange arrival with last previous black depth at most 31 therefore requires a full prime gap of at least **2,494** in that terminal band. This is a permanent fixed-band bound, not a theorem for growing last-black depth.

Use the pulse synthesis with row length \(n\), column stride \(P\), \(r\) allowed right deletions, and \(n=PQ+s\). To make the dictionary independent of \(s\), choose low phases by their reflected address \(x=(s-y)\bmod P\). The borrow is independent of the displacement \(e=1,\dots,r+1\) precisely for \(x=0\) or \(r+1\le x<P\). On any fixed subset of such addresses, the dictionary is
\[
 D=\left\{\left({\bf1}_{j_0\subseteq (x-e)\bmod P}\right)_x:
             1\le e\le r+1,\ 0\le j_0<P\right\}\cup\{0\}.
\]
Here subset refers to binary submasks. Align each column by shifting its time by \(1+\lfloor(s-y-1)/P\rfloor\); the upper Lucas argument is then \(Q-w-1\) in all retained phases. Among the first \(3M\) aligned rows there are two consecutive full \(M\)-blocks for some start \(w\in[0,M]\) (their upper arguments have full sets of low \(\log_2 M\) bits in reverse order). Use the same orientation of Pascal inversion on both.

For a fixed coefficient slot, write \(v_0,v_1\) for the two observed vectors. Each pulse contributes to only one slot, with vector \(g\in D\) in one block, both blocks, or neither: higher Lucas bits decide block presence, independently of the phase; the low high-index bits decide the common coefficient slot. Let \(c(v)\) be the least dictionary cost, capped at 3: test 0, a single gate, or the sum of two. Any actual pulse appearing in these blocks is charged by exactly two of the three readings \(v_0,v_1,v_0+v_1\). The slot costs therefore satisfy
\[
 N_{\rm slot}\ \ge\ 
 \left\lceil\frac{c(v_0)+c(v_1)+c(v_0+v_1)}2\right\rceil.
\]
This does not count the pulse twice toward the toll; it prices the shared read on two views with the third retained as an XOR. More generally, with \(B\) full blocks the sum of all nonzero binary-combination costs may be divided by \(2^{B-1}\) and rounded up separately in each coefficient slot: every nonzero pulse-presence vector has exactly that many nonorthogonal combinations. The two-block instance already improves the numerical certificate.

**Replay.** Use \(P=64,M=256,r=31\), selecting 30 evenly spaced positions of the 33 allowed reflected low addresses. The one- and two-gate sets (including zero) have sizes 828 and 258,298. The sweep over the 64 offsets and 257 starts gives minimum aggregate price 1,277 at \((s,w)=(1,246)\). The [exact replay](https://github.com/eliottcassidy2000/math/blob/dce5ee7b70eeaa52985eccb5a62c8f361a9fd677/research/gilbreath_two_block_lucas_xor_toll_replay_20261214.mjs) uses 49,216 initial odd-prime labels. All reads remain inside the original path's valid prefix at \(n\ge49,216+31\). The retarded synthesis budget is \(H+r+1\), giving \(H\ge1,245\). The first-failure collar reduces an even first failure with last black depth at most 31 to such a route; starting height is at least \(H+2\) and the full gap is twice the height. This improves the one-block 727-toll certificate by adding the paired time read and a modestly longer prime prefix. No interval upper bound on actual gap sizes is assumed.

**Second scale.** Keeping the same gate bank and taking (M=512) gives minimum price 2,555 at ((s,w)=(20,330)), or **2,523 odd tolls** when (nge98,399). The full gap must consequently be at least **5,050** in the same fixed band for a first even orange arrival.
