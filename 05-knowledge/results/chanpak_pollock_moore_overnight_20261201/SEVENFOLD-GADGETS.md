# Where a single sevenfold move is possible

This follows the [prime sevenfold census](PRIME-SEVENFOLD.md) with both a uniform constructive family and an analytic obstruction. Write \(H(U)=h\) and let \(P_2(U)\) be the number of ordered partitions of \(U\) into two nonempty directed paths.

## One extra vertex multiplies a whole module family by seven

Take the 9-site tournament with outgoing masks
\[
 (130,452,473,499,483,455,385,256,1).
\]
Replace site 7 by any nonempty tournament \(U\), copying every exterior incidence. Delete site 1 for the lower board. Site 7 had a sole exterior out-neighbour, site 8, on both boards. Thus a spanning path can have at most two runs of \(U\). In a one-run history the internal contribution is \(h\), and in a two-run history it is \(P_2(U)\), independently of how the entire board outside \(U\) is ordered. Counting on the singleton and two-point chain gives
\[
 H_{\rm low}=15h+10P_2(U),\qquad H_{\rm high}=105h+70P_2(U).
\]
Indeed on the singleton and two-point chain \(h=1\), while \(P_2\) is respectively 0 and 2. For an ordered chain of length \(k\), this reads \(5(2^k+1)\to35(2^k+1)\). The same coefficients hold for the skeleton \((66,452,489,499,487,451,384,257,1)\), now expanding site 4, with sole exterior in-neighbour, and deleting site 1. The post-inflation move is a single addition, not a reversal and not a universal multiplier on \(H(U)\) itself.

## A single reversal can multiply by seven, first at 15 → 105

The upper row masks \((210,36,249,243,226,193,130,2)\) give 105 and reversing \(\{1,2\}\) gives 15. Independently \((210,124,249,241,224,193,128,2)\) works with mark \(\{1,7\}\). An ordered join with any tournament multiplies both endpoints, so this gives infinitely many genuine single-reversal sevenfold pairs. The exact strong-core census through 105 finds none lower and finds these two at order 8. The strong-layer sizes at orders 3 through 10 are \(1,1,6,35,228,168,48,0\), and the [strong deletion lemma](CHAN-PAK.md) then closes all larger orders. At height \(7x<105\), any decomposition into two nontrivial factors would require a component of forbidden height 7 or 21. At 105 the only possible nontrivial split is \(3\cdot35\), for which a decreasing reversal towards 15 would require \(35\to5\) inside one core, already excluded. Singleton pads do not change a decreasing flip. Thus the smallest true sevenfold reversal has heights \(15,105\), and its minimum order is eight.

## Fixed one-apex backbones cannot do this

Delete a specified apex \(x\) to leave a transitive chain. Encode its \(i\)th site by bit 0 if \(x\) beats it, bit 1 otherwise. All directed cycles contain \(x\). By [odd-cycle packing](https://arxiv.org/abs/2307.05569), the Hamiltonian count is 1 plus the sum of \(w(d)=2^{\max(1,d-1)}\) over 0-to-1 position pairs at distance \(d\): the intervening ordered subset must have even size to form an odd cycle. Leading 1s and trailing 0s are neutral.

**Extreme contact.** Place a site \(s\) first, and write the suffix bits \(b_j\), \(j\ge0\). When \(s\) beats the apex, it is a source and the count is \(h\) on the suffix. Making the apex beat \(s\) adds \(D=\sum_j b_j2^{\max(1,j)}\). If \(b_0=0\), use pairs starting at \(v_0\) for the bound \(h\ge1+D/2\), so the ratio is below 3. If \(b\) begins with \(r\ge1\) ones, discard them from the lower board and let \(S_0\) be the binary weight of the remaining suffix, counting from its first site. Then \(D=2^r(1+S_0)\), and \(S_0\) is even. The analogous earliest-win bound gives \(h\ge1+S_0/2\). Since \(h\) is odd, if \(1+D/h\) is an integer then \(D/h\) is divisible by \(2^r\) and is strictly less than \(2^{r+1}\). The only possible ratio is \(1+2^r\). Equality holds precisely when \(h=1+S_0\): in the normalized suffix, each bit 1 would contribute \(2^j\) if all its predecessors were 0; each preceding bit 1 subtracts a positive pair contribution. Thus equality is equivalent to having at most one 1 after normalization. The last site case is the converse.

**Interior contact.** For a site \(s\) being flipped or inserted, let \(X\) sum \(2^{d-1}\) over earlier wins of the apex at distance \(d\) from \(s\), and \(Y\) sum \(2^{e-1}\) over later losses at distance \(e\). For a flip, the two endpoint contributions are \(X+\varepsilon\) and \(Y+\eta\), where \(\varepsilon,\eta\) are respectively the earlier/later nearest-site bits for the relevant pair type. The old pairs spanning \(s\) contribute \(2XY\) equally on both sides. If \(X,Y\ge1\), the difference of the two endpoint contributions is at most \(\max(X,Y)\), so the ratio of larger to smaller is below \(3/2\). For an insertion with \(X,Y\ge1\), the old spanning contribution \(K\) is at least \(XY\) (old distances are \(d+e-1\)). These weights increase by at most \(K\), since each at most doubles; the new endpoint adds at most \(\max(X,Y)+1\le K+1\). Thus the increase is at most \(2K+1<2H_{\rm old}\), ruling out any integer odd multiplier greater than one. If \(X=0\) the earlier sites are neutral leading 1s in both comparisons. Remove them to obtain the extreme-site proof or an unchanged height; if \(Y=0\), use the dual trailing-0 argument. Hence for either move the only integer odd multipliers greater than one are \(2^r+1\), and these occur.

**Backbone reversal with the same apex.** For the chain still to be transitive after reversing one comparison, its endpoints must be consecutive. This exchanges adjacent bits. Only \(10\to01\) increases the count. It adds 2 for the newly eligible local pair, and stretches every other affected pair by one, at most doubling its weight. The gain is at most \(H_{\rm old}+1\), so for \(H_{\rm old}>1\) the ratio is below 3; if \(H_{\rm old}=1\), the new count is 3.

In particular, a flip or chain-site insertion preserving a prescribed one-apex transitive backbone cannot give an exact factor of seven. This does not preclude moves that change which apex is being used, nor moves on unrestricted boards.

Run **node sevenfold-gadgets-replay.js**.
