# One or two degree-57 Moore graphs: symmetry, branch distance, and a sharp sphere bound

The graph's existence is still open; the following are consequences, equivalences, and a comparison test for distinct completions. This follows the [four-vertex quaternion atlas](FOUR-VERTEX-BOUNDARY-QUATERNION-ATLAS.md) and the [13-adic delimiter and readout work](F13-TILING-CUBE-AND-J-INVARIANT-CARRY.md).

## 1. Which symmetries are labels, and which could be automorphisms?

In [Ishida's 2026 preprint](https://arxiv.org/html/2606.29183v1), a hypothetical involution on the missing Moore graph has a fixed 56-vertex star by the cited Higman–Makhnev–Paduchikh theorem. The projector on the \(-8\) eigenspace is
\[
 E=(455I+J-65A)/975.
\]
The odd denominator is invertible at 2. On the fixed-orbit quotient the reduction of \(E\) has rank 54 (center zero and block \(I_{55}+J_{55}\)). In the paper's permutation-lattice trace comparison the rank equals the rational trace on that spectral summand. The direct calculation gives \((442-a)/15\), where \(a\ge0\) counts vertices sent to a graph neighbor. Equality would force \(a=-368\). Thus the preprint rules out actual involutions, not just a preferred coordinate construction. In particular homomorphisms \(V_4\to\operatorname{Aut}G\) and \(Q_8\to\operatorname{Aut}G\) have trivial image. This does not prevent \(Q_8\) acting on a separate space of frames, or its matrices representing changes of coordinates. It prevents preserving a completed 57-graph by a faithful action of those labels. The Petersen and [Hoffman–Singleton](https://link.springer.com/article/10.1023/A%3A1025136524481) automorphism groups do contain involutions, so carrying a literal even symmetry upward from them is not valid.

The analogy with constructible polygons is arithmetic rather than geometric. For degree \(d>2\), the two nonprincipal eigenvalues \((-1\pm t)/2\) must have integral difference \(t=\sqrt{4d-3}\): a nonsquare would force equal multiplicities by algebraic conjugacy, contradicting the trace unless \(d=2\). If the multiplicities are \(f,g\), then \(t(f-g)=d(d-2)\). Reducing \(16d(d-2)=(t^2+3)(t^2-5)\) mod \(t\) forces \(t\mid15\). The surviving nontrivial spectral polygons are 3, 5, 15, just the Gauss–Wantzel constructible odd divisors of \(3\cdot5\); their graph degrees are 3, 7, 57. This calculation proves the spectral sieve, not constructibility of the final graph. In fact regular 57- and 56-gons are not straightedge-and-compass constructible, so forcing the branch or slot label circle into that literal model would overconstrain the problem.

## 2. A two-completion separation test

Fix the same labelled depth-two tree in two degree-\(d\), diameter-two Moore completions \(G,H\). There are \(d\) branches of \(d-1\) leaves. Between different branches the leaf connections form perfect matchings; inside a branch there are no edges between leaves. This follows from the unique nonbacktracking route of length at most two, and is the standard rooted encoding in [Faber–Keegan](https://arxiv.org/abs/2210.09577). Call a branch touched if any incident matching changes, and let \(u\) be the number of untouched branches.

**Every changed leaf replaces at least \(u+1\) incident edges.** Take a leaf \(x\) in branch \(i\) which loses its old neighbor \(y\) in branch \(j\). For each untouched branch \(k\), let \(z_k\) be the neighbor of \(y\) in \(k\). The unique short route from \(x\) to \(z_k\) in \(G\) is \(x-y-z_k\). They remain nonadjacent in \(H\) since the matching incident with \(k\) did not change. Their new common neighbor \(y'_k\) must be a newly acquired neighbor of \(x\): every unchanged first edge would still give a length-two route in \(G\), contradicting uniqueness there. The matched connection from \(y'_k\) to \(z_k\) is also an edge in \(G\). No two choices \(k,k'\) can use the same \(y'\), since then \(y,y'\) would share two neighbors in \(G\). None of these replacements can be the new neighbor in branch \(j\), because the untouched \(j,k\) matching is injective and already pairs \(z_k\) with \(y\). That leaves \(u\) distinct new edges and one more in branch \(j\). The argument works with fixed scaffold labels even if the two completions happen to be isomorphic after relabeling.

If \(b=d-u\) branches are touched, \(u+1\le b-1\), since each leaf has at most one neighbor per other touched branch. Thus distinct completions differ on at least \(\lceil(d+2)/2\rceil\) branches. For 57 this is **30**. Fixing the full matchings incident to any 28 branches therefore permits at most one completion of the remaining 406 strips. This is a uniqueness theorem given those observations, not uniqueness of the degree-57 graph.

A stronger distance test applies near the boundary. The graph of removed edges on changed leaves has minimum degree at least \(u+1\) and girth at least five. Counting two steps without repetition gives at least \(1+(u+1)^2\) changed leaves. If exactly 30 branches are touched, \(u=27\), so at least 785 leaves change. Equality would make the removed-edge graph a degree-28 Moore graph, ruled out by the same spectral sieve. Thus at least 786 leaves change and at least 11,004 old edges are removed (with as many new ones). This gives more than a branch-edit count: the comparison detects a dense unavoidable change even when all rooted-tree edges are retained.

Delimiters can exploit this directly. When recording branch strips adaptively, mark a branch as read only once *all* its incident strips are bound. At each such mark a proposed alternative must pay one additional replacement at each already changed leaf. Infinite binary sequences with infinitely many delimiters can encode arbitrarily long choices when degree or depth is allowed to grow. For degree 57 the board is finite: 28 such completed marks suffice for **at-most-one**, whereas no amount of delimiter coding supplies an existence witness. Dropping completed marks and stitching local partial completions together need not preserve the comparison.

## 3. Counting one or two after removing coordinate symmetries

The rooted scaffold label group is \(W=S_{56}^{57}\rtimes S_{57}\), with \(\nu_2(|W|)=57\nu_2(56!)+\nu_2(57!)=3074\). For each unrooted isomorphism class of graph \(G\), the number of completions it contributes on this fixed labelled scaffold is
\[
 \frac{3250\,|W|}{|\operatorname{Aut}G|}.
\]
Choose the image of the root and an isomorphism of the rooted trees, and quotient these choices by the automorphism group (free on the resulting labellings). By the no-involution result, the denominator is odd. Thus each class contributes an odd multiple of \(2^{3075}\). The parity of the number of *unrooted* Moore classes equals the parity of the labelled completion count after dividing by this factor. Precisely one yields valuation 3075; precisely two yield valuation at least 3076. Zero and two are not distinguished by parity. A Sylow 2-subgroup of the coordinate group acts freely on existing rooted labelled completions, but being able to permute frame labels says nothing about there being any completion.

## 4. An extremal geometry genuinely equivalent, and preserving number of solutions

Let \(v_1,\ldots,v_N\) be unit vectors in \(\mathbb R^{1520}\), every off-diagonal inner product equal to either \(-64/456\) or \(1/456\). Let \(B\) be the adjacency matrix of the negative-angle pairs, \(G\) the Gram matrix and \(D\) the average degree in \(B\). Then
\[
G=(455I+J-65B)/456.
\]
Since \(\mathbf1^\top G\mathbf1\ge0\), \(D\le(455+N)/65\). Since \(G\) is positive semidefinite of rank at most 1520 with trace \(N\), Cauchy–Schwarz gives
\[
\frac N{1520}\le\frac{\operatorname{tr}G^2}{N}
=1+\frac{N-1+4095D}{456^2}
\le1+\frac{64N+28664}{456^2}.
\]
The left slope exceeds the right one; equality of the outer bounds occurs at \(N=3250\). So \(3250\) is an upper bound. If attained, equality forces \(G\mathbf1=0\), so \(B\) is 57-regular, and \(G^2=(325/152)G\). On \(\mathbf1^\perp\) this means \(B=7I-(456/65)G\) has only eigenvalues \(7,-8\). On \(\mathbf1\) it acts by 57. Thus \(B^2+B=56I+J\), giving precisely zero common neighbors on edges and one on nonedges, hence the Moore graph. Conversely the \(-8\) projector of any 57-graph gives this Gram matrix upon normalizing the diagonal, with rank 1520. It follows that the known spherical upper bound is attained iff the Moore graph exists, and **nonisomorphic** Moore graphs correspond bijectively to **noncongruent** extremizers. This is an exact transfer, not a claim about arbitrary two-distance sets with other angles.

A separate established transfer uses the induced graph away from the neighborhoods of the endpoints of a marked edge. The corresponding distance-regular intersection array is \(\{55,54,2;1,1,54\}\), with reconstruction in the reverse direction; see [Jurišić–Vidali](https://lkrv.fri.uni-lj.si/~ajurisic/preprints/pdf/restrictions.pdf) and [Faber–Keegan's analysis](https://arxiv.org/abs/2210.09577) of the earlier nonexistence attempt. The exact transfers here are into distance-regular graphs and an extremal two-angle code. There is no proved implication to the unrestricted Erdős unit-distance problem or to Chan–Pak. The practical target is a small set of marked observations that force the prescribed angle or branch constraints to complete; the uniqueness and parity tests say what a second completion would have to evade.
