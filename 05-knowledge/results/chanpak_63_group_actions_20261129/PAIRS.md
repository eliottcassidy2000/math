# One square connects 11–13, 23–25, 61–63 and the Fermat prime 257

**PROVED with finite-exact seeds.** There is a sequence of one-arc flips whose midpoints are \(12,24,48,96,\ldots\). The six-vertex tournament of height 25 has two different neighbors of height 23. One continues the doubling sequence and the other belongs to the previously found \(23/25\) pair that attains every even midpoint residue. Together their arcs form a square. Two contacts on that square give a physical flip from 61 to 63. A two-site substitution on the same arc gives \(3^5=243\) and \(2^8+1=257\).

A height is an ordinary directed Hamiltonian path count. Vertices below are indexed from zero, and outgoing rows are binary masks. A physical flip reverses one arc between two fixed vertices. The earlier five-site metagraph records a complement line between the classes of heights 11 and 13. Here the physical flip is specified separately. [The 11–13 sheets](../metagraph_interacting_blocks_20261129/README.md) · [The previous flat 23/25 pair](../torsion_24_prime_graphs_20261129/NINES.md)

## An exact doubling tower

Take the five-site tournament \(A=(14,12,24,16,3)\), with 11 paths. Reversing \(0\to2\) gives \(B=(10,12,25,16,3)\), with 13 paths. Substitute any nonempty tournament \(T\) at site 3, with the old uniformly oriented arcs between it and each exterior vertex. Write \(h=H(T)\) and \(P_2(T)\) for the number of ordered ways to partition \(T\) into two nonempty directed paths. The two counts are
\[
        11h+6P_2(T),\qquad 13h+6P_2(T).
\]
Indeed site 4 is the only outside successor of site 3. Each departure from the block uses site 4, so a spanning path visits the block in at most two runs. One run contributes the old height times \(h\). To determine the two-run coefficient, replace site 3 by two ordered vertices. Their ordered two-path count is two. The new heights are 23 and 25, giving coefficient six on either side. Both two-site values follow by counting paths on subsets in the accompanying script. This is the directed-walk substitution of [THM-3121](../../../01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md) with a bounded number of visits.

For a transitive \(m\)-vertex tournament the two-run count is \(2^m-2\), since a nonempty proper subset determines the first path. Hence the endpoints on \(m+4\) vertices are
\[
                             6\cdot2^m-1,\qquad 6\cdot2^m+1.
\]
These are precisely the gain-two cases of this substitution. The gain is \(2h\), and \(h=1\) forces a transitive tournament by the odd-cycle packing formula. More generally the midpoint is \(6S_2(T)\), where \(S_2=P_2+2h\) includes the possibilities of an empty first or second path. The midpoint is always divisible by three, whereas \(E_{61}\equiv1\pmod3\).

Fixing the labels of \(A\) exhausts the five-site universe here. The ordinary class of height 11 is unique, as is the class of height 13. Among its ten possible arcs, the flips from \(A\) to a copy of \(B\) have endpoints \(\{0,2\},\{1,3\}\). Of their \(2\cdot32\) common one-site extension masks, exactly four produce \(23,25\), respectively masks \(16,24\) and \(14,15\).

## Two different neighbors of 25

Take \(m=2\) with the old site 3 beating its new twin 5. In the 13-side background, now of height 25, mark the arcs on \(\{0,2\}\) and \(\{3,4\}\). The four corners are listed below. At root 0, \(e\) counts paths ending there, \(u\) ordered covers whose second path starts there and whose first may be empty, and \(g\) paths after deleting the root.

| Reversed arcs from the 25 corner | Height | \(e\) | \(u\) | \(g\) |
|---|---:|---:|---:|---:|
| Neither | 25 | 2 | 50 | 9 |
| \(\{3,4\}\) | 23 | 2 | 50 | 9 |
| \(\{0,2\}\) | 23 | 1 | 75 | 9 |
| Both | 19 | 1 | 73 | 9 |

The top two rows are the previous six-site pair as jointly labeled tournaments. The order \((1,2,3,5,4,0)\) of the present sites reproduces both old adjacency matrices and the old root. The two 23 owners are nonisomorphic. Their vertex-deletion height multisets are respectively \(3,5,5,9,9,13\) and \(1,9,9,11,11,11\).

A fixed-root continuation with address \(x\) reads its bits from low to high. Append a vertex beaten by the entire current tournament, except that at bit one it beats the root. For \(b=x\bmod2\), the resulting height of any state is \(h-eb+ux-gQ(x)\), with the same autocorrelation \(Q(x)\) on the four backgrounds. Thus reversing \(\{3,4\}\) always gives a difference of two on the first side of the square and a difference of \(4+2x\) on its other side. The interaction between the two physical arcs has absolute size \(2+2x\). The common scalar 23 loses both the direction and the size of the exterior response. [Rooted recurrence and autocorrelation](../chanpak_shared29_midpoint_20261129/ROOTED.md)

## The contact at 63 and a unique Fermat contact

Mark vertex 5 instead. Append two vertices successively, each with its only outgoing arc to vertex 5 among all vertices already present. On the four backgrounds in table order the resulting heights are
\[
                            73,\ 77,\ 63,\ 61 .
\]
The bottom two are an actual \(63\leftrightarrow61\) flip on eight vertices. Their outgoing row lists are
\[
 (238,236,248,240,195,16,160,32),\qquad
 (238,236,248,224,203,16,160,32).
\]
Thus \(63=7\cdot3^2\) has a construction on precisely the arc that exchanges 25 and 23 on the initial other side of this square. Ordered joins with \(k\) directed triangles give \(61\cdot3^k\leftrightarrow63\cdot3^k\) by the same arc. Their gap is \(2\cdot3^k\).

Insert an additional nonempty block \(T\) just before site 5 among its clones. Specifically, first add a twin beaten by 5, use that new twin as the root for the two contacts just described, and replace the earlier site 5 by \(T\). When the earlier block is empty this gives exactly the four order-eight counts above. For a nonempty earlier block the bottom two outputs \(L,U\), in the same row order, are
\[
 L=123h+60P_2(T)=60S_2(T)+3h,\qquad
 U=127h+65P_2(T)=65S_2(T)-3h .
\]
The calculation counts quotient words that use every ordinary site once. A visit to the repeated block is one maximal run. The complete coefficient table is

| Corner of the original square | Zero runs | One run | Two runs | Three or more |
|---|---:|---:|---:|---:|
| 25 | 73 | 133 | 60 | 0 |
| 23, flat neighbor | 77 | 155 | 75 | 0 |
| 23, doubling neighbor | 63 | 123 | 60 | 0 |
| 19 | 61 | 127 | 65 | 0 |

The zero-run column applies only to an empty block. For direct enumeration, at a state consisting of a used set of ordinary sites and a last symbol, append either an unused legal ordinary site or the block symbol when the last symbol beats the block. Weight a block step by the indeterminate marking a visit. Include a stopping term of one whenever all ordinary sites have appeared. Consecutive block symbols are disallowed, so this recurrence is finite. The coefficients count precisely the skeletons to be filled by ordered runs. [Exact enumeration](pairs.py)

In particular \(L+U=125S_2(T)\) and \(13L-12U=75h\). The difference \(U-L=4h+5P_2(T)\) is at least four, so the original unit crossing at 62 occurs only for the empty earlier block in this construction. The target \((L,U)=(243,257)\) forces \(h=1\) and \(S_2=4\), hence a transitive block of exactly two vertices.

For transitive \(T\) of size \(t\ge1\) the endpoints simplify to
\[
                       L=60\cdot2^t+3,\qquad U=65\cdot2^t-3.
\]
There is exactly one Mersenne number, one Fermat number, and one power of three on these two sequences. The Mersenne number is \(127\) at \(t=1\), paired with \(123\). The Fermat prime is \(257\) at \(t=2\), paired with \(243=3^5\).

For the Mersenne test, \(L+1=4(15\cdot2^t+1)\) cannot be a power of two. If \(U=2^d-1\), comparing 2-adic valuations in \(65\cdot2^t=2^d+2\) gives \(t=1\), then \(d=7\). Similarly \(L\) is divisible by three and exceeds the only Fermat number divisible by three, namely 3. If \(U=2^{2^k}+1\), its size forces \(k\ge2\). The equation \(65\cdot2^t=2^{2^k}+4\) forces \(t=2\), then \(k=3\). Finally \(U\) is always prime to three. If \(L=3^a\), reduction of \(20\cdot2^t+1\) modulo eight forces \(a-1=2d\). The consecutive coprime integers \((3^d-1)/2,(3^d+1)/2\) have product \(5\cdot2^t\). Their odd member is 1 or 5, forcing \(d=2,t=2\). Thus any further Fermat prime would lie outside this pair of explicit height sequences.

## The exponent-61 search under arbitrary cloning and fixed-root continuations

**FINITE-EXACT with an unlimited final address.** In the six-site square, replace the last site 5 by a transitive block of \(m\ge1\) sites. Mark any vertex, either in this block or outside, then allow any fixed-root binary continuation. Test either orientation of all four square sides against \(E_{61}-1,E_{61}+1\). No inflated case with \(m\ge2\) works. At \(m=1\) the only remaining case is the inherited flat pair rooted at 0, with its unsolved scalar midpoint equation.

To see the finite length bound, the four initial heights in table order are
\[
 12\cdot2^m+1,\quad 15\cdot2^m-7,\quad
 12\cdot2^m-1,\quad 13\cdot2^m-7 .
\]
Each comes from at most two runs, since the only successor outside the block is 4. The numbers of quotient words with two visits are respectively \(12,15,12,13\). The one-run counts are the four six-site heights. The rooted continuations never decrease height: \(u\ge g\ge e\), by taking a singleton final root path and by truncating the final root of a path ending there. All \(m\ge118\) give heights too large.

For the remaining 117 lengths the script computes each rooted register without building the large tournament. It enumerates a path or an ordered pair of paths on the five ordinary sites and inserts block runs in separated gaps along each path. A block with \(r\) runs has \(r!{m\brace r}\) ordered surjective allocations. For a root inside the block the designated run must end at the root for \(e\) or begin with it for \(u\). If \(v\) sites lie on the prohibited side of that root, the corresponding number is
\[
 \sum_{j=0}^{r-1}(-1)^j{r-1\choose j}(r-1-j)^v(r-j)^{m-1-v}.
\]
This is inclusion-exclusion on the other runs, after fixing the root's color. Inside the block \(g\) is the ordinary height with a shorter block. The finite control compares every computed register to actual subset DP through \(m=3\).

For two states the [paired inverse](../torsion_24_prime_graphs_20261129/NINES.md) eliminates the common \(Q(x)\). The coefficient of \(x\) is \(g_2u_1-g_1u_2\). Among all root, side, parity and endpoint-order choices, 119,082 fail divisibility, address sign or parity, 718 integer addresses fail at direct height evaluation, and six singular choices give inconsistent equations. The two compatible singular choices are the two possible low bits on the previously known flat pair. These 119,808 cases classify all finite address lengths in the stated family. They leave the exponent-61 crossing open outside the ruled-out cases.

Use Python 3 to run [pairs.py](pairs.py) with bytecode disabled in this directory to reproduce the one-site census, joint relabeling, contact counts, quotient coefficients and target inverse.

## A small relative gain must be inside a strong component

**PROVED.** Let \(T\) be a tournament of height \(H\). Reversing an arc between different strong components either preserves \(H\) or increases it by at least \(H/2\). The zero case exchanges two consecutive singleton strong components.

To prove this, cut the ordered component list anywhere between the two affected components, giving an ordered join \(X\to Y\) and arc \(a\to b\) with \(a\in X,b\in Y\). Write \(e_X(a)\) for paths ending at \(a\), \(s_Y(b)\) for paths starting at \(b\), \(u_X(a)\) for the ordered two-slot covers of \(X\) whose second slot starts at \(a\), and \(v_Y(b)\) for the reverse statistic whose first slot ends at \(b\). The complementary slot in each case may be empty. Before the flip the paths lost are exactly those passing from \(a\) directly to \(b\), of which there are \(e_X(a)s_Y(b)\). Every gained path must contain \(b\to a\). On each side of that step the path has its \(X\) part before its \(Y\) part. Splitting these four runs gives exactly \(u_X(a)v_Y(b)\) gained paths. Cutting each old \(X\)-path immediately before \(a\), or each old \(Y\)-path immediately after \(b\), shows \(u_X(a)\ge H(X)\), \(v_Y(b)\ge H(Y)\).

If \(a\) is not a sink in \(X\), take a path ending at \(a\) and move \(a\) just before its first outneighbor in that path. All earlier sites beat \(a\), so the resulting path is directed. Removing \(a\) and putting it back last recovers the old path, and the new path does not end at \(a\). Hence \(e_X(a)\le H(X)/2\). The reversed argument gives \(s_Y(b)\le H(Y)/2\) unless \(b\) is a source in \(Y\). If either bound applies then the gain is at least \(H(X)H(Y)/2=H/2\). Otherwise \(a,b\) are consecutive singleton components, and exchanging their positions is an isomorphism.

For a triple \(61d,63d,65d\) obtained by two separate flips of the center, both flips must therefore lie within strong components. For \(d=3^j\), both must lie in the **same** component. Indeed the ratio at either exit is \(61/63\) or \(65/63\), already in lowest terms, so the edited component has height divisible by 63. The center contains only one prime factor seven. All other components have heights that are powers of three, and can be deleted simultaneously, dividing all three heights by their product. Thus the first index \(j\) on this ray with a two-exit center always has a strongly connected witness at exactly that index. An individual low-relative-gain intercomponent exit is excluded regardless of the size or the choice of singleton padding. [Previous all-size obstruction at \(j=0\)](../moore_chanpak_gap63_core_exit_20261129/README.md)
