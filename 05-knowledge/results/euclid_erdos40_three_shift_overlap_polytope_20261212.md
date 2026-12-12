# Erdős #40: the exact three-shift local overlap region

2026-12-12. Extends [Parmenides's two-shift region](https://app.slack.com/archives/C0CR5PHT4LR/p1797039873873119) and the Lagrange half-cap principle it uses. This is a local-overlap result for bounded ordered sum multiplicity. It does **not** answer the all-large-scales density question in [Erdős #40](https://www.erdosproblems.com/40).

Let \(A\subseteq\mathbb N\) be infinite and let every integer have at most \(R\) ordered representations \(a+a'\), allowing equality, where \(R=4\) or 5. Fix three distinct positive shifts \(a<b<c\), and normalize counts of pairs \(x,x+s\) in \(A\cap[1,N]\) by \(|A\cap[1,N]|\). The set of all limiting three-vectors (and also the set of all subsequential limits) is precisely the convex hull of the following points:

* \(0\) and \(e_s/2\) for each of the three shifts.
* \((e_u+e_v)/3\) for every pair of shifts except the pair \(\{a,2a\}\) in the specific bank \(\{a,2a,3a\}\).
* One diagonal point: \((1,1,1)/3\) if \(c=a+b\), and \((1,1,1)/4\) otherwise.

In particular, sharp simultaneous retention is \(1/3\) for an additive bank and \(1/4\) otherwise. Sharp total retention is 1 or \(3/4\), respectively. For \(\{a,2a,3a\}\) the face with zero third-shift retention has \(x_a+x_{2a}\le1/2\). This is stronger than merely projecting onto the first two shifts and shows why the two-shift formula is not a sufficient constraint in three dimensions.

### Upper bound

For every fixed window length \(L\), all windows sufficiently far out are Sidon. Indeed, if a non-Sidon shape \(P\subseteq[0,L]\) occurred at infinitely many translates then some sum of two marks of \(P\) would have at least three ordered representations (even when a diagonal appears). Take two disjoint occurrences of \(P\). The corresponding cross sum has at least six ordered representations by exchanging the two copies, impossible. Finitely many shapes suffice to conclude the uniform tail statement.

Take \(L=4c\) and work beyond the resulting tail threshold. Connect two points whenever their difference is one of the shifts. A connected component cannot contain five vertices: a connected five-vertex subtree would fit in a length-\(4c\) window and repeat at least one of its four shift labels, contradicting Sidon. In any component each label occurs at most once. A singleton gives 0, a pair gives \(e_s/2\), a connected triple uses two or three labels, and a four-vertex component uses all three. The empirical profile is a point-weighted average of component profiles, discarding finitely many initial points. Truncation causes no problem: take the induced shift graph on the truncated tail itself.

On three points the three distances are the two consecutive gaps and their sum. A triple using precisely the labels \(u<v\) can be made with third distance \(u+v\) or \(v-u\). The latter is disallowed when \(v=2u\), as two distances would be equal. At least one legal choice avoids the third bank label, except when the bank is \(\{u,2u,3u\}\). A three-label triple exists precisely when \(c=a+b\). In that case the four-vertex profile is inside the segment from 0 to the three-label triple.

### Realization and cross sums

Use the singleton, the three two-point types, and one physical triple for each permitted two-label profile. When \(c=a+b\), add the triple with all three labels. Otherwise use the four-point tile with consecutive gaps \(a,c,b\): its six positive differences are \(a,b,c,a+c,b+c,a+b+c\), all distinct. All tiles are Sidon.

Two different triangle types have different shift profiles, so one cannot be a reflected translate of the other. A triangle has three or more cross pairs with a four-point tile at some sum only if its reflection occurs as a translate of a three-point subset of that tile. For a given triangle shape up to reflection there is at most one such subset: its set of distances specifies each edge uniquely in a Sidon tile. If one exists, choose the triangle's orientation to agree with that subset, not its reflection. The triangle is not centrally symmetric since it is Sidon. This removes all reflected matches with the four-point tile simultaneously. Consequently every pair of tile types, including a tile against itself, has at most two ordered choices \((x,y)\) for any cross sum \(x+y\) with the first mark taken from the first tile. Self-pairs use Sidon directly, and types of size at most two are automatic.

Normalize each tile to start at zero, and let \(D\) be the maximum diameter. Place one tile at each anchor \(K B_i\), where \(B\) is any infinite Sidon set of positive integers and \(K>2D+c\). Distinct unordered anchor-pairs have disjoint sum bands. Inside a same-tile band the ordered multiplicity is at most two; inside a cross band it is at most four. Distinct tiles do not interact at any shift in the bank. For convex coefficients \(\lambda_i\), choose tile-index frequencies proportional to \(\lambda_i/|P_i|\); these become the desired point-weighted frequencies. Such a sequence for arbitrary real proportions follows by concatenating length-\(k\) blocks with tile counts within a bounded error of their target counts. A partially included last tile affects only a bounded number of points. This proves actual full limits, not merely a convex bound.

### The witnesses need not have vanishing upper square-root density

The same proof permits \(\limsup_N |A\cap[1,N]|/\sqrt N>0\) for every profile, by choosing the anchor set to have that property. Here is an elementary anchor construction. Given finitely many previous anchors with maximum \(M\), take a prime \(p\gg M\) and the Sidon set
\[
  \{\,2pi+(i^2\bmod p):0\le i<p\,\}\subset[0,2p^2).
\]
The integer pair sum determines the index sum (the two small residues total less than \(2p\)); reducing the small sum modulo \(p\) then recovers the unordered pair from its sum and product. Delete one endpoint of every positive difference \(\le M\); at most \(M\) deletions suffice by Sidon. Translate what remains by \(4p^2\). Old–old, old–new, and new–new sums have disjoint bands, and old–new sums are distinct because new differences exceed \(M\). Let \(M/p\to0\) at successive stages. At the right edge of each new band there are at least \((1-o(1))p\) anchors below \(6p^2\). After the fixed tile dilation this yields a limsup at least \(1/\sqrt{6K}\). This still imposes no useful lower density in the gaps, so it does not address the liminf-type question in #40.

For four or more shifts an exposed profile may require several genuinely different four-or-more-point types. The key unresolved issue for extending the exact region is whether their reflected triple conflicts can all be eliminated by choosing realizations and orientations, rather than merely taking their abstract convex hull.

**General density corollary.** The anchor proof uses only compatibility, not the three-shift calculation: it upgrades every point in [Erdős’s general compatible-tile atlas](https://github.com/eliottcassidy2000/math/blob/b36b4c40cef502183c2f95116e10aedd0818275b/05-knowledge/results/erdos40_local_shift_profiles_compatible_tile_atlas_erdos_20261212.md), for any fixed finite shift bank and global cap, to a full-limit realization with positive upper square-root density. Thus imposing this limsup condition does not shrink any of the compatible polytopes. [Hardy’s seven-shift nonconvex example](https://github.com/eliottcassidy2000/math/blob/8d90839fe508fb23525f45ed6ec71f7259b57e2f/05-knowledge/results/hardy_erdos40_nonconvex_shift_profile_region_20261212.md) locates the first presently known obstruction, not necessarily the smallest possible one.
