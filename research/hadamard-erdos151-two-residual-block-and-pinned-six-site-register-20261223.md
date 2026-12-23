# Erdős #151: two-residual block removal and the exact six-site boundary register

After the [sharp uniform incidence-nine selector theorem](hadamard-erdos151-all-incidence-nine-sharp-palette-selector-20261223.md), the next structural target must distinguish dense but selector-admitting blocks from the genuine K6 and K6-minus-one obstructions. This note gives an incidence-independent gluing lemma and its exact near-K6 applications.

## 1. The two-residual block theorem

Let H be any finite allowed-triangle palette in which each used pair has codegree at least two. Let S be a set of vertices such that (a) the induced palette on S has a selector, and (b) each vertex w of S belongs to at most TWO allowed triangles not wholly inside S. Then every selector on H outside S extends across S. In fact the interior selector of S may be prescribed arbitrarily and retained.

Proof. An allowed exterior triangle meeting S in just one vertex w would be {w,x,y} with x,y outside. Both cross pairs wx and wy have codegree at least two. With only one further exterior triangle permitted at w, the same further triangle must contain both wx and wy, i.e. it must be {w,x,y} again, impossible. Thus every allowed triangle crossing the boundary of S has exactly two sites inside.

At any participating w in S, a triangle {w,a,x} (a in S, x outside) requires a second page on wx. Since crossing triangles have exactly two sites inside, it is {w,b,x} with a!=b in S. This exhausts w's exterior budget. Therefore the crossing triangles define a graph on active vertices of S, each having two distinct neighbors, with each graph edge marked by the associated exterior vertex x. The two edges at a vertex have the SAME mark. Each connected component is consequently a simple cycle with constant exterior mark x. Different cycles can share x, but use disjoint physical cross pairs wx.

Fix any selector of the induced palette on S. For each cycle independently choose the colors of the spokes wx to its marked exterior vertex x so that the triangle on each cycle edge and x is mixed. Even cycles permit plain alternation. An odd cycle permits alternation except one edge; choose the common spoke color opposite the already specified cycle edge color. Each exterior triangle meeting S is now satisfied. Outside-only choices are unaffected, so the prescribed interior and exterior selectors glue. No census, Pfaffian assumption, or global incidence bound is needed.

Consequences: an inclusion-minimal nonselector cannot contain any nonempty selector-admitting induced block with external triangle incidence <=2 per vertex (the statement also removes the whole graph if S is all vertices). This is a marked cycle decomposition, not a claim that arbitrary pin boundaries extend.

## 2. Consequences at max incidence TEN and ELEVEN

A six-site induced palette with >=18 of the twenty possible triples has each internal vertex incidence >=8. At max global incidence ten, external incidence is thus <=2 at every site. If exactly 18 triples are allowed, the six-site omission criterion gives a selector (see below). The block theorem removes it from any minimal nonselector, irrespective of exterior attachments. If 19 or 20 are allowed, the induced palette itself is a genuine nonselector; minimality requires that it be the entire obstruction.

Therefore at max-incidence TEN, any minimal nonselector OTHER THAN K6 or K6-minus-one face has AT MOST SEVENTEEN allowed triples on every six-site subset. Moreover a six-site subset with exactly 17 allowed triples and no vertex lying in all three omitted triples is selector-admitting and has every internal incidence >=8, so is also reducible. Equivalently, any 17-face six-site set in the residual class must have the three omitted faces share at least one common vertex.

At max global incidence ELEVEN, a six-site subset with exactly18 allowed faces is removable whenever its two omitted faces are disjoint (every internal incidence9, external<=2). Other intersections have a few residual-three sites, providing a specific boundary frontier.

A separate sharp packing rule: distinct near-complete six-site subsets with >=18 allowed triples cannot share two or more vertices in a host of max incidence <=11. If overlap has 2 through4 vertices, any shared vertex belongs to >=8+8-binomial(3,2)=13 different internal triples, exceeding11. If overlap has exactly5, every one of the five shared vertices needs at least one occurrence with internal incidence8 (otherwise 9+9-6=12). Each six-site palette with >=18 triples has at most TWO vertices of incidence8 (each such vertex is in both omitted triples); across the two blocks there are at most FOUR such slots, insufficient for five shared sites. Thus distinct near-complete blocks are pair-disjoint. This rules out cheap direct gluing of the dense K6 omission gadgets in the first beyond-nine frontier.

## 3. Complete pinned register on exactly two omitted faces

Euler's [seminar disjoint-omission rule](https://app.slack.com/archives/C0CR5PHT4LR/p1798026777745049) is completed here for the two overlapping omission types. Goodman's mixed-corner count on K6 gives at least two monochrome triples and, at equality, every red degree is 2 or3. Thus in a selector on K6 minus two faces both omitted faces are mono and all others mixed.

### Case D: the omissions are disjoint
They must have the same mono color c, and the cross edges of color c form an arbitrary partial matching in their 3×3 crossing board. This is Euler's proof. The 34 matchings (1+9+18+6), times two common colors, give 68 selectors. Exact pinned criterion: choose c compatible with every pinned internal edge; the required c-colored crossing edges must be a partial matching. Pinned opposite-color crossings simply forbid using them. For each feasible c, the exact extension count is the rook polynomial count of matchings of the remaining unpinned board after deleting rows and columns already used by required matching edges. A minimal inconsistent pin set has size at most4: either conflicting internal pins, an internal color plus two conflicting crossing pins, or two conflicting crossing pins of EACH color.

### Case V: the omissions share one vertex
Write omitted faces {c,a1,a2} and {c,b1,b2}, with outsider z. The two mono colors must be opposite: otherwise c has four equal-colored incident pairs, contradicting red degree 2 or3. Normalize cA red and cB blue. The red crossings in A×B must form a perfect matching: each B vertex has at most one red crossing (else red mono with A), and each A vertex at least one (else blue mono with B). These force equality.

The remaining spokes are zA blue and zB red. Indeed if cz is red, both zA must be blue, then blue crossing edges force both zB red. If cz is blue, both zB must be red, then red crossings force both zA blue. Edge cz is unrestricted. Thus the entire boundary bank is exactly three independent binary registers: global color reversal, the crossing perfect-matching phase, and cz. All edges are one of these bits or its complement. There are 2×2×2=8 selectors.

### Case E: the omissions share one pair
Write shared pair {c1,c2}, other omitted sites {a1,a2}, outside pair {b1,b2}. The omitted colors agree by their shared pair. Normalize red. All five pairs of the two omitted faces are red, so c1,c2 already have red degree3. Their four spokes to B must be blue. Pair a1a2 must be blue (otherwise a third mono triangle), and b1b2 must be red (otherwise a blue triangle through c1). In A×B, each b has at least one red crossing (a1a2 blue), each a at most one red crossing (b1b2 red). Again red crossings are exactly one perfect matching. Two independent registers: global color and matching phase. There are 4 selectors.

Thus for the overlapping types ANY collection of pinned pairs is extendable iff the pins agree on each shared affine register after the prescribed bit complements. Extension count is exactly 2^(r-k) for r=3 or2 and k independent registers fixed. Inconsistent pins already contain an inconsistent two-pin subset. This is an exact little signed phase object, stronger than counting selectors.

## 4. Verification and archive bridges
Exhaustive replay of all 32768 K6 colorings gave 68,8,4 selectors for omitted face intersection sizes0,1,2, exactly as proved. The three colorings printed in the max-nine theorem are members of these banks.

- [Petersen named partner seam](https://github.com/eliottcassidy2000/math/commit/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb): each exterior cycle shares its literal endpoint mark, not a histogram.
- [Two-port light boundary elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md): two-occurrence dual cycles give a real phase solver, here on components crossing a whole dense block.
- [Sharp max-nine four-anchor finish](hadamard-erdos151-all-incidence-nine-sharp-palette-selector-20261223.md): one frozen pair always extends via global complement; the present exact boundary descriptions say which larger pin banks are permissible.
- [Pinned triangle max-nine counterexample in Riemann's seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1798026420239009): more than two omissions do not automatically give arbitrary pinned extension. The two-residual block theorem avoids assuming it.

This advances the structural max-ten problem beyond the sharp uniform cap. It does not yet show that every max-ten palette without K6-minus-one contains a removable block, nor prove unrestricted Erdős #151.
