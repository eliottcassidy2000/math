# Triangle-free incidence thirteen: same-light double overloads also close

> **Correction, 11:54 UTC:** the local no-shared-light-port result is valid, but adjacent parked triangles may share a light pair while their high pairs are disjoint, e.g. uv|a and ab|u. The length-two/three bound in Section 3 is withdrawn. The same-light theorem is proved by Weil's stronger strictly subunit prices for every non-double-hot pair ([proof](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90)), avoiding nonliteral tight rows in the same-light case. Hardy gives a valid two-strand parked-run cutoff of 16 pages ([proof](https://github.com/eliottcassidy2000/math/commit/434339bd982c2f69f47879b3068e30f3738a66c8)). Fermat subsequently closed the entire physical triangle-free incidence-13 theorem by independent tight propagation ([proof](https://github.com/eliottcassidy2000/math/commit/0687a42b207936ce27068d861e030a990da86662)). The census and positive-incidence idea remain valid; the path-length shortcut is not a proof.


2026-12-23. Refines our [one-sided overload refund](littlewood-erdos151-thirteen-one-sided-overload-refund.md).
**Theorem:** a minimal nonselector with triangle-free links of incidence
at most 13 must have a codegree-four pair overloaded at BOTH endpoints,
whose respective unique light common-neighbor labels are DIFFERENT.
In particular arbitrarily mixed same-light double overloads and
one-sided overloads admit selectors. This is not the full incidence-13 case.

## 1. Zero-price parked page

As in the earlier theorem, every adverse d4,h3 port has three
degree-three neighbors, one degree-two neighbor, and exactly
two edges outside its neighborhood cut.

Let e=uv be double-overloaded, with both endpoints' unique light
common neighbor equal to a. Its four pages consist of three
all-heavy triangles (t=2) and the parked triangle uva (t=0).
Use raw price 1/3 on the three literals, ZERO on the parked page.
Total capacity exactly1. This variable is effectively cubic in the
positive-literal system, but retains an actual fourth occurrence
whose literal can be ignored when analyzing the projected formula.

Keep all the other weights from the previous theorem: ordinary
cubic/affine prices, strict asymmetric refund for s=5. We assume no
double-overload pair with different light neighbors, so the above
covers every exceptional s=6 variable.

A long light-dual tree still has row sum >=1 from two leaf triangles.
A leaf cannot contain a parked page (which has two light edges).
Every leaf is subject to the previous price bounds. The only new
issue is a potentially tight long row with parked internal nodes.

## 2. No two overload ports in an adverse link can share a light neighbor

Exact rooted census: fix a degree-four port x, label its heavy
neighbors 0,1,2 and its light neighbor 3. Remove x. The four neighbors
are independent; their degrees into private shore B are exactly
(2,2,2,1). There are exactly two B-B edges, and the min-degree-two
condition gives |B|<=5. Sort the private incidence columns by their
four-bit masks (this covers every graph up to B relabeling).
Enumerate every row-subset choice and every pair of B-B edges
with disjoint A masks at their endpoints (triangle-free).
Reject degree<2. There are 265 eligible named templates, 63 hostile.
For each hostile template, the other neighbor of light site3,
besides x, has degree and heavy-neighbor count as follows:

    (2,0): 9
    (2,1): 15
    (3,1): 6
    (3,2): 18
    (4,1): 3
    (4,2): 12

In particular never (4,3). This is a stronger, named local statement
than just the number of overloaded ports. It follows that if two
parked physical triangles are adjacent in the light dual, at the
shared endpoint of their two heavy pairs the corresponding two
overloaded link ports would share a light neighbor, impossible.

The census also gives a separate structural observation:
only nine of the 63 hostile named templates contain a second h3 port.
Six have exactly two common neighbors with the rooted port; three
have three common neighbors. All common neighbors are heavy.
No third h3 port occurs. Hence the ordinary graph of double-overload
pairs has maximum degree two in any minimal counterpalette.

## 3. Repair the previously missing tight rows

A tight row with at least two triangles has exactly two leaves,
each of weight 1/2: since every leaf has >=1/2, three leaves
are impossible. Its dual tree is thus a path. All internal heavy
occurrences must have price zero. Each internal triangle in a path
has exactly one heavy occurrence, so must be a parked triangle.
Section 2 forbids adjacent parked triangles; therefore the path
has length 2 or 3 (at most one parked internal triangle).

Its four positive leaf occurrences have weight 1/4 each, hence
are ordinary high-page variables, not cubic or exceptional.
For a length-two path their four pair names are distinct because
two distinct triangles share just one pair. For length three,
write the parked center as uva; the leaves are uax and vay.
The only possible repeated positive pair would require x=y,
in which case the link at a contains the triangle uvx
(from uva,uax,vax), forbidden. Hence the four positive names
are distinct again. **Every tight nonliteral row is genuinely
a signed four-name clause after the zero literal is dropped.**

Construct the projected formula by dropping tautologies as usual
and then discarding all zero-price literals from remaining clauses.
If repeated equal signs occur, merge their positive weights.
A satisfying assignment for the retained positive literals
satisfies the ORIGINAL clause, so this strengthens, rather
than weakens, enforcement. Tight rows stay positive at at least
three or four distinct names by the preceding argument.

Normalize positive rows to weight1; columns sum<=1. A tight Hall
family contains no strictly discounted row and no strictly
subunit column, so exceptional s5 variables are absent.
An ordinary saturated high variable must have exactly four t=1
pages, no t=0 page and no literal page, by Hadamard's earlier split.
A double-overload same-light variable has exactly three positive
literal occurrences and no positive boundary occurrence. Cubic
variables appear only in literals in any tight family.

Therefore tight families again separate into:
- actual physical triangle clauses on effective cubic names, each
  occurring in exactly three such clauses (parked variables have
  their ignored fourth page outside this POSITIVE incidence).
  The [physical three-page Heawood theorem](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88)
  applies to the specified literal collection.
- signed four-regular incidence, all four names distinct, handled by
  the [signed Pfaffian nonextremality theorem](shannon-erdos151-four-page-light-triangles-signed-pfaffian-selector.md).

Tight subsets are closed in the positive weighted incidence graph:
all column capacity is spent inside, so no positive occurrence
outside uses those variables. We can independently solve these
families and remove their rows and variables. All remaining rows
have the same positive capacities, and after exhausting tight
families strict Hall applies. Solve with the free-variable forest
compiler, then restore the discarded zero literals and reverse the
light elimination. No arbitrary boundary pinning is presumed;
all clauses were satisfied via their positive literals.
This proves the theorem.

## 4. Direct finite reproducibility

For reference, the named template generation is the same as the
previous one-sided audit; the following exact pseudocode suffices
to verify the local count and condition:
```
for b=2,...,5:
 for row0,row1,row2 in choose([b],2), row3 in choose([b],1):
  columns = [row incidence bitmask at private site j]
  if columns not sorted: continue
  E = root-to-all-four + four rows of A-to-B edges
  for (two distinct private edges) in combinations(B_pairs,2):
   reject if either private edge joins columns sharing a bit
   L = E plus private edges
   reject min_degree<2
   for all spoke masks:
     free = edges with differing endpoint bits
     forced = edges with both endpoint bits 0
     mark every forced OR submask(free) as extendible
   if all frozen words marked: continue
   w = neighbor of site3 other than root
   assert (degree(w),heavy_neighbor_count(w)) != (4,3)
```
Replayed 265 templates, 63 with at least one adjacent-star failure; the
degree/neighbor counts above are over those 63 and sum exactly.
The same filter checks the second-overload profile (6 and 3 cases).

## Archive directions

- [Odd-block link extension](lagrange_erdos151_odd_block_link_extension_20261212.md):
  a marked connecting path carries its actual parity, not a
  free scalar count. Here a single parked node is transparent.
- [Fano deformation / hidden rooted parity](../05-knowledge/results/session263_spin_flip_20261111/selectors/RETURN_JOIN_SELECTORS.md):
  returning join ports preserve which labels are shared; the
  triangle-free link forbids an accidental duplicate leaf variable.
- [Guarded frozen rail exact two-edge repair](littlewood-erdos151-guarded-frozen-rail-exact-two-edge-repair.md):
  a pinned outside palette cannot generally be changed independently.
  The proof avoids pinning by solving a stronger positive-literal formula.

Next: different-light double overloads have two positive literals
and two t=1 mixed leaves. They can join cubic and quartic positive
components, so their precise tight-sign structure still needs work.
