# Darby's actual forward links project to two shift graphs

This is a forward-link constraint on the [published Darby Γ₁ graph, Definition 3.5](https://doi.org/10.1006/jctb.1999.1903) on G_(ω³), following the [finite exact edge-link calculation](https://github.com/eliottcassidy2000/math/commit/807e210b22379d38c78c1253ef1d8a25b60d499c). It sharpens “each forward link is finite” but does not give a uniform coloring of those links.

Fix a vertex A. Index the open gaps between its consecutive labels in increasing order by integers. If B is a forward Γ-neighbor, its four maximal B runs in the merged A,B sequence occupy four distinct gaps. Write their indices as
```
g(B) = (g₀,g₁,g₂,g₃),   g₀<g₁<g₂<g₃ .
```
Each B run contains a B box mark. The A labels between g₁ and g₂ contain at least one A triangle mark and no A box. The flanking A segments between its other consecutive g's contain no A triangle and no A box.

## Central containment and a shared endpoint

Suppose B and C are both forward neighbors of A and B≺C are adjacent. Write h=g(C). Because B is the outer vertex in B,C, every B box mark lies outside C's numerical span, with a B box on each side. Thus C is contained between two consecutive B boxes. Their A-gap indices cannot be equal (C occupies four distinct gaps), and must be consecutive among g₀,g₁,g₂,g₃ because each of the four B runs has a box. The interval containing C must be the **middle** one: C's two middle A gaps contain an A triangle mark between them, whereas neither of B's side intervals contains an A triangle. This proves
```
g₁ ≤ h₀ < h₁ < h₂ < h₃ ≤ g₂.
```

The two middle C runs in the A-projection merge into the same run in the B-projection: their A-gap positions are strictly between g₁ and g₂, where no B coordinates occur. But C still needs four distinct runs in the B-projection. Therefore at least one of the two outer C runs from the A-projection must split under a B coordinate. This can only occur in gap g₁ or g₂, where B is present. Hence
```
h₀ = g₁   or   h₃ = g₂   (possibly both).
```

As a corollary this reproves the no-K₄ property directly on a forward link. If B≺C≺D were a triangle there, C→D would confine the four gaps of D strictly inside (g₁,g₂), so the required B→D touch would be absent.

## A logarithmic coloring bound, and a limitation of the gap projection

Let L(a,b) be the index of the highest differing binary digit of a<b. For adjacent shift pairs (a,b),(b,c), a<b<c, these indices are always different: otherwise the shared b would need opposite values at the same highest differing bit. Give B the ordered pair of labels
```
(L(g₀,g₁), L(g₂,g₃)).
```
A left touch is a shift of the first pair and a right touch shifts the second pair in the opposite order. Thus one label changes on every forward-link edge. If A has m labels, its forward link has chromatic number at most ceil(log₂(m+1))², no matter how large its numerical coordinate gaps are. Equivalently the oriented forward link is constrained by two explicit shift-graph tests on marked boundary positions.

This condition alone cannot give a constant coloring bound. For an abstract increasing pair i<j on labels 1,…,s, take the four-gap tuple
```
(i, j, 4s−2j, 4s−2j+1).
```
In the graph defined just by central containment and touching, these tuples induce the ordinary shift graph: (i,j) touches (j,k) on the left for j<k; right touching is excluded by parity, and absence of the left identity excludes any other edge. The chromatic number of the shift graph is ceil(log₂ s): with any proper coloring, the sets of colors on outgoing pairs from distinct labels are different (a shared-label shift separates them), giving at most 2^b labels with b colors; the highest-bit rule gives equality.

This embedded shift graph is in the **abstract gap constraint**, not a verified subgraph of the actual Darby forward link. The remaining test is whether B's and C's own ordinal countdowns and their triangle marks allow arbitrarily large shift graphs inside a single fixed A, or force a bounded coloring despite them. Either way, retaining just the gap nesting and touch is not enough to settle [#592](https://www.erdosproblems.com/592).
