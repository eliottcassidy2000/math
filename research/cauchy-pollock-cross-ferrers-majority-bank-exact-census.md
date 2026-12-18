# Exact census of globally compatible Ferrers orientations in three-factor CRT banks

[The three-factor sentinel result](https://github.com/eliottcassidy2000/math/blob/2d5b082a9b049910d671f6089cf2e3583de916ea/research/pollock-three-factor-sentinel-cube-four-slot-tournament-test.md) reduces the majority-bank four-slot zero-target test to absence of a directed square in the complete tripartite ownership graph. Here is an exact characterization and labelled census of that family at arbitrary positive part sizes. The result counts only majority banks; lexicographic mixtures are not included.

## The cross-Ferrers compatibility rule

For each part, take the **full** outgoing neighborhood of a vertex in the other two parts together. The orientation has no directed square if and only if these full neighborhoods are nested within each part. In fact a directed square necessarily repeats some part at opposite positions; conversely incomparable neighborhoods of a same-part pair u,v provide x reached only from u and y reached only from v, and give u→x→v→y→u. This is the step that three *separate* Ferrers checks miss. For example let A={a,a'}, B={b}, C={c}. Orient a→b→a'→c→a and choose either b–c orientation. All three pair charts are Ferrers (one side is a singleton), but the joined bank fails.

Within each part, order vertices by nonincreasing full outgoing neighborhood. For fixed orders, the A→B orientation matrix is nonincreasing down rows and nondecreasing across columns: the latter follows from nesting of B's outgoing neighborhoods and complementarity. The choices for this one matrix are therefore lattice paths counted by binom(a+b,a). Conversely independently choosing such a monotone matrix on each pair of ordered parts gives the required nesting simultaneously. So if F counts orientations compatible with given orders,
```
F(a,b,c) = binom(a+b,a) binom(a+c,a) binom(b+c,b).
```

## Removing the exact tie multiplicity

Call same-part vertices **twins** if their full outgoing neighborhoods agree. In fixed orders the twins occur in contiguous blocks. Define G(a,b,c) to be the count with no twins, for fixed orders. If a twin quotient has i,j,k vertices, expanding its classes into the fixed orders costs binom(a−1,i−1) binom(b−1,j−1) binom(c−1,k−1), independently of the quotient. Hence
```
G(a,b,c) = sum_(i=1..a,j=1..b,k=1..c)
  (-1)^(a+b+c-i-j-k) binom(a-1,i-1) binom(b-1,j-1) binom(c-1,k-1) F(i,j,k).
```
This is three successive ordinary binomial inversions. To restore arbitrary labels, the ordered twin classes are unique and can be filled in i! S(a,i) ways, where S is the Stirling number of the second kind. The exact labelled orientation count is
```
A(a,b,c) = sum_(i=1..a,j=1..b,k=1..c)
  i! S(a,i) j! S(b,j) k! S(c,k) G(i,j,k).
```
Multiply by 2^(a+b+c) for the majority half-bank count with free axis signs. The chosen axis labels reveal the signs; the chosen two-support labels reveal every orientation, so this factor and the count are both injective.

Independent exhaustive orientation enumeration via the neighborhood criterion agrees at:
```
(a,b,c)  111   211   221   321   222    322     332
A          8    28   152   736  1180   7868   69772
```

## What six paired reads add

In the majority construction, a coordinate-wise pair-balanced witness must consist solely of tied pairs: all chosen singletons and triples, and all non-tied chosen pairs, have positive total preferred-sign sum. Tied pairs are exactly edge incidence columns, with − at the tail and + at the head; a balancing multiset is a nonnegative integral circulation of the specified total size. In a square-free bank, six paired slots detect exactly a directed triangle (traverse it twice). To see necessity, any cycle implies one of length three or four: a shortest cycle must lack chords; in a cycle of length at least five, the vertices two and three steps after a fixed vertex would both belong to its part, despite being adjacent. Thus the four- and six-slot pairing tests together detect precisely acyclicity. Six-slot *modular moment* solutions need not themselves be pair-balanced. None of these counts bounds the size of positive Pollock indices.

## Novelty and archive inputs

- The global ranking is per part, not across all vertices, and the independent objects in the count are the three monotone matrices only **after** the compatible orders are fixed.
- [Product Ferrers profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-product-ferrers-profile-brackets.md) prompted the full-neighborhood check instead of looking at each projected chain separately.
- [March ranking by disagreeing criteria](https://github.com/eliottcassidy2000/math/commit/05f4506802973029261a8e62a00e7560d6dc4930) suggests comparing local ranks rather than assuming one ranking. [June OCF conflict graph](https://github.com/eliottcassidy2000/math/commit/a6236d9a7d3af31d233d166cf2a429c09f708859) suggests changing the graph before testing forbidden obstructions; here only directed squares, not Kuratowski minors, are relevant. [September bounded Collatz rank](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af) supplies the circulation analogy, but exact length and doubling an odd cycle are extra constraints here. No implication about the Collatz or Gilbreath conjectures follows.
