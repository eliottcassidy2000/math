# The raw Rule 30 zero basins form a canonical dyadic tree

This is a consequence of the [two-seam inverse-period theorem](euclid_rule30_raw_ring_dyadic_inverse_basin_20261211.md) for binary Rule 30 on periodic rings. It does not describe the single-seed center column.

Let B_k be the rooted tree of first-hit zero predecessors on the ring of width m_k=3·2^k, with the zero self-loop excluded. Embed B_k into B_(k+1) by repeating every word twice. Then:

1. Every leaf of B_k has least period m_k.
2. The only new children of old vertices are two children at **each old leaf**. They have least period 2m_k and are shifts of one another by m_k. All further descendants of those children at this stage also have full period 2m_k.
3. Thus for every k the tower contains a genuinely full-period word, and every backward ray from a mixed vertex has unbounded least period. The earliest full-period word at width 2m_k has depth one more than the shallowest leaf at width m_k. The latest full-period word at width 2m_k is at least one step deeper than the deepest leaf at width m_k.

Indeed a leaf cannot have any fixed seam at its least period, or that predecessor would also fit on the given ring. Its return must therefore have a 2-cycle. If its least period were less than m_k, then it would already have its doubled preimages in the current ring. The two cyclic seam states start the two outputs, and moving by m_k interchanges them. Nonleaves at full period have a fixed seam and hence cannot also have a two-cycle. Lower-period vertices already had every allowed preimage in the old ring. Repetition is an induced embedding of these rooted trees, since forward evolution commutes with repeating. The homogeneous exceptions (zero and one) already have all their preimages by width three. This proves the entire gluing description.

## Infinite phases

The direct-limit tree has no terminal mixed vertex and no infinite path contained in any one width, since every fixed-width tree is finite. Each infinite backward history of binary words therefore sees every dyadic level eventually. Quotient each level of any such history by cyclic spatial rotation. The set of labeled histories lifting a *fixed* compatible sequence of these cyclic word classes is a torsor for
```
lim_k Z/(3·2^k)Z = (Z/3Z) × Z_2 .
```
In detail, select an initial lifted history by rotating each successive row so its forward image agrees with the previous row. At a row of minimal period m, any other representative differs by a unique translation mod m. Adjacent translations agree mod the earlier period because translation commutes with the update. Conversely any such compatible sequence of translations gives a labeled history of the same cyclic classes. The periods are unbounded, yielding the stated inverse limit. Thus the two siblings made by each period doubling give the next binary **phase bit**, not two genuinely different cyclic word classes at that seam.

Equivalently these histories can be viewed on the compact spatial group (Z/3Z)×Z₂: every individual row is a continuous binary function factoring through some finite quotient. This is a periodic inverse-history model, and no spatial period or phase law for the actual single-seed orbit is inferred.

## Exact leaf census

```
width    leaves   youngest leaf   count at youngest   oldest leaf
    3        3               3                   3             3
    6       12               9                   6            10
   12       24              17                  24            17
   24       72              65                  24           147
   48     1680            2128                  48         40141
```

The 48 youngest leaves at depth 2,128 explain the first 96 primitive width-96 words at depth 2,129. At the opposite end, there is also a primitive width-96 word first reaching zero at **40,142**. A direct forward check gives this time for
```
010000100111001100100100111111111110011110011001001101001000010001001001000000000000100000100010
```
and its half-rotation sibling, both lifting the deepest verified width-48 word.

The width-48 basin's ten million vertices are mostly on stretches where there is only one predecessor. In width m_k there is one nonbinary branch vertex (all-one, with three children), all-zero has one child in the first-hit tree, and every other branch has two children. Hence a basin with L leaves has exactly L−3 binary branches. At width 48 there are 1,677 binary branches and at most 3,358 maximal pieces obtained by cutting all edges leaving the branching vertices. Some such piece contains at least 2,995 vertices. The leaf count is obtained from the same exact backward enumeration by counting targets with no preimage on the current ring.
