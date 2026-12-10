# Which merge codes carry the distance as well as the port budget?

The ordered subset-gluing phase transition counts allowed defining relations. Distance is a separate requirement: it asks whether the remaining syndrome labels themselves have smaller dependencies. There is an exact improvement for the ternary merge, and a small obstruction to interpreting the higher-fan-in shifted tracks as matching-distance codes.

## Three marks in a circuit: odd subsets give integral distance four

Let $H$ have distinct odd-weight zero-one columns. Any three columns are independent over $\mathbb F_2$: a single column is nonzero, two are distinct, and three have odd total coordinate sum, so cannot sum to zero. Consequently each set of three admits some odd $3\times3$ minor. A zero-one $3\times3$ matrix has determinant in $\{0,\pm1,\pm2\}$ (expand along a row, or subtract a row when all row weights are at least two). The odd minor is therefore a unit. The same argument for one and two columns is immediate. Thus every three sites are independently visible over **every** field, using exactly the same integer check matrix.

Starting from singleton marks, disjoint merges of an odd number of children keep every label odd. In particular the seminarium's three-child balanced track construction, with four ports per site, gives unit-coefficient **four-sparse distance-four** maps over every field. Its defining rows lie in the kernel of $H$, form a basis by decreasing label size and the singleton marks, and have weight four. There can be no smaller word by the unit-minor condition. In its ordered merging model the leading rate is $(4/3)b\log_3 b+O(b)$ defining rows for $b$ marks. This is a statement about that model; the universal simplex construction has a different, better general redundancy rate.

## Why higher fan-in needs other tracks

For $d\ge4$, the same shift-on-one-block construction does **not** automatically give distance $d+1$. In its first layer take two labels $A,B$ with the same tuple index on the unshifted blocks and different shifted singleton choices $s,t$ in the one varying block. Then their checks satisfy
\[
 \mathbf1_A-\mathbf1_B-\mathbf1_{\{s\}}+\mathbf1_{\{t\}}=0.
\]
The four sites are distinct. This is a genuine integral word in the defining relation code (subtract the two first-layer relations), so the distance is at most four. More generally, two $d$-tuple labels differing on $\ell$ blocks give a word of weight $2+2\ell$ using their differing singleton marks. Thus any matching-distance replacement would have to separate the tuple tracks in at least $\lceil(d-1)/2\rceil$ blocks before addressing larger dependencies.

That distinguishes the critical port exponent from an arithmetic transport certificate. Fan-in three is special here: the first new possible relation is exactly a four-site relation, and odd parity prevents anything smaller over all characteristics.
