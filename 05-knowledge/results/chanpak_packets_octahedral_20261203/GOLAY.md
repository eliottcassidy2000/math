# Seven pairs of dodecads and 21 flag octads generate a Golay code

**FINITE-EXACT classification.** Fix $G=\mathrm{GL}(3,2)$ acting by conjugation on one of its two 24-element conjugacy classes of order-seven elements. On this **fixed labelled set** there are exactly six $G$-invariant extended binary Golay codes. There are three choices for a family of 21 octads (weight-eight words), and independently two choices for seven complementary pairs of dodecads (weight-twelve words). Each of the six combinations generates a code. The abstract Golay code is unique up to coordinate permutation. [Reproducible classification](golay_flags.py) · [Pless and Sloane, self-dual codes of length 24](https://neilsloane.com/doc/Me40.pdf)

## Where the 24 rotations act

The nonzero vectors of $\mathbb F_2^3$ are the seven Fano points. For an order-seven element $u$, the cyclic module identifies $\mathbb F_2^3$ with $\mathbb F_8$, and $u$ acts as multiplication by a primitive element. Its centralizer in $G$ is the multiplicative group of order seven. The class of $u$ therefore has $168/7=24$ coordinates. A Fano point stabilizer has order 24 and is $S_4$ by its affine action on the four linear forms taking value one at the point. It acts freely on the coordinates, since every coordinate stabilizer has order seven. Its action is therefore regular. Identifying $S_4$ with the cube rotations on its four body diagonals realizes **all 24 rotations as coordinate permutations** of each of the six codes and hence as orthogonal transformations of its Leech lattice. This is independent of the repo's earlier 24-state rotation quotient in Brady's quaternion walk. [Quaternion rotation model](../pollock_quaternion_rotation_cutoff_20261203/README.md) · [Earlier Golay-coordinate clock](../pisano_quaternion_three_geometries_20261202/README.md)

## Six candidates for the fixed octads

On the 24 coordinates $u$ has three fixed points and three cycles of length seven. Its fixed points are $u,u^2,u^4$. A fixed octad must consist of a fixed point together with a cycle of length seven. Two different fixed octads cannot use the same fixed point or the same cycle: their intersection would have odd size, impossible in a self-dual binary code. There are 759 octads in a Golay code. Since $759\equiv3\bmod7$, exactly three must be fixed, forming a perfect matching between the three points and three cycles.

The checker takes each of the six matchings and spans its entire $G$-orbit over $\mathbb F_2$. Three matchings give dimension 17, exceeding the dimension of a Golay code. The other three give dimension nine. For each such code $D$, its orthogonal quotient $D^\perp/D$ has dimension six. Any desired extension corresponds to a three-dimensional subspace of this quotient; every nonzero coset used must have minimum weight at least eight and consist of words of weight divisible by four. These conditions also suffice: they give a doubly-even dimension-12 code, necessarily self-dual. Enumerating every eligible three-dimensional subspace gives exactly two extensions of each $D$. The checker verifies their invariance and their complete weight enumerators. The matching distinguishes the three rows, so no labelled code was counted twice.

## Reading the seven points and 21 flags

Inside every code the unique $G$-orbit of 21 octads spans $D$ of dimension nine. Each such octad stabilizer fixes a unique Fano point and a unique line through it. Sending the octad to that incident pair gives an equivariant bijection with the 21 flags. The unique orbit of fourteen dodecads is closed under complement. Its seven unordered pairs span a four-dimensional binary code when both halves are included. This code meets $D$ only on zero and the all-ones word. Hence their joint span has dimension $9+4-1=12$ and gives all 4,096 words.

The same three octad families and the same two dodecad families recur across the six completions, with every combination occurring exactly once. The coordinate map $x\mapsto x^2$ commutes with conjugation and cyclically permutes the three octad choices while fixing both dodecad families. Transposing the matrices normalizes the action and exchanges the two dodecad families. This explains how the six marked codes can be permuted. All orbit identifications here are tested on the full group.

There is a way to recover **incidence from intersections of 12-sets**. The stabilizers in one dodecad family identify its complementary pairs with the seven Fano points. In the other family the pairs identify with the seven Fano lines. Write $\{D_p,D_p^c\}$ and $\{E_L,E_L^c\}$ for the respective pairs. Taking either representative in each pair gives
$$p\in L \quad\Longleftrightarrow\quad |D_p\cap E_L|=6.$$
At a nonincidence the two possible intersection sizes are three and nine. The checker verifies all 49 tests with the point and line names obtained independently from their stabilizers. Within one of the six codes **every** distinguished flag octad meets **every** distinguished dodecad in exactly four coordinates. The mark identifying the other dodecad family makes the balanced-intersection test possible. No single self-dual binary code can contain both entire families, since some such intersections are odd.

Consequently the seven octahedral summands $x_p$ can be attached to the seven point-type dodecad pairs. Summing those with balanced intersection with a line-type pair reads precisely the Fano line sum $\sum_{p\in L}x_p$. This transports the actual seven-slot reconstruction theorem, including its five-reading counterexample at 555, to a common 24-coordinate system. The group permutes the places of the summands and preserves their numerical sum. [Octahedral reconstruction and exact census](OCTAHEDRAL.md)

## The intersections are different Leech sublattices

Construct all six Leech lattices in the **same** coordinate frame and with the same sign convention. In standard integer coordinates rescaled by $1/\sqrt8$, a vector has common coordinate parity $m\in\{0,1\}$, residue support $b_i=(x_i-m)/2\bmod2$ in its Golay code, and $\sum x_i\equiv4m\bmod8$. For codes $C,C'$ with intersection $I$, the homomorphism $x\mapsto b+I$ from $\Lambda_C$ onto $C/I$ has kernel $\Lambda_C\cap\Lambda_{C'}$. The carry when two odd vectors are added is the all-ones word, which lies in $I$. Every word $b\in C$ has an even lift $x=2b$, since its weight is divisible by four. This proves the stated index in either lattice. [Standard Golay construction of the Leech lattice](https://doi.org/10.1016/j.jaca.2024.100012)

| What two marked codes share | $\dim I$ | Index of the common lattice | Shared vectors of squared norm four |
|---|---:|---:|---:|
| Both families (identical codes) | 12 | 1 | 196,560 |
| The same 21 flag octads only | 9 | 8 | 24,528 |
| The same seven dodecad pairs only | 4 | 256 | 1,488 |
| Different choices on both sides | 1 | 2,048 | 1,152 |

For the last column, the common minimum vectors comprise 1,104 vectors of shape $(4^2,0^{22})$ with signs, 128 for each common weight-eight support, and 24 for each common codeword used as the sign change in shape $(3,1^{23})$. The four intersections contain respectively 759, 87, zero and zero octads. Thus the two ways of keeping only one family give different sublattices even though they came from the same group acting on the same coordinates. [Three types of minimum vectors](https://arxiv.org/pdf/2102.08163#page=2)

Run **python3 -B golay_flags.py** in this directory. The input consists of the invertible binary $3\times3$ matrices, with no stored Mathieu or Conway permutation generators. The finite calculation classifies this conjugation action. It leaves the separate tournament path-spectrum and Moore existence questions open.
