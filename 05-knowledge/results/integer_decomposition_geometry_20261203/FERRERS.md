# One diagram space for every natural number

Fix $N$. Take all left-justified arrays of exactly $N$ unit squares, with row lengths weakly decreasing from top to bottom. These are the Ferrers diagrams of area $N$. A decomposition into positive summands gives one diagram by sorting its summands; reading the row lengths is its inverse. As $N$ increases, adding one corner cell gives the usual graded Young lattice. At $N=0$ there is just the empty diagram. Every construction below uses the same units and every admissible representation is included, even when several families select the same diagram.

The [companion construction](README.md) gives each row an internal geometry using the barycentric mesh of a polygon, Platonic solid or simplex. Its ordered strips remember the order of the blocks. Sorting block sizes gives exactly the Ferrers diagram, and applying the mesh convention inside each row recovers the labelled shape type when that family is supplied.

**Inheritance.** The repo's summand graph projects a two-parent operation to incidences at its output. Its strict version loses the equal pair. Its multiplicand graph has the corresponding square diagonal, plus a choice about unit factors. The present construction retains both parents, the family of permitted terms and the row count. The hostile example is $4=2+2=2\times2$, where deleting equal parents loses the common diagram. A second boundary is a dimension count: a three-dimensional solid can already require nine cubes. The live comparisons are the summand pair, factor rectangle, Fibonacci index constraint, figurate rows and their length budget. [THM-2422, operation fibres and diagonals](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md) · [Previous summand and multiplicand inverses](../summand_multiplicand_growth_20261111/README.md)

## Find the family by reading the same array

| Family | Geometric test on a diagram |
|---|---|
| Two summands | Exactly two rows. The strict summand graph omits the shapes whose two rows have equal length. |
| Two factors | A rectangle. Width times height is $N$. Transposition exchanges the two factors. The unit rectangle is allowed, and strict factor pairs omit squares. |
| Binary or ternary Goldbach | Exactly two or three rows respectively, each of prime length. Repeated primes are allowed. |
| Zeckendorf | Distinct Fibonacci row lengths from $1,2,3,5,8,\ldots$, with no two consecutive indices. Exactly one diagram at every area. |
| Ordinary $s$-gonal numbers | Every row length is $P_s(k)=k+(s-2)\binom{k}{2}$ for some $k\ge1$. The parameter $s\ge3$ is fixed within a representation. |
| One of the five Platonic solids | Every row length is $k+(V-2)\binom{k}{2}+A\binom{k}{3}$ for a fixed pair $(V,A)$. In tetrahedron, octahedron, cube, icosahedron, dodecahedron order the pairs are $(4,1),(6,4),(8,6),(12,15),(20,27)$. |
| Ordinary $d$-simplex numbers | Every row length is $\binom{k+d-1}{d}$ for $k\ge1$ and fixed $d\ge1$. Minimize the height of the diagram to find the fewest terms. |

Here “prime”, “polygonal” and the other row tests are properties of the integer length. A row may pass several tests. For a single geometric construction of the figurate lengths, take $k$ labelled vertices of a simplex. Count all its vertices, then a specified number of copies of each edge, triangular face, and so on. Polygonal and Platonic numbers use respectively the first two and first three layers, with the coefficients in the table. For the $d$-simplex family the number of copies of each $(j-1)$-face is $\binom{d-1}{j-1}$, because
$$\sum_{j\ge1}\binom{k}{j}\binom{d-1}{j-1}=\binom{k+d-1}{d}.$$
The identity counts a $d$-subset of $k+d-1$ sites by how many of the first $k$ it contains. These face counts give the row *size*; the Ferrers array then records how many of each such row go into $N$.

The transposed diagram gives a second reading. If $h_j$ is the height of column $j$, then $h_j-h_{j+1}$ is the multiplicity of the part $j$, the sum of the heights is $N$, and $h_1$ is the term count. A rectangle has exactly one positive drop. A Zeckendorf diagram has drops of size one at the chosen Fibonacci indices and no adjacent chosen indices. The usual induction splits the nonadjacent subsets of indices through $i$ according to whether $F_i$ is used, giving each integer from zero through $F_{i+1}-1$ once. [Zeckendorf representation](https://arxiv.org/abs/1008.3204)

**Every family at a fixed integer has a finite description.** Each figurate family contains 1, so a diagram exists for every $N$. Since $P_s(2)=s$, every $s>N$ gives just the column of $N$ ones. Since $S_d(2)=d+1$, every $d\ge N$ gives the same column. Thus one can represent even the infinitely many polygon and simplex parameters exactly by a finite list plus these two tails. The generator implements this with `--all-shapes`. Its unrestricted partitions, its minimum-height witnesses and these stabilization statements all allow repeated positive terms. Zero padding changes the nominal number of slots and leaves the diagram intact.

## The prime qualification

**CITED.** Every odd $N\ge7$ has a three-prime diagram by Helfgott. The assertion that every even $N\ge4$ has a two-prime diagram remains the binary Goldbach conjecture. If “either” allows an even number to use three primes too, its three-prime diagrams consist of a 2 together with a binary diagram for $N-2$. Testing the two arities at a given $N$ is finite. There is an unconditional picture for every $N\ge2$ with at most four prime rows: for even $N\ge10$ prepend 3 to a ternary representation of $N-3$, and check $2$ through $8$ directly. The integers 2 and 3 are single prime rows, 4 is $2+2$, and 5 is $2+3$. The integer 1 has no positive prime decomposition. [Helfgott's theorem](https://arxiv.org/abs/1312.7748) · [Oliveira e Silva, Herzog and Pardi, binary verification](https://doi.org/10.1090/S0025-5718-2013-02787-1)

## A worked fibre at 24

The Zeckendorf diagram has rows $21,3$; the binary prime diagrams are $19,5$, $17,7$ and $13,11$. Pentagonal and icosahedral rows can give the identical rectangle $(12,12)$. Cubes give $(8,8,8)$, octahedral numbers give $(6,6,6,6)$, and tetrahedral numbers give $(20,4)$. The octahedral shape is also the closest-to-square factor rectangle $6\times4$. The dodecahedral optimum is a 20 followed by four ones. The $4$-simplex optimum is $15+5+1+1+1+1$. The unit cell has the same scale in the entire gallery. [Drawn gallery at 24](24.svg)

**PROVED.** Two diagrams of the same area $N$, with row lists $\lambda,\mu$ padded with zeros, are exactly
$$N-\sum_i\min(\lambda_i,\mu_i)$$
single-cell transfers apart when a move removes one corner and adds one elsewhere, preserving a Ferrers diagram. Every move changes the area outside the target by at most one. For an attaining path, first choose a removable corner of $\lambda$ outside the intersection (a maximal cell in the excess), then add a minimal missing cell of $\mu$. All predecessors of that new cell already lie in the intersection or the current diagram; the removed excess cell is outside $\mu$. Repeating these operations attains the bound. At 24 the cube and octahedron optima share 18 cells, hence are six moves apart. Intermediate shapes are allowed to use arbitrary positive row lengths.

## Which geometric scalings preserve an entire family?

Replace each unit cell by a rectangle of width $a$ and height $b$. This sends area $N$ to $abN$, multiplies all row lengths by $a$ and repeats each resulting row $b$ times. Intersection and union commute with this operation, and the transfer distance just proved multiplies by $ab$. Vertical repetition alone therefore preserves any allowed-row alphabet. It can break a distinctness or fixed-term constraint such as Zeckendorf or Goldbach.

**PROVED.** Let $P$ be a real polynomial of positive degree $e$, strictly increasing eventually, with positive leading coefficient, $P(0)=0$ and $P(1)=1$. If a fixed integer $a>1$ sends *every sufficiently large* $P(k)$ at positive integer indices to another $P(j)$ at a positive integer index, then $P(X)=X^e$ and $a$ is an integer $e$-th power. Conversely those choices work at all indices.

For the proof take the positive, eventually unique $j=j(k)$ and put $t=a^{1/e}>1$. The first two polynomial coefficients give $j=tk+c+O(1/k)$ for a constant $c$: choose $c$ to match the $k^{e-1}$ coefficient of $P(tk+c)$ with that of $aP(k)$ and divide the remaining error by the derivative of order $k^{e-1}$. The linear case is exact. Thus the integers $j(k+1)-j(k)$ converge to $t$, so $t$ is an integer and eventually $j(k)=tk+b$ with an integer $b$. Infinitely many equalities imply $P(tX+b)=aP(X)$ as a polynomial identity. Translate to the fixed point of $X\mapsto tX+b$. In the translated polynomial the coefficient of degree $i$ can survive only if $t^i=a=t^e$. Thus $P$ is a scalar times a translated pure power. Its prescribed zero and normalization give $P(X)=X^e$.

Among ordinary polygonal and Platonic row alphabets, only squares and cubes respectively allow a nontrivial fixed horizontal dilation. Their common dilations are precisely the sixth powers, starting at 64. Among the simplex alphabets only the one-dimensional alphabet allows one. This theorem concerns a single dilation working on the whole alphabet; the many coincidences at individual integer areas remain visible in the diagram.

## Testing dimension plus two and the original parent graphs

**PROVED.** Ordinary $s$-gonal numbers have exact universal term budget $s$: the upper bound is the polygonal number theorem, and $2s-1$ needs $s$ terms since the next coin after $1,s$ is $3s-3$. In dimension three, 17 requires seven octahedral terms and 23 requires nine cubes. The simplex rule $d+2$ fails first at 29 for $d=4$, at 38 for $d=5$, and at $4d+3$ for every $d\ge6$. The obstruction grows faster than any fixed linear multiple along suitable dimensions. When $1,\ldots,m$ divide $d$, the initial successive simplex sizes have integral ratios $1+d/j$ and shortest decompositions are mixed-radix digits. For example dimension 12, area 1,819 needs 25 rows. The dimension-three five-tetrahedral conjecture remains open. [Nathanson's polygonal theorem](https://www.theoryofnumbers.com/melnathanson/pdfs/nath1987-55.pdf) · [Mixed-radix proof and all five Platonic budgets](BUDGETS.md)

The two-parent descriptions also extend beyond a picture. At fixed $N$, summand partners exchange by $x\mapsto N-x$ and factor partners by $x\mapsto N/x$. The resulting strict integer component graph consists of paths on at most four vertices. A second test asks whether every longer decomposition of a multiple of $N$ can be assembled from its two-part decompositions. This holds at every level for eligible Fibonacci pairs but already fails at $N=16$ for eligible Goldbach pairs. The atom set and the term count are kept fixed in that comparison. [Two operation mirrors](OPERATIONS.md) · [Pair-gluing criterion and multiplicative classification](GLUING.md)

## Use the generator

Run the following from this directory. With no shape flags, the output includes the five solids, Fibonacci row, both prime arities, factor pairs, pentagonal numbers and the dimension-four simplex. The shortest-path recurrence $L(0)=0$, $L(n)=1+\min_{a\le n} L(n-a)$ gives exact minimum-height figurate witnesses; it takes the largest available part on a tie. The prime solvers search all possibilities until they have a witness or the prescribed arity is exhausted. The cost of exhaustive computation and the size of the diagrams grow with the input.

~~~sh
python3 -B atlas.py 24 --svg 24.svg
python3 -B atlas.py 29 --dimension 4 --sides 7
python3 -B atlas.py 17 --all-shapes
python3 -B atlas.py 24 --list two-primes
python3 -B atlas.py 1729 --list cube --terms 2
python3 -B atlas.py 29 --list simplex --dimension 4
python3 -B check_atlas.py
python3 -B budgets_check.py
python3 -B operations_check.py
python3 -B gluing_check.py
~~~

The in-chat comparison covers 0 through 256. The integer generator accepts an arbitrary nonnegative target and has no preset maximum. The two-operand picture uses positive factors; zero has no positive-factor rectangle. [Generator](atlas.py) · [Comparison template](explorer.fragment.html)
