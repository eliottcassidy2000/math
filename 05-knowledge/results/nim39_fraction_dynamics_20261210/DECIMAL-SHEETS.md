# The last digit, the deck bit and the unique collision at 0321

**PROVED for marked words.** Label the choices in the [twelve-orbit splitting test](../../../research/eight-plane-ferrers-node-count-parity-and-line-bank-index.md) by
$$
                       1,\quad 3,\quad 19,\quad 37 .
$$
They are the identity and the three primes of the [61-factor signed Collatz calculation](DECIMAL-61.md). Multiply the chosen labels. The last digit recovers any one missing choice when all other choices are fixed. Two decimal places recover both **relative** sheet bits. Three recover all three **absolute** bits on the canonical lift. Four determine the entire histogram except for one pair. Five determine it without exceptions.

These are arithmetic labels on the geometric placements. They do not change the norm or turn a product into a count of curves on the pinned surface. We use $b_i=1$ for a negative endpoint on the canonical lift, so $T^+\cdot C_i^+=1-b_i$. Interchanging lifts complements all three bits. Only the first twelve slots have the inherited geometric realization.

## Why these numbers

Number the nonidentity moves $1,2,3$ in that order. For a decimal unit $u$ take three additive bits $X,V,Z$ by
$$
 (-1)^{X}=(u/5),\qquad (-1)^V=(-1)^{(u-1)/2},\qquad
 (-1)^Z=(-1)^{(u^2-1)/8}.
$$
The first sign is positive at $\pm1\bmod5$. All three multiply by the residue tables. Set $Y=X+V$ in $\mathbf F_2$. The table also gives the decimal exponent $d$ with $u=3^d\bmod10$.

| Placement | Label | Last digit | $d=x+2y$ | $X$ | $Y$ | $Z$ |
|---|---:|---:|---:|---:|---:|---:|
| unchanged | 1 | 1 | 0 | 0 | 0 | 0 |
| first | 3 | 3 | 1 | 1 | 0 | 1 |
| second | 19 | 9 | 2 | 0 | 1 | 1 |
| third | 37 | 7 | 3 | 1 | 1 | 1 |

Write $(a,b,c)$ for the three move counts, $(b_1,b_2,b_3)=(a,b,c)\bmod2$, and $P=3^a19^b37^c$. Then
$$
 X=b_1+b_3,\quad Y=b_2+b_3,\quad Z=b_1+b_2+b_3,\qquad
 b_3=X+Y+Z .
$$
The read $(X,Y)$ has kernel $\langle111\rangle$. Thus $Z$ is precisely the extra bit. The [older mod-20 cofactor calculation](../prime_ending_divisor_transport_20261209/README.md) kept the second character absent from the final digit. Here the next character supplies the deck choice. Each specified combination of ending, $V$ and $Z$ fixes a residue modulo 40 by CRT. The chosen labels are the **least positive representatives**. Using the bare digits as factors would equate $1\cdot9$ with $3\cdot3$ even as integers.

For a decimal suffix of the lifted product the two- and three-place bounds are sharp. $19$ and $3^2$ share the ending 9 but have different relative bits. $3$ and $19\cdot37=703$ agree modulo 100 and have complementary absolute bits. Pad with unchanged slots. Among moduli divisible by 10 the least that work are 20 and 40 respectively. The only further smaller multiple to rule out for the absolute read is 30, where $3\cdot19\cdot37=2109$ and $3^2=9$ agree.

The squarefree divisor $3^{b_1}19^{b_2}37^{b_3}$ of 2109 represents the absolute address. The deck operation becomes $d\mapsto2109/d$, including $1\leftrightarrow2109$. Its seven nonidentity values are exactly the seven nonzero order labels in the [reduced table of modulus 6327](DECIMAL-61.md). The operation on this divisor set is square-class multiplication, with squares discarded. Neither the numbers of doubling cycles in the seven strata nor multiplicities of the marked words are preserved by this identification.

## Two distinct quadratic carries

Take the two-bit letters $(x_i,y_i)$ from the table. Write $R=(X,Y)=\bigoplus_i(x_i,y_i)$ and $L=\sum_i x_i$ as an integer. The product ending is
$$
        P\equiv 3^{X+2(Y+C)}\pmod {10},\qquad
        C=\binom L2\bmod2=\sum_{i<j}x_ix_j\bmod2,                 \tag{1}
$$
where the high bit is taken modulo two. Indeed $L\bmod4=X+2C$. For the deck correction,
$$
       D=\sum_{i<j}(x_i y_j+x_j y_i)=XY+b_3,\qquad
       Z=X+Y+XY+D\quad(\bmod 2).                                 \tag{2}
$$
Here $D$ counts unordered pairs of **different nonzero** placements modulo two. It vanishes on two identical first moves, although $C=1$ there. A first and a second move instead give $D=1,C=0$. These are minimal witnesses. The two-letter interaction in (2) is alternating, while that in (1) has nonzero diagonal. A relabelling of individual letters cannot turn the cyclic law of the four decimal units into Klein addition, since one group has order-four elements.

There is an actual [half-glue intersection](../../../research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) for (1). Reindex its ports from one. For $q_i=\lfloor k_i/2\rfloor$ with $k=(a,b,c)$,
$$
 C=q_1+q_3+b_1 b_3
   =T^+\cdot U_{13}-1+b_1 b_3\pmod2 .
$$
This follows from $L=a+c$. The endpoint bits plus this one intersection parity recover the ending. The endpoint bits alone miss $1,1$ versus $3,3$. Conversely the final digit by itself always recovers a single missing placement by dividing by the other endings modulo ten. This local inverse survives even when the endpoint chart and the ending disagree on a complete word.

## The same distribution with an explicit inverse at every prefix

**PROVED for any family of allowed supports with three free colors per occupied site.** In the order of the marks swap the first and third colors at every **even-numbered occurrence among those two colors combined**. The second color and all unchanged marks stay fixed. Equivalently at step $j$ replace
$$
              y_j\ \longmapsto\ y_j+x_j\sum_{i<j}x_i\pmod2 .
$$
This is an involution, since no $x$ changes. At every prefix, reading the **relative sheets** on the transformed word gives exactly the two bits of the **decimal exponent** on the original word. It preserves the support and move parity. It has just one bit of memory, and no fixed letter map can do this because a single-letter word forces the map to be the identity. For a legal pinning first remove the pinned moves and the forced zeroes, and apply the rule to the free sites, translating the two outputs by their respective pinned contributions. Do not swap already fixed colors.

Thus the [graph-guard counts](../../../research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md), including the [Petersen pin test](../../../research/petersen-guard-one-shot-and-hereditary-ferrers-balance.md), apply unchanged to decimal endings after translating the target. The bijection holds for each prescribed support. The last free digit can still be forced to zero by a neighbor. A global bijection between two distributions does not certify four legal continuations at every prefix.

### Why the two balanced readings cannot be jointly flat

Use uniform color words on a support family containing the empty set. Write $I(t)=\sum_S t^{|S|}$ for its enumerator. For each $t\bmod4$ let
$$
 B_t=\frac{I(3)+(-1)^t I(-1)+2\Re(i^{-t}I(1+2i))}{4}.
$$
This counts $L\equiv t\bmod4$ by the fourth-root filter on $I(1+2z)$, since one color has low bit zero and two have low bit one. The joint count at bits $X,Y,C$ is
$$
 \frac12\left(B_{X+2C}+\mathbf1_{X=C=0}(-1)^Y I(-1)\right).       \tag{3}
$$
For $L>0$ toggle the high bit of the first low-one letter. For $L=0$ there is only one coloring per support and the high-bit imbalance is $I(-1)$. This proves (3).

In particular even if $I(-1)=0$, making both marginal reports exactly uniform, the **eight compatible pairs** of reports cannot be uniformly distributed. Otherwise $I(1+2i)=0$. But $I(0)=1$, so $I(1+2i)$ is one modulo the Gaussian integer $1+2i$ of norm five. More generally an empty-support multiplicity prime to five gives the same obstruction. This is a test of joint information that either marginal misses.

With twelve unrestricted slots, $I(t)=(1+t)^{12}$ and $I(1+2i)=(2+2i)^{12}=-2^{18}$. For either $Y$, the counts at $(X,C)=(0,0),(0,1),(1,0),(1,1)$ are respectively
$$
       2^{21}-2^{16},\quad 2^{21}+2^{16},\quad 2^{21},\quad 2^{21}.
$$
The absolute bias in the question has size $2^{11}$ instead. Indeed at fixed $x$-word with both zeroes and ones, $Y=\sum y_i$ and $b_3=\sum x_i y_i$ are independent binary linear forms. The two constant $x$-words leave $b_3=0,Y$ respectively. At even length twelve they have the same $X=0$. The biases add for $Y=0$ and cancel for $Y=1$. This locates the entire absolute deviation in just two low-bit words. The joint decimal deviation comes from a different operation.

## Exactly one four-place collision, by hand

There are $\binom{15}3=455$ histograms. Two with equal products modulo $10^4$ have equal absolute bits, so their count difference is $2(u,v,w)$. The sums of its positive and negative parts after dividing by two are each at most six. Modulo 16 each prime square is 9, hence $u+v+w$ is even. Modulo 625,
$$
       19^2=9^{74},\qquad 37^2=9^{-53},\qquad
       \operatorname{ord}_{625}(9)=250.
$$
The two powers follow by squaring. For the order, $9=-1\bmod5$ and $9^2-1=80$ has valuation one at five. Raising a unit $1+5^h u$ with $5\nmid u$ to the fifth power increases $h\ge1$ by exactly one, by the binomial expansion. Therefore
$$
             u+74v-53w\equiv u+2v-53(v+w)\equiv0\bmod250.
$$
The first expression forces $u+w$ even, so $v$ is even. Here $74-(-51)=125$, which explains the second congruence once $v$ is even. The budgets give $|u+2v|\le12$ and $|v+w|\le6$. The nearest distances of $53j$ from $250\mathbb Z$ for $j=1,\ldots,6$ are $53,106,91,38,15,68$. Thus $v+w=0$ and $u=-2v$. The only nonzero option up to exchange is $(4,-2,2)$, using the entire positive budget.

The unique pair in order (unchanged, first, second, third) is therefore
$$
 (8,0,4,0)\longleftrightarrow(0,8,0,4),\qquad
 19^4=130321,\quad 3^8 37^4=12296370321 .
$$
Both end **0321**, and their fifth digits differ. The bound is sharp already at length twelve, with no four-place collision on shorter words. Both families have 495 marked words. They are interchanged by replacing every unchanged slot by the first move and every second move by the third. The low bit of **any one named slot** separates them. The three half-glue readings have identical parities here, yet the integer readings $q_1+q_2$ are 2 and 4. No position-independent commutative product recovers the marked order of a general histogram.

See [eight places for the ordered word](DECIMAL-ORDER.md), [tournament realizations](DECIMAL-JOINS.md) and the [two intersection digits and one comparison](../../../research/eight-plane-ferrers-decimal-two-digits.md). Run **python3 -B decimal_sheets.py** for exact enumerations of the histogram and joint laws, including the prefix involution on shorter words.
