# Identical shell counts can hide independently chosen losses of lattice symmetry

**PROVED.** For every positive integer $r$, there are $2^r$ pairwise nonisometric, orthogonally indecomposable integral lattices of dimension $16r^2+1$ with the same ordinary theta series. In this family one can prescribe, independently for every $j=1,\ldots,r$, whether seeing the shell of squared norm $10(2j-1)$ strictly reduces the group of Euclidean symmetries compatible with all shells seen so far.

Allowing integral diagonal metrics lowers the dimension to $16r+1$. A single switch occurs already in dimension 17. Both examples have exactly 2,048 vectors of squared norm 10. In one lattice that shell eliminates 179 of every 180 previously possible symmetries. In the other, every symmetry compatible with the smaller shells survives. A second result below gives a pair of growth laws for the full lattice isometry groups and a reversal in their relative size.

The [pointed lattice shell criterion](../lattice_pointed_shells_liu_golden_boundary_20261201/README.md) recovers the first failure of second-moment isotropy from marked coordinates of a code. The [rank-16 angular comparison](../session29_framed_profiles_20261022/session29-rank16/REPORT.md) supplies the hostile example for radial reconstruction, and the [four-port code calculation](../session97_overnight_arithmetic_carriers_20261029/supersingular/AFFINE_RECONSTRUCTION_AND_ISOSPECTRAL_LATTICES.md) uses the shortest coordinate axes to recover code isometry. The additional data here are the *subspaces generated* by low-weight words and the joint distribution of their weights with a marked parity. These respectively recover the group and allow indecomposable gluing. The normalization throughout is the literal inverse image in $\mathbb Z^n$. The usual binary-code theta substitution is also described in [Elkies's coding theory notes](https://people.math.harvard.edu/~elkies/M256.13/index.html).

## Which information recovers the entire filtration?

For a binary linear code $C\subseteq\mathbb F_2^n$, set $L_C=\{x\in\mathbb Z^n:x\bmod 2\in C\}$. Let $G_s(L)$ be the subgroup of $O(n)$ preserving the finite set of all vectors of $L$ with squared norm at most $s$. Orthogonal maps preserve length, so $G_s$ preserves every earlier shell individually. Write $C_{\le s}$ for the **linear span** of the words in $C$ of Hamming weight at most $s$.

**PROVED.** If every nonzero word has weight greater than four, then for each real $s\ge4$
$$
       G_s(L_C)=(C_2)^n\rtimes\operatorname{Aut}_{\rm coord}(C_{\le s}).
$$
The shortest vectors are precisely the coordinate axes $\pm2e_i$. Their orthogonal stabilizer consists of all signed permutations, and all coordinate sign changes preserve every parity word. A parity word is represented in the norm ball exactly when its weight is at most $s$, by its zero-one representative. A coordinate permutation preserving the ball must therefore preserve the indicated span. Conversely, a permutation preserving the span takes every word of weight at most $s$ in the span to another such word. The span is inside $C$ and contains every such word in $C$, which gives the reverse implication, including all integral representatives.

Thus there are at most $\dim C$ strict drops above squared norm four. A new independent word need not cause any drop. For example, adjoining the all-ones word to the zero code preserves the full permutation group. When the shortest shell also has code representatives, the axis argument needs a separate justification.

## Two pointed length-16 codes

Represent a message $u$ by three bits, numbered as the integers 0 through 7. A column $v$ contributes the bit $u\cdot v$, using the binary dot product. For the two codes use the following multiplicities of all nonzero columns. Both column sets span, so the message map is injective.

| Column $v$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Line | 2 | 2 | 2 | 4 | 2 | 2 | 2 |
| Basis | 3 | 3 | 2 | 3 | 2 | 2 | 1 |

In the line code the weight-eight messages are $1,2,3$, the nonzero elements of a plane. In the basis code they are $1,2,4$, a basis. Each remaining nonzero message has weight ten, as follows by summing the displayed multiplicities with $u\cdot v=1$. For $\lambda(u)=u\cdot3$, the two tables agree even after distinguishing this bit.

| $\lambda$ | Weight 0 | Weight 8 | Weight 10 |
|---|---:|---:|---:|
| 0 | 1 | 1 | 2 |
| 1 | 0 | 2 | 2 |

The marked table matters. Using $u\cdot4$ in both codes instead gives three weight-eight messages with mark zero in the line code, and two in the basis code. Appending that bit would distinguish their theta series already at squared norm eight.

## Prescribing the drops while keeping every shell count

Choose either code for each block $j$, repeat each of its columns $t_j=2j-1$ times, and append **one common coordinate** equal to $\sum_j\lambda(u_j)\bmod2$. These messages give a code $D$ of length $16\sum_j t_j+1=16r^2+1$ and dimension $3r$. Their Hamming weight is
$$
       \sum_j t_j w_j(u_j)+\big(\sum_j\lambda(u_j)\bmod2\big).
$$
Multiplication of the marked weight distributions, adding the bits modulo two, shows that the total weight enumerator is independent of all block choices. With $E(q)=\sum_{a\text{ even}}q^{a^2}$ and $O(q)=\sum_{a\text{ odd}}q^{a^2}$, a parity word of weight $w$ contributes $E(q)^{n-w}O(q)^w$ to $\Theta_{L_D}$. This gives equality of shell sizes at every norm.

For every cutoff $s$, the span $D_{\le s}$ is generated by messages supported on a **single** block and having total weight at most $s$. Indeed a multiblock word has weight at least the sum of its ordinary block weights. Isolating any of its individual blocks adds at most one for the common bit and removes at least eight from the other blocks. The original word is the sum over its isolated blocks, with exactly the right final bit.

At $8t_j$ one minimum message of block $j$ is available, and at $8t_j+1$ all three are. For a basis block these already generate the whole block. For a line block they generate the plane $u\cdot4=0$. At $10t_j$ a weight-ten message with mark zero lies outside the plane (two qualify), so the generated space becomes the whole block. These are the only possible generating thresholds. The values $10t_j$ are pairwise distinct, have 2-adic valuation one, and cannot coincide with any $8t_i$ or $8t_i+1$.

The missing symmetry in a line block has an explicit witness. Exchange just one copy of its column 1 with one copy of its column 5. The two columns agree on the plane because $1\mathbin{\rm xor}5=4$, so the permutation fixes the whole previous subspace pointwise. After the new message is admitted, it distinguishes these two columns. The exchange now produces unequal entries at two copies of column 1, an impossibility in the code. All other blocks and the common bit are untouched. For a basis block the subspace is unchanged at this threshold, so the full group stays the same. An isometry would conjugate the whole filtration at identical radii. Thus the $2^r$ choices are pairwise nonisometric.

**Indecomposability.** In an orthogonal direct sum decomposition of $L_D$, each shortest vector is in a single summand, since two nonzero orthogonal components would each have norm at least the minimum. The axes span the real space, so such a decomposition would partition the coordinate positions, and restriction of each parity word to either part would be a codeword. A nonzero single-block word admits no decomposition into two disjoint nonzero codewords. Both pieces would have to use that same block (there is no word supported only at the common coordinate), and two such disjoint words have ordinary weight at least $16t_j$, greater than the maximum $10t_j$ there. The same bound makes any two nonzero single-block supports in the same block intersect. Together they use every position of that block. Some include the common bit, so every block and the common bit must belong to the same summand.

## A linear dimension bound with an integral diagonal metric

**PROVED.** For each $r\ge1$ the same $2^r$ independent patterns occur among integral, orthogonally indecomposable lattices with equal theta series in dimension **$16r+1$**. This time use one unreplicated copy of each block and measure the norm of its coordinates with coefficient $a_j=16r+j$. Give the common bit's coordinate coefficient $a_0=16r$. Thus the squared norm on the ambient integer lattice is $\sum_{j=1}^r a_j\|x_j\|^2+a_0x_0^2$. The $r$ specified shells have squared norms $10a_j$.

The theta proof holds with the block-$j$ variable $q$ replaced by $q^{a_j}$ and the common-coordinate variable replaced by $q^{a_0}$. More explicitly, for each joint list of ordinary block word weights and marked bits, the number of choices is independent of the line/basis decisions. The even and odd series can therefore be substituted separately in each block. This also shows equality when the individual block lengths and the exact shared coordinate are recorded.

All axis vectors $\pm2e_i$ have squared norm strictly less than $8a_0$. These are the only nonzero vectors below that threshold. A nonzero parity word uses at least eight block coordinates, and an even vector away from the indicated axes costs at least $8a_0$. Consequently every symmetry at a cutoff $s\ge8a_0$ is a signed coordinate permutation preserving coefficient classes. Within those classes the filtration formula holds with weighted Hamming cost $\sum a_i c_i$ for a zero-one vector $c$. In any orthogonal decomposition, splitting one of the indicated axes into two nonzero orthogonal components would cost at least twice the minimum squared norm, namely $8a_0$. This permits the same coordinate-partition proof of indecomposability.

Isolating one block from a multiblock word can add at most $a_0$ at the common coordinate and removes at least $8a_0$ elsewhere. The only possible span increases in block $j$ are therefore at $8a_j$, $8a_j+a_0$, and in the line case $10a_j$. All the first two thresholds precede every $10a_i$, since $8(17r)+16r<10(16r+1)$. The third thresholds are distinct. The explicit transposition within a line block preserves its metric coefficient and still witnesses the strict drop. This proves the stated dimension bound. The binary-code filtration imposes the lower bound $r\le\dim D\le n$ for a member realizing all $r$ drops in this range, so the linear order of dimension suffices.

## How the full group orders grow under repetition

For a single block with arbitrary repetition $t\ge2$ and the same appended bit, write $A_t,B_t$ for the line and basis lattices, both of dimension $16t+1$. Their full origin-fixing symmetry groups have order ratio
$$
 R_t=\frac{|\operatorname{Aut}(A_t)|}{|\operatorname{Aut}(B_t)|}
     =\frac{2(4t)!((2t)!)^3}{((3t)!)^3t!}.
$$
To see this, regard the appended coordinate as an extra copy of column 3. Within each repeated column class all permutations are free. On classes the permitted actions are exactly the invertible linear maps of the column space preserving multiplicities. Indeed, permuting the columns of a full-rank generator matrix preserves its row space precisely when the resulting matrix can be obtained by changing the row basis. The line multiplicities distinguish columns 4 and 3. The four invertible maps fixing both are allowed. In the basis code the three weight-one column vectors are picked out by multiplicity $3t$, and column 3 is distinguished by multiplicity $2t+1$. Two basis permutations fix it. Dividing the two products of factorials and canceling the independent signs proves the formula.

The ratio drops from $R_4=10192/9801>1$ to $R_5=124032/143143<1$. Furthermore
$$
       \lim_{t\to\infty} R_t^{1/t}
       =\frac{4^4\,2^6}{3^9}=\frac{16384}{19683}<1.
$$
Indeed $R_{t+1}/R_t$ tends to this value by the factorial formula, and taking geometric means gives the limit. Equal theta series can therefore coexist with an exponentially large full-group ratio even among indecomposable lattices. In the opposite direction, fixing one lattice and increasing the observation radius can only shrink the group.

**FINITE-EXACT.** Run `python3 -B 05-knowledge/results/symmetry_growth_fibers_20261201/geometry_replay.py` from the repository root. The program enumerates every lattice vector through squared norm ten in both dimension-17 examples, obtains their coordinate-group orders from all invertible basis changes, tests the incorrect marking, and enumerates every codeword for every line/basis choice through four blocks with both metrics. The dimension-17 coordinate groups have orders $3{,}317{,}760\to18{,}432$ and $10{,}368\to10{,}368$ at the optional shell. Both full groups also carry $2^{17}$ sign changes. The general construction and its growth limit use the proofs above.

**OPEN in this packet.** For the standard Euclidean inverse image of a binary code in $\mathbb Z^n$, can $r$ independently prescribed shell-group drops with an equal theta series already be realized in $O(r)$ dimensions? Repeating columns gives $16r^2+1$ in that specific model. Varying the integral metric solves the broader integral-lattice problem in linear dimension. The optimal dimension and the smallest constant in the latter model also remain undetermined here.
