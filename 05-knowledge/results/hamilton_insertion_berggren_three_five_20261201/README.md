# One fixed slot, two split pairs: tournament insertion and Pythagorean digits

**PROVED and FINITE-EXACT**, December 1, 2026. A marked 3-by-5 chart with exact descent counts and a positive Berggren compiler. This does not identify tournament classes with triples or solve a Hamiltonian-path spectrum conjecture.

## 1. Independent arrows, coupled answers

With labels fixed, the $\binom n2$ arrow bits really are independent. What is not coordinatewise independent is the property of being a path, and what is not coordinatewise is the action of vertex relabelling: a permutation moves all pairs at once, with an orientation reversal wherever it reverses their reference order.

There is a short identity exhibiting the coupling. Given a directed path $v_1\to\cdots\to v_n$ and a fresh vertex $x$, set $b_i=1$ for $v_i\to x$, and put $b_0=1$, $b_{n+1}=0$. Each one of the $n+1$ gaps is legal for insertion exactly when its two bits are $10$. If $D$ is the number of such descents and $U$ the number of rises, then
$$
D-U=\sum_{i=0}^n(b_i-b_{i+1})=1.
$$
There cannot be zero legal gaps, regardless of which independent bits were chosen. Inductively every tournament has a Hamiltonian path. This describes a dependency among the **answers at the gaps**, not among the input arrows. The [Rédei–Berge parity theorem](https://arxiv.org/abs/2307.05569) is stronger: the total ordinary Hamiltonian path count is odd. The parity statement is not obtained by assuming every full path can be formed by inserting into a path after deleting a particular vertex.

There is an exact inverse count behind the indicator. For an ordered nonempty set of desired gaps $g_1<\cdots<g_k$ the number of words with **exactly** that legal set is
$$
\prod_{j=1}^{k-1}(g_{j+1}-g_j-1).
$$
No consecutive gaps can both be descents. If none are consecutive, between each two descents select the unique intervening rise; it has the displayed number of choices. Outside the outer descents and between transitions the bits are forced. This works in all orders, not just on the symmetric face.

For a group interpretation, the fixed-path face in the orientation cube meets every vertex-relabeling orbit. Within the orbit of an unlabelled tournament its size is $H(T)/|\operatorname{Aut}(T)|$: each Hamiltonian word gives one relabelled board, and two words give the same board exactly when their difference is an automorphism. This explains why the marked path can be a useful coordinate choice without being a representative uniquely defined by the unlabelled structure.

## 2. The five slots really refine three classes

Reverse the marked path and take the converse. This sends the bit word to its reverse complement and gap $g$ to $n-g$. In a four-vertex path there are five slots $0,\ldots,4$: center $\{2\}$, inner pair $\{1,3\}$, outer pair $\{0,4\}$. Forgetting sign gives three classes; restoring it leaves the center alone and splits the two pairs.

For a concrete symmetric tournament use a transitive spine, with the apex fixed by this reverse-converse operation. The four permitted apex words and their **actual legal insertion sets** are:

| Apex bits | Legal slots |
|---|---|
| 0011 | 0,4 |
| 0101 | 0,2,4 |
| 1010 | 1,3 |
| 1100 | 2 |

Thus each one of the three folded classes occurs as the complete set of legal slots of an extension, and there is one mixed row. The five slots are not five independent Boolean choices. In the [earlier fixed-center recursion](../fixed_center_fractal_hyperelliptic_20261130/README.md), a center is marked while two flanks double. For gap positions the same marked count is obtained by keeping zero and sending each signed distance $\pm j$ to $\pm(2j-1),\pm2j$; it is a recursion of possible **positions**, not one that promises every resulting position will be legal in the same tournament.

## 3. Primitive triples give the same quotient on actual digits

In the [repository Berggren convention](../../../01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md), take $0<m<n$, opposite parity and coprime. Put
$$
(a,b,c)=(n^2-m^2,2mn,n^2+m^2),\qquad x=n/m.
$$
The last expression is used as a finite residue at primes not dividing $m$. The three forward parameter branches are
$$
L(m,n)=(n,2n-m),\quad M(m,n)=(n,2n+m),\quad R(m,n)=(m,2m+n).
$$
These preserve the primitive opposite-parity condition and the positive chamber. [Primary Berggren-tree treatment](https://arxiv.org/abs/2304.05230). Keep the projective infinity value when a denominator vanishes; the affine chart itself only describes the triples with $m$ prime to 15.

The affine $3\times5$ state chart consists of $(x\bmod3,x\bmod5)$. In each row the five columns are $-2,-1,0,+1,+2$ and map to tournament gap $g=2+x$ using these signed representatives. Modulo 5, these columns fold as follows:

| Signed columns | Unique divisible component mod 5 | Gap class |
|---|---|---|
| 0 | even leg $b$ | center |
| $\pm1$ | odd leg $a$ | inner pair |
| $\pm2$ | hypotenuse $c$ | outer pair |

This follows by squaring the ratio: $0,1,-1$ are the three possible squares mod 5. The separate ternary row is an arithmetic address; it is not an invariant of the unmarked tournament. The four symmetric words in section 2 now give a literal slot drawing for each held row, with the corresponding tags. This uses the [same 3-by-5 dimensions as the earlier torsion grid](../moore_nested_torsion_list_codec_20261201/README.md), but not the same labels or graph operation.

**One physical forward word realizes the sign reflection on all rows.** Apply $LLRRRL$ in written chronological order. Its matrix on $(m,n)$ modulo 15 is $\operatorname{diag}(7,13)$, giving slope multiplier $13/7=4\bmod15$. The row stays fixed and the sign in the column reverses. That is an involution on the residue chart, not on the growing integral tree; even a fixed column generally advances to a different triangle. Exhaustive positive-word search in the finite projective action finds no shorter word for that single global transformation.

**The entire chart occurs five levels below every primitive parent.** Include the infinity points to form $\mathbb P^1(\mathbb F_3)\times\mathbb P^1(\mathbb F_5)$ of size 24. Each branch permutes this state set. Iterate each singleton five times by the union of its three children; the result is the full set for each of the 24 starts. The exact replay uses only that finite table, and also checks the smaller hitting depths: five is the worst-case shortest distance even if the target is restricted to the affine 15. From the root $(3,4,5)$, example words at depth five are:

| row $x\bmod3$ / column $x\bmod5$ | 0 | 1 | 2 | 3 | 4 |
|---:|---|---|---|---|---|
| 0 | LLLRM | LMMMM | LLLMM | LLMMM | LLLRR |
| 1 | LMLML | LLMML | LLLML | LMMML | LLLRL |
| 2 | LLMLR | LRLLL | LMMLR | LMLLR | LLRRL |

This is a statement about reachable residues after a specified number of genuine moves, not merely a CRT character table.

## 4. Compose the same refinement at all digit depths

The right branch is $x\mapsto x+2$. From any affine parent the five choices of number of right steps $3a5^j$, for $a=0,\ldots,4$, preserve the mod-3 row and lower $j$ base-five digits, while adding $a\bmod5$ to the next digit. Thus arbitrary prescribed next digits have actual descendants. A multiple of $5^j$ right steps can independently change the mod-3 address while holding all $j$ quinary digits. Keep the distinction between freely specifying the digits and implementing them by cumulative additions with carries.

The sign reversal is also a positive branch operation at **every** precision $N=3\cdot5^j$, $j\ge1$. On column vectors $R$ is elementary lower with entry 2; powers make any lower entry since 2 is a unit. Choose $h=(N-1)/2$, so conjugating $L$ by $R^h$ gives the elementary upper matrix with entry 1. For upper $U(t)$ and lower $V(t)$, the word
$$
W(t)=U(t)V(-t^{-1})U(t)=\begin{pmatrix}0&t\\-t^{-1}&0\end{pmatrix},
\qquad W(t)W(-1)=\operatorname{diag}(t,t^{-1})
$$
produces the desired diagonal. Choose $t\equiv1\bmod3$, $t^2\equiv-1\bmod5^j$ using the simple-root lift of 2 and CRT. The slope multiplier $t^{-2}$ is then 1 on the row and $-1$ on all $j$ quinary digits. Both transvections have order dividing $N$ in the residue ring, so negative exponents in the compiler may be replaced by nonnegative ones. The actual word stays entirely in the positive Berggren tree.

To get a literal marked doubling tower, begin with the five columns at $j=1$. At the next precision keep only the zero lift of the center. For each nonzero pair choose the two distinct lifts of one member with appended relative digits 0 and 1, and choose their negatives for the other member. All chosen refinements can be realized from their own parent by the digit selector. Thus every row has $5,9,17,\ldots$ marked states after the initial three coarse classes. The two nonzero flanks retain which Pythagorean component was divisible by 5 but expose more digits. That supplies an exact analogue of the [fixed center and two splitting flanks](../fixed_center_fractal_hyperelliptic_20261130/README.md) without confusing a marked residue with an unchanged integral point.

Run **node replay.js**: the insertion inverse is tested on all words through length 12; the five-gap symmetry, the 24 projective states, shortest global reflection, and the first seven levels of the modular reflection compiler are checked exactly.
