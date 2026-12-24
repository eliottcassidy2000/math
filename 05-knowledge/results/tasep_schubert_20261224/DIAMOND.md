# Which ring states have multiplicity-free reduced weights?

**PROVED from the cited inputs.** Here is a structural answer to [Defant, Question 6.2](https://arxiv.org/abs/2612.35056v1) by a forbidden configuration in a graph of permutations. A witness consists of two lists of permutations satisfying local swap conditions. The test requires no computation of a polynomial, a signed sum or a Schubert coefficient. The graph can be large. There is also a [six-subsequence answer](R2.md) when there are exactly two letters 2.

## The rule

Rotate $w$ to begin with 1 and cut the ordered list of **values** $1,\ldots,n$ between $i$ and $i+1$ when $i+1$ occurs earlier in $w$. Let $L$ be the number of cuts.

* $L\le1$ always gives multiplicity-free.
* $L\ge3$ never gives multiplicity-free.
* For $L=2$, replace each entry of $w$ by the number of its block, starting with 0. **Multiplicity-free is equivalent to the absence of the following diamond** in the resulting ternary word.

For example $14237568$ becomes $01002112$. Each block occurs in increasing order so the word determines $w$. Exactly the words starting with 0 and containing both 10 and 21 as subsequences arise. Write $r$ for the number of letters 2 and $b=r+\#\{\text{ones to the right of the first 2}\}$.

### Allowed starts

Read the word **right to left**. Give the 0s and 2s consecutive slots $1,\ldots,K$ in that reading order. A 2 closes its own slot immediately. A 0 puts its slot on a stack. A 1 closes the top slot if the stack is nonempty. A slot left on the stack at the end stays open forever.

An allowed start is any permutation $B$ of $[K]$ satisfying this condition for every inversion $i<j$, $B_i>B_j$.

> Slot $j$ is a 0, and slot $i$ was closed before slot $j$ was created.

Equivalently every 2 is a record high and every 0 exceeds all slots then open. These permutations form a single lower interval under inclusion of positional inversion sets. Indeed the allowed pairs are transitive. For an allowed $(i,j)$ and $i<h<j$, either $h$ is closed before $j$ arrives, or $h$ is a 0 still open then. In the latter case $i$ must already have closed before $h$ arrived, by the stack rule. Thus $(h,j)$ or $(i,h)$ is allowed. The total comparison obtained by reversing precisely the allowed pairs has no three-cycle and gives the maximum.

### Allowed steps

Pad permutations by fixed points as needed. A **cut $k$** takes $u$ to $v$ by $k$ swaps of positions $i\le k<j$, using each $i$ once. A swap must take a smaller value on the left and a larger on the right, with no value strictly between them in the intervening positions. These are upward Bruhat covers. Count just **one edge per pair of endpoints**, regardless of how many orders realize the swaps. Cut 0 is the identity.

Start at $B$ and read the word again from right to left, keeping a counter $k$ of the 2s already seen, initially 0.

| Letter | Step |
|---|---|
| 2 | Increment $k$, leaving the permutation alone. |
| 0 | Take cut $k$. Require the result to have 1 at position $k+1$. Delete that entry and decrease each remaining value by one. |
| 1 | Take cut $k$ if $0<k<r$. Otherwise leave the permutation alone. |

An allowed finish is a permutation $D$ of $[b]$ increasing after position $r$, extended by fixed points. A **diamond** is a pair of paths with the **same** allowed start and the **same** allowed finish, differing at some letter boundary. Equivalently, find two internally disjoint paths between a split and a first reunion, with one legal extension before the split and one after the reunion. Even the intermediate permutations need at most $K+\#1+1$ positions. A cut grows the support bound by at most one beyond the larger of the previous bound and the cut, and the 0 step deletes one position.

The cases $L\le1$ and $L\ge3$ follow from [Long, Theorem 2](https://hexagonmath.org/pdf/2612.06708v1) by specialization and the [consecutive-grade theorem](THREE.md), respectively. For the middle case we prove more. The paths from $B$ to $D$ count **exactly** the multiplicity at one Schubert index, in grade $\ell(B)$, and different endpoint pairs with paths give different indices.

## Deriving the word from the rotation heights

For the proof omit the 0s to the right of the last 2. In the unabridged rule each is processed at $k=0$ and forces its slot to be fixed after the previous deletions. These slots can always be restored as fixed points. They lie below all later slots on the stack and cannot change a comparison between them. Below, $K$ and $B$ refer to the shortened list of slots.

Write $o=\#1$ and $z=\#0$ in the original word. The heights of [the separation formula](TWO.md#input-and-output) have a simple description. Concatenate the two lists
$$
 \big(r+\#\text{ ones to its right}\big)_{\text{each 2 from right to left}},
 \qquad
 \big(r+o+\#\text{ zeros to its right}\big)_{\text{each nonzero from right to left}}.
$$
Indeed, by Defant §3.1 the type $s$ count is the number of larger labels strictly in the clockwise gap from $s$ to $s+1$ after omitting smaller labels. Within one block these are ordinary gaps. At the end of the 1 block the gap wraps and contributes the 2s after the last 1. The internal 1 gaps account for the other 2s after the first 1. The gap at the end of the 0 block wraps, contributing both the 2s before the first 1 and the nonzeros after the last 0. Both groups have height $r+o$. The remaining internal 0 gaps supply the rest of the second list. This proves the description including the equal-height boundary.

Consequently $m=o+2r$. If $H_i$ is in the first list, $T_i=i+H_i$ is exactly the position of the same 2 in the second list. There are no further returns since $T_{r+1}>m$. In particular $\lambda_m=r$, $H_r=b$ and $h=H_{T_1}=r+o+\#\{\text{zeros after the last 2}\}$. The slots $l_i=p_{T_i}-h$ are exactly the 2s in the shortened slot list and $K=n+r-h$.

To see the filter in [TWO.md](TWO.md#input-and-output), its moving position $p_j$ in the second list is $r+o$ plus the number of 0s and 2s read so far, counting the current letter. The previous removals are all from this prefix, so moving $p_j$ to $j$ chooses the last still available entry of the original prefix. A 2 selects its own new slot and requires a record. A 1 selects the latest available 0 or falls back to the increasing small entries from positions $r+1,\ldots,h$. Those small entries precede the large block and impose no further test. An inversion into a 0 therefore requires its left slot to have been removed first, including the final sorted-tail test if neither is removed. By last-in-first-out this is equivalent to removal before the 0 arrived. An inversion into a 2 is impossible by the record and crossing tests. This proves that the filter is exactly the start condition, independently of the choice of $A$ with increasing tail.

## Turning the coefficient into paths

Work with permutations composed right to left. Let $Z_{l_i}=y_i$ in the 2 slots and put zero elsewhere. Write $S$ for an ordinary Schubert polynomial, $w_0$ for the longest permutation in $S_b$ and $\tau$ for reversal of positions $r+1,\ldots,b$. For $A$ from the separation formula put
$$
 D=w_0 A\tau,\qquad U=\operatorname{decode}(H_i-i:1\le i\le r),
 \qquad \kappa_i=b-H_i .
$$
All omitted code entries are zero. The map $A\mapsto D$ is an involution on the allowed finishes. We claim
$$
 [S_U]\, S_A(y)S_B(Z)
    =[S_D]\, y_1^{\kappa_1}\cdots y_r^{\kappa_r}S_B(Z).       \tag{1}
$$

Here are details of the duality to avoid any truncation assumption. In complementary degree for $S_b$, pairing by $\partial_{w_0}(fg)$ pairs $S_v$ with $S_{w_0v}$, also when the other argument is expanded in the stable basis. Indeed $\partial_i$ is self-adjoint for this pairing for $i<b$, since $(\partial_i f)g-f(\partial_i g)$ is symmetric in that pair and is killed by $\partial_{w_0}$. Move a reduced sequence lowering $S_{w_0}$ to $S_{w_0v}$ across the pairing. It extracts precisely the index $v$, by the divided difference rule. Thus the left side of (1) pairs $S_A S_B(Z)$ with $S_{w_0U}$. Since $S_B(Z)$ is independent of the tail, move $\partial_\tau$ from $S_{A\tau}$ to $S_{w_0U}$. The result on the latter is $S_{w_0U\tau}$, with code $\kappa$ and zero tail. It is the dominant monomial $y^\kappa$ since $\kappa$ is weakly decreasing. Duality with $S_{A\tau}$ now gives (1). If degrees do not match both sides vanish.

Each 1 seen at count $0<k<r$ contributes exactly one factor $y_1\cdots y_k$ in $y^\kappa$, because $\kappa_i-\kappa_{i+1}=H_{i+1}-H_i$ and $\kappa_r=0$. The [elementary Pieri rule, Sottile, Theorem 1](https://arxiv.org/pdf/alg-geom/9505001#page=2) gives exactly cut $k$ for multiplication by this factor. For a 0 the operation is specialization at variable $k+1$ to zero with renumbering. [Bergeron–Sottile, Theorem 4.3.2](https://arxiv.org/pdf/alg-geom/9703001#page=24) gives the stated rule. One can also deduce it directly. Multiply by $x_1\cdots x_k$, apply $\partial_k,\ldots,\partial_1$ in that order and set $x_1=0$ with renumbering. The identity
$$
 (\partial_i(x_i f))|_{x_i=0}=(s_i f)|_{x_i=0}
$$
moves the zero to the desired position, successively peeling off the factors. On a Schubert polynomial the descents move the entry at $k+1$ to the front. Specialization of $x_1$ to zero keeps exactly permutations fixing 1 and removes the first slot, immediately from the nilCoxeter rows in [TWO.md](TWO.md#separation-of-the-simple-generators). This proves the 0 rule, including the endpoint convention.

Later deletions have index greater than every variable already used in a 1 factor. Thus the operations in word order give exactly the polynomial on the right of (1). Distinct endpoints correspond to distinct nonzero coefficients by [TWO.md, (2)](TWO.md#separation-of-the-simple-generators), using $A=w_0 D\tau$. This proves the classification. A positive path certifies a term even though the original signed Monk updates may include cancellations.


## Three different eight-letter mechanisms

For $01002112$ the nontrivial instructions are $+1,+1,-2,-2,-2$, writing $+k$ for a cut and $-k$ for a cut followed by deletion. Here are the two paths with trailing fixed points displayed.
```
13254 → 23154 → 32154 → 42135 → 42135 → 42135
13254 → 31254 → 41253 → 41325 → 42135 → 42135
```
The finish is $4213$ in $S_4$, giving $A=1324$. The start has length 2, so the coefficient is $2q^2$. In particular, the split persists through several letters. Searching only for two-step diamonds would miss this witness.

**FINITE-EXACT.** The [pairs of witnessing paths at eight](diamond.out) give the following table. Only 2 slots and 0 slots are numbered, from the right. All six states have one repeated index each.

| Word | $B$ | $D$ | Coefficient |
|---|---|---|---|
| 01002112 | 13254 | 4213 | $2q^2$ |
| 02012012, 02012102, 02102012, 02102102 | 214365 | 53124 | $2q^3$ |
| 02102112 | 13254 | 531246 | $2q^2$ |

### Why test this particular configuration?

The old signed recurrence had negative lowerings even when the final answer was positive. The hostile example was the split above. In the older work on Lonely Runner, [THM-2048, fiber quantization](../../../01-canon/theorems/THM-2048-fiber-quantization-tax-for-lrc-discrepancy.md) singles out the excess of integer occupancy over a single point. [THM-2680, reversed clock fibre products](../../../01-canon/theorems/THM-2680-dilation-reversed-two-edge-clock-fibre-products-and-source-drift-boundary.md) shows why formal chains need not glue at their labelled endpoints. Here a path maps to $(B,D)$. Ordinary reachability forgets how many paths lie over the pair. The off-diagonal pairs of paths over a common image have size $\sum_{B,D} c_{BD}(c_{BD}-1)$, positive exactly at failure. The internal swap orders within one cut must be forgotten **before** making this comparison, by Pieri. This differs from [the retained labels in the tournament experiment](MOMENT.md), where independently forgetting an order in each factor destroys the desired joint statistic. The common principle is to specify exactly which data a witness shares. Neither analogy supplies a TASEP identity.


### Reproduction

Run `python3 -B diamond.py 01002112` for a witness, or `python3 -B diamond.py --census 12` for [the recorded census](diamond.out). The program assigns ranks in a linear extension of the start conditions. It omits a value if more than $r$ larger values would have to precede it. Each of the $r$ nonzero decreasing nilCoxeter rows can move it right at most once, so every omitted term is zero. It enumerates cut endpoints using [Bergeron–Sottile, (4.2.1)](https://arxiv.org/pdf/alg-geom/9703001#page=23), in order of strictly decreasing larger exchanged values. This also proves the support bound in the rule, since the first cover cannot reach past the first unused fixed point. The program skips idle instructions.

For every ternary representative through eight the program compares the **entire** table of nonzero pairs with [the signed recurrence and original rotation filter](two.py), translating $A$ into $D$. The totals are 1,571 representatives and 14,323 nonzero pairs. It also checks [the closed rule at $r=2$](R2.md) and every one-letter inheritance implication up to the requested census size. The latter finite check includes 2 insertions. See [the insertion theorems](INHERIT.md) for what is proved at arbitrary size.
