# One winner pays four units while every competing switch pays on a growing number of dates

**PROVED for synthetic positive integer half-gaps.** The [one cheap switch among 484](GILBREATH-SOLE-SWITCH.md) can be made much more exceptional. Its starting height can be **six**, the least possible, and we can force **every** other switch of the positive base to pay at every date through an arbitrarily long initial interval. The first wall failure, its selected switch, and its paid Nim weight six survive. This construction uses the two faces of a marked four, the location of its zero siblings, and the parity of the walk back to the left boundary.

Take dyadic $R\ge4$, $S=2^m-1$ and dyadic $Q\ge1000 R^2 3^R$. For all sufficiently large $m$ there exist positive words $g_0,\ldots,g_n$ starting at $g_0=1$, with $n=(S+2+\sigma)Q+R$ for $\sigma\in\{0,1\}$, and maximum at most $12\cdot 3^R$. Write $A(t,i)=(D^t g)_i$, where $D$ is adjacent absolute difference. Then the following hold.

1. The wall is binary before $n$ and $W_n=A(n,0)=2$. The winning top gap is six. Its positive dates are exactly
   $$
                    1,\quad 2,\quad R+Q,\quad R+2^m Q,               \tag{1}
   $$
   all costing one. Their binary one-run counts are $1,1,2,2$.
2. At $R+Q$ the winning comparison is one of $\gg S$ switches from a positive $\{1,4\}$ base to three. On **every other** switch the actual route pays at dates $1,2,\ldots,R+1$ as well as the switch date. A positive fraction of the switches have mutually disjoint entire supports. Even if two switches use opposite sides of the same four at the compressed scale, just one can be cheap.
3. All rows $0\le t\le R$ have at most $O(Q+R)$ zeroes. One can even ensure, for $0\le t\le R-2$, heights greater than or equal to $3^{R-1-t}$ outside $O(Q)$ sites in each row. For instance take $m=3^R$ and $Q$ the next allowed power of two. Then $R\to\infty$, $Q$ is polylogarithmic in $n$, the top mean and maximum are of order $\log n$, and almost every entry on **each fixed row** goes to infinity in the sense of density.
4. The chosen winner can make $\gg S$ unpaid turns. The direction choices after expansion have the same long repetitions as in the [retimed construction](GILBREATH-RETIMED-SIX.md).

These words are **not** consecutive prime data. In particular a large fraction of the first differences in the construction with tall rows have nearly the same scale as the top bound, while the new source is exceptional. The [arbitrary-wheel local lift](GILBREATH-MINIMUM-FOUR.md) and this first-failure construction impose different conditions. A direct prime obstruction to these particular lifts is given below.

## Position the chosen comparison

Use the compressed word $w=(1,2,1+3z_0,\ldots,1+3z_S)$ of [the retimed example](GILBREATH-RETIMED-SIX.md#control-the-left-two-columns-by-a-binary-word). Choose one with $\gg S$ switches and $\gg S$ changes of direction on the route through three. Write $j$ for the index of the four that wins the first compressed comparison on that route. There are at least seven entries one in $w_2,\ldots,w_{j-1}$ for typical choices and large $m$. Indeed $j\gg S$ by the turn count and every sufficiently long logarithmic interval of $z$ contains both bits by the same proof.

We need $\sum_{i=1}^{j-1} w_i$ odd. If even, **prepend one binary entry** to $w$ and increase $j$ by one. This adds the old $w_0=1$ to the sum. Choose the new bit to be the XOR of the old wall readings strictly before its failure. The new wall remains binary while driven by these readings and has value zero at the old failure time. It then receives the old two, giving the first failure one step later with no extra payment. Put $\sigma=1$ in this case and zero otherwise. Use $w,j$ for the resulting word and index.

Space the entries of $w$ at multiples of $Q$ with zeros between, producing $b$. At row $R$ we will instead use $b'$ with $b'_0=w_0$ and $Db'=Db$. Thus the later triangle agrees with the spaced version. The [dyadic expansion rule](GILBREATH-MERGED-SPIKE.md#two-short-words-and-their-dyadic-expansions) gives the two later dates in (1) and repeats each compressed direction $Q$ times from the spaced row. For $b'$ only the first of these $Q$ steps can change. In particular at time $R+Q-1$ the suffix of the compressed base has expanded into constant runs, with switches at the corresponding boundaries. The output threes at $R+Q$ are at columns $iQ$ for adjacent unequal entries $w_i,w_{i+1}$ in the suffix starting at $2+\sigma$.

## Separate one face, then extend its zero interval

Set $C_i$ to be the value of $b'$ in the open interval $((i-1)Q,iQ)$. Start with $C_1=0,C_2=2w_1$. At $iQ$ either keep $C_{i+1}=C_i$ and put $b'_{iQ}=C_i+w_i$, or change level by $\pm2w_i$ and put the midpoint at $iQ$. Each incident difference is then $w_i$, giving $Db'=Db$. A final level outside the word can be virtual.

Write $i_1<\cdots<i_a$ for the indices of ones from 2 through $j-1$. Set the level just after $i_1$ to two. All levels are kept unless otherwise specified.

* If $w_j$ beats the left one, put $C_j=0$ by dropping at $j-1=i_a$, then rise to eight at $j$.
* If $w_j$ beats the right one, raise the level to four, six and eight at the last three preceding ones. Drop to zero at $j$, then rise to two at $j+1$.

All levels are even, all entries at most twelve. At $i_2Q$ the mark is three and the two adjacent open intervals have level two. For the chosen side there is a zero interval $[l,h]$ of length $Q-1$, with endpoint neighbors one and four. At $R+1$ the four on this face comes from four against zero. Every other four on a switching face comes from a positive comparison whose larger parent is at least five. On the other face of $j$ the two inputs are four and eight.

For each inverse step from a row $y$ to $x$ with $Dx=y$, extend the central zero interval $[l,h']$ to $[l,h'+1]$. Its neighboring values remain one and four in their original order. Follow these rules down to row two in decreasing time. They give an actual unpaid path from the retained four on row two to the selected face. At every row here, other than the central interval, any zeros will be confined to the first $Q+1$ columns. An unpaid comparison bordering the central interval can output only one or four. Thus none of the other winning parents of height at least five can skip zero there. Their cones stay to the right of the initial prefix because the switch faces start at or beyond $2Q$.

## Make the inverse compatible with the wall

Here are details for the nonnegative inverse with the asserted height bounds. To extend an assigned endpoint value $v$ by a step of size $d$, either $v+d$ or $v-d$ gives the prescribed absolute difference. If all step sizes are at most $H$, the rule
$$
                 v\longmapsto
          \begin{cases}v+d& v\le2H,\\ v-d&v>2H\end{cases}
$$
keeps a positive value in $[1,3H]$ once started there. From zero start with a positive step. We also use the simpler rule to subtract if $v>d$ and add otherwise. This keeps values at most $2H$ if started there.

**Row $R-1$.** Set $x_0=1-w_0$ and $x_1=\cdots=x_Q=1$. These realize the input through $Q-1$. Grow from the central zero interval to the right end and back toward the left, and also from $Q$ to the right, using the simpler positive rule with $H=12$. Leave the two runs of $Q-1$ twos and the intervening three at $i_2Q$ for the join. The two assigned ends have opposite parity. Indeed the prescribed steps from index 1 up to the central zero interval have odd sum by the choice of prefix, since every open level is even and each mark has parity $w_i\bmod 2$. The two end heights are in $[1,24]$.

A walk with $Q-1$ steps of size two from one end must arrive at a prescribed residue modulo four. The other end requires a residue of opposite parity before its walk. Choose neighboring bridge heights differing by three with the two required residues, both in $[5,20]$. This is possible since $+3,-3$ represent the two odd residues modulo four. The walks exist by shortest monotone walks plus back-and-forth pairs, staying positive below 36. This finishes the join.

**Rows $R-2$ down to one.** Use the central zero extension through row two. From either edge integrate outward with $H=12\cdot3^{R-1-t}$ when building row $t$, until reaching the available binary prefix on the left. In this prefix subtract a step of one while positive, adding one from zero. A zero step leaves the height unchanged. Once binary this stays binary. Every subinterval of $R$ sites of the available binary prefix starting at a positive column contains a one. Otherwise a zero interval would propagate to one of the prescribed ones on row $R-1$ by taking at most $R-1$ differences. Consequently we lose at most $R(3H+2)$ prefix sites per inverse row before reaching the binary range, including the final step below. The initial $Q$ exceeds twice the total loss by our choice of $Q$.

At row two let $z$ be the position of the marked four. To make row one prescribe $(1,5)$ or $(5,1)$ at $z,z+1$ and extend outward by the same positive rule, with the binary prefix adjustment. The resulting row is positive beyond the prefix.

**Top.** For these two respective choices prescribe the triples
$$
                        (2,1,6),\qquad (1,6,5)
$$
at $z,z+1,z+2$. They give the required first differences and two unit payments. Extend positively outwards. In the left binary-step prefix use the preceding rule with floor one, ending in $\{1,2\}$. The two choices give row-one words identical modulo two, since their starting pairs agree modulo two and each successive step fixes the next parity. Their top entries at $z$ have opposite parities. Hence the two possible initial heights at the wall have opposite parities as well. Take the choice giving $g_0=1$. This proves early safety and the four unit payments. All other switching routes pay even at the first two dates by positivity outside the prefix.

For the tall version, use the first positive rule from row $R-2$ upward to the input. After at most $2H+1$ positive steps from an endpoint, values exceed $H$ and stay above it. All available steps outside the central zero interval and the left prefix are positive, except for the initial inverse join where positivity was separately arranged. This proves the height claim by excluding $O(Q)$ edge sites on each row. For the lower bound on the top mean use $m=3^R$, $H=12\cdot 3^{R-1}$ at $t=0$ and $\log n\asymp m$.

## What consecutive primes still detect

The selected zero interval on row two forces a long interval of *equal first differences* of the gaps beside the original four. A constant value five there cannot last even three steps for prime labels beyond five by the [local wheel test](GILBREATH-MINIMUM-FOUR.md#two-limits-of-the-construction). A constant value one can pass the local test. For our specific positive integration rule, on that whole interval the top gaps then move by unit steps, rising to the threshold and eventually alternating between consecutive heights. More globally these examples still have an abnormally sparse row $R+1$. For **fixed** $R$ and growing $Q$, the [fixed-depth tie bound](../../../research/weil_gilbreath_terminal_tie_depth_diverges_in_density.md) excludes that sparse row on actual prime prefixes. The fixed-depth bound by itself has no uniform consequence when $R$ grows. There is a simple growing-depth test here as well. Row $R+1$ vanishes on $[1,Q-2]$ by construction. Raising the difference order modulo two to the least dyadic $P\ge R+1$ forces period $P$ on the input gap bits from rank 1 through $Q+R-1$. But $P\le 2(R+1)\ll Q^{1/2}$, contradicting [the prime mismatch bound](GILBREATH-LOG-MISMATCH.md) for growing $Q$. The [turn test](GILBREATH-ALIGNED-LOSS.md) excludes the selected route itself without using this row of zeroes.

**FINITE-EXACT.** Run `python3 -B gilbreath_single_branch.py` here with NumPy. The [checker](gilbreath_single_branch.py) verifies four full triangles at depth 8,452 and five larger cases by explicit inverse rows and the compressed later word. The latter include the original 484-switch driver at $(Q,R)=(256,4)$ and $(2048,8)$. In the second case the depth is 2,099,208. The sole cheap column is 1,052,672 and its dates are $1,2,2056,2097160$. The other 483 switches pay at **all nine dates** from 1 to 9, then again at 2,056. The checker uses the smaller positive rule in most examples and a separate tall-mode probe. The large cases do not materialize a quadratic-size triangle.
