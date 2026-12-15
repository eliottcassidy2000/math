# A first wall failure with four payments, Nim weight six and many unpaid turns

**PROVED for synthetic positive integer tapes.** Consecutive primes [exclude the dates of the wheel lift](GILBREATH-FOUR-DATES.md) near the wall. What if the four dates move while retaining their individual Nim weights? The following family gets all the way to a **first** wall failure, including on the particular winner that passes through the last one. It survives several further necessary tests at once. It does not produce prime gaps.

Let $m\ge3$, $S=2^m-1$, $Q$ the least dyadic integer at least $\max(8,m)$, and $n=(S+2)Q+2$. There are $2^{\lfloor(S-2)/3\rfloor}$ distinct tapes $g_0,\ldots,g_n$ with $g_0=1$, $1\le g_i\le16$ and the following properties. Use $A(t,i)=D^t g_i$ for adjacent absolute differences and $W_t=A(t,0)$.

* $W_n=2$ and all preceding wall entries are binary. The last earlier one is at $s=n-Q-1$, and the winner passes through $A(s,Q+1)=3$.
* Its only positive payments occur at
  $$
           1,\quad 2,\quad Q+2,\quad (S+1)Q+2.                       \tag{1}
  $$
  The numbers of binary one-runs are exactly $1,1,2,2$. Both later payments cost one. The full loss on this path is at most 14.

As $m\to\infty$, a fraction tending to one of this *same family* simultaneously have all the following properties.

1. Every top interval of length at least $C Q\log S$ has gcd one on **every** wholly supported cut through row $Q+1$, for an absolute $C$. In particular this covers the usual $\log\log n$ depths even on much shorter intervals than the power bounds for primes.
2. On the positive $\{1,4\}$ base before the third date there are $\gg S$ switches to three, with $\gg S$ **disjoint** supporting triangles. At every fixed pair $0<\alpha<\lambda<1$, every cut through $n^\alpha$ in the support of $A(s,Q+1)$ has $\gg n^{1-\lambda}$ parity switches separated by at least $n^\lambda$. Here the assertion is eventual for each fixed pair.
3. There are $\gg S$ changes of direction beside zero on the actual height-three winner. Even the longest straight part of its unpaid path has length $O(Q\log S)$.
4. The binary prime-label analogue $f_0=1$, $f_{i+1}=f_i+(g_i\bmod2)$ over $\mathbf F_2$ has large rank. On the array of complete consecutive rows of width $B$ from index zero, adjacent row XORs have rank $\gg\min(B/Q,n/B)$ simultaneously for all dyadic $B$ with $B/Q,n/B\ge100$. In particular the ranks grow in every fixed power band.

Thus even with many short primitive cuts, disjoint triangles, growing rank and nearly linear numbers of real turns, there need be only four payments. The [odd clock](GILBREATH-ODD-WALL-CLOCK.md) does not apply to this even arrival. We have made no claim of simultaneously passing the [other construction's wheel test](GILBREATH-WHEEL-LIFT.md). In fact our specific inverse begins with gaps $1,2,4$, giving labels $3,5,9,17$ if started at three. A fingerprint beyond that initial defect is that almost all row-two entries vanish. Any fixed positive fraction of them being nonzero would exclude this particular lift for large $m$.

## Control the left two columns by a binary word

First work on a shorter tape
$$
             w=(1,2,1+3z_0,\ldots,1+3z_S),\qquad z_i\in\{0,1\}.
$$
Choose $z$ by prescribing $c_t=\Delta^t z_0$ in binary, $0\le t\le S$. Put $c_0=1$. In positions $1,\ldots,S-2$ use consecutive triples, each independently either $000$ or $101$, then fill the zero, one or two remaining positions by zeros. End with $c_{S-1}=c_S=1$. The binary Pascal map is invertible by triangularity, with $z_i=\bigoplus_{j\subseteq i} c_j$ where $\subseteq$ means binary submask.

After $t\ge1$ folds the suffix from column two is $3\Delta^t z$. The left pair after one fold is $(1,2)$ since $z_0=1$. At time $t\ge1$ the pair $(a,b)$ moves to $(|a-b|,|b-3c_t|)$. In particular
$$
 (1,2)\xrightarrow{0}(1,2),\qquad
 (1,2)\xrightarrow{1}(1,1)\xrightarrow{0}(0,1)\xrightarrow{1}(1,2).
$$
Both triples return to the initial state safely. The final two ones give the rows $(1,1,3)$ at $S$ and $(0,2)$ at $S+1$, then the singleton two. The winner pays one in the first fold on the suffix and one on step $S+1$. All intervening comparisons on its path to three have smaller parent zero.

## Insert the two earlier comparisons

Make a row $b$ with $b_{jQ}=w_j$ and all other entries zero. A block of $Q$ folds compresses to one fold of $w$, leaving the same spacing. The [dyadic spike proof](GILBREATH-MERGED-SPIKE.md) uses the fact that a solitary mark propagates by Pascal parity and the interior coefficients of $(1+x)^Q$ are even. A window beginning on the lattice compares its two endpoints only at the last step. A positive compressed winner consequently expands to **$Q$ identical directions**, paying just the compressed sibling on the last step and zero before it. On the wall between compressed times only the left mark is in range, so the wall repeats that value until the next compressed step.

Prescribe $A(2)=b$. Build $v=A(1)$ from $v_0=1$ by taking successive increments $+b_i$ if $v_i\le4$, and $-b_i$ otherwise. Then $1\le v_i\le8$. Build $g$ in the same way from $g_0=1$ and increments of magnitude $v_i$ with threshold eight. This gives $Dg=v$, $Dv=b$ and $1\le g_i\le16$. Both new steps are positive payments on every surviving winner. The first two wall entries are ones. The previous paragraph now proves (1) and the claimed wall history. On the row just before $Q+2$, each lattice mark is copied across the preceding $Q$ positions ending at that mark, truncated at the boundary. Indeed all coefficients at order $Q-1$ are odd. Thus the switches on the suffix are actual comparisons of one against four.

## Why a typical choice has the four extra properties

Uniformly choose the triples. The following simple observation avoids any independence guess about the evolved array. In a contiguous interval of $L$ sites of **any** binary row $\Delta^t z$, the observed vector has at least $L/3-O(1)$ independent coordinates. The entry at $i$ has newest driver $c_{t+i}$ with coefficient one. Keep those where this driver is the first member of a triple. It introduces a fresh fair bit, and earlier entries do not see it. Hence the chance of a constant interval is $\le 2^{1-L/3+O(1)}$. Taking $L=\lceil30\log_2(S+1)\rceil$ and a union bound over $O(S^2)$ intervals gives both bits in every such interval with probability tending to one.

* For $0\le r<Q$, the row $2+r$ at lattice positions still reads the original marks where defined. Every indicated long top interval therefore sees a one on each such cut. The gcd of an earlier cut divides every supported descendant, giving the claim also for rows zero and one. At compressed times $t\ge1$ the suffix is on the alphabet $\{0,3\}$, and for another $r<Q$ folds the lattice sites still see its marks. Thus on any power-short row in the specified suffix, every interval there of length $O(QL)$ with a sufficiently large implied constant contains a switch, allowing the stated separated packing. The suffix from column $2Q$ alone has length $n-o(n)$ on these cuts and is inside the required support.
* The first binary difference row has $\gg S$ ones with probability tending to one by the independent coordinates (e.g. use the variance of their sum). Each gives a switch to three at date $Q+2$ and these columns are spaced by at least $Q$. Taking alternate switches separates their $Q+3$ top inputs.
* On the binary suffix the backward direction word from depth $S$ to depth one determines the entire first difference row. Each backward step at a one fixes the two parents to one and zero in the specified order. Knowing an adjacent-XOR row and one parent reconstructs the entire preceding row. Together with $z_0$ this determines all triples. There are only $2\sum_{i\le S/100}\binom{S-2}i$ direction words with at most $S/100$ changes, exponentially fewer than the choices of triples by $\binom{S}{i}\le(eS/i)^i$. The changes survive expansion as unpaid turns at height three. A straight run of $l$ steps needs $l$ consecutive zeros beside its starting cell on that starting row, by triangular inversion of the skipped zeros, using reflection for the other direction. The preceding interval bound therefore limits its length. The final partial block of $Q-1$ adds at most $Q-1$ unpaid steps.
* For the rank claim take $R=\lfloor(n+2)/B\rfloor$, $M=B/Q$. In the $R$ rows of $f$ apply $\Delta^3$ at the $M$ offsets $0,Q,\ldots,B-Q$ within each row. This uses no next row, and gives the $R\times M$ rectangle of consecutive $w$ parities since $\Delta^3 f=b\bmod2$. It contains at least $RM/3-O(1)$ independent fair coordinates from the triangular observation at $t=0$. Any specified array therefore has probability at most $2^{-RM/3+O(1)}$. The number of arrays of rank at most $r$ is at most $2^{r(R+M)}$ by a two-factor decomposition. Take $r=\lfloor\min(R,M)/10\rfloor$. The failure probability is exponentially small in $RM\asymp S$, even after summing over dyadic widths. The original undifferenced array has at least this rank, and adjacent XORs lose at most one dimension.

**FINITE-EXACT.** Run `python3 -B gilbreath_weight_six.py` with NumPy. The [checker](gilbreath_weight_six.py) traces all 530 choices at $m=3,4,5$ and one seeded choice at each $m=7,8,9,10$. At $m=10$ it finds depth 16,402, gap 15 at column 8,224, 484 switches on the compressed suffix, 540 internal unpaid changes of direction and adjacent-XOR rank 29 at width 512. The four payments sum to 13. These probes concern the constructions only.
