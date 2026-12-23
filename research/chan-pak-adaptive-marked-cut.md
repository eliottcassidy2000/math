# Even an adaptive terminal at the marked cut loses half a row

**PROVED.** Take a transitive chain of $N$ sites with two marked vertices $a,b$, letters $2u_i+v_i$ giving the two win bits. Keep the word fixed between two boards. Each board can choose **after seeing the whole word**:

* either direction of the edge between the marked vertices,
* which marked vertex is distinguished,
* an arbitrary finite tournament $C$ of any order and arbitrary contacts from the distinguished vertex to $C$.

All chain sites and the other marked vertex beat $C$. There is no restriction on how many edges of $C$ change, on the number of choices, or on the information used by the choice. This is the one-distinguished-vertex cut of [the marked-vertex formula (3)](chan-pak-remarking-23-and-seven.md). Both marked vertices having arbitrary contacts to $C$ is outside this model.

Suppose the free word has guards $33$ and $00$ (included in $N$), and the two Hamilton path counts differ by exactly two. If both counts are at most $Q3^N$, $Q\ge1$, then the number of distinct ordered pairs, and also the number of words that can work, are each at most
$$
 O\left(Q^8(NQ)^{\log_{3/2}(2)/2}(\sqrt8)^N\right).             \tag{1}
$$
In particular the choice of arbitrary input-dependent right ends still misses exponentially many words and yields exponentially fewer than $3^N$ counts when $Q=\exp(o(N))$. A fixed left-side choice of cut instead of a right-side choice follows by reversing all arcs. An internal edge change or an extra return from $C$ to the chain is not covered.

This excludes repairing the gain $2H(X)$ to $2$ in this model while preserving the four independent choices and the ternary height scale, even by a global search using Nim sums or the [Pollock doubling identity](chan-pak-1021-transport.md). There is no restriction on $H(X)$ beyond the guards. In particular the result does not treat $H(X)-1$ as a random error.

## The four numbers cannot grow freely

Use $b$ for the distinguished vertex, exchanging names as necessary. Write $X$ for the chain with $a$ and let $H$ count directed Hamilton paths, taking $H(\varnothing)=1$. Put $h_X=H(X)$ and $k_X=H(X+b)$. A tag is a win by $b$. Write $e_X$ for full paths ending at a tag, $c_X$ for ordered splits into two paths with the second starting at a tag. Either slot may be empty unless its endpoint is tested. For $C$ take $h=H(C)$, $k=H(C+b)$, $L$ the split count with the first slot ending at an untagged vertex, and $\alpha$ the number of full paths starting at a tag. For $C=\varnothing$ use $(h,L,\alpha,k)=(1,0,1,1)$ as a boundary convention. The marked-vertex formula gives
$$
      H=h(k_X-h_X)+k h_X+L c_X+(h-\alpha)e_X.                     \tag{2}
$$
Here $k\le h+L$, by splitting at $b$ and separating an empty first slot. Also $0\le\alpha\le h$.

By putting the first site after $a$ and the last before $a$,
$2^{N-2}\le h_X\le2^N$. The upper bound counts all two-slot assignments. Fix the two starting and two ending contacts using the guards. Each remaining site can independently occupy any of three slots. This gives $k_X,c_X\gg3^N$. For $c_X$, put $a$ in the first path and start the second at a tagged guard. For large $N$, $k_X-h_X\gg3^N$. Thus every parameter in the four-number profile is $O(Q)$ even when the order of $C$ is unbounded. We may count $O(Q^8)$ profile pairs. A fixed pair of profiles, roles and orientations gives at most one pair of counts per word.

## Decoupling the first and last contacts

Independently give the sites colors $0,1,2$, each with probability $1/3$. For bit rows $U,V$, write $R(U,V)$ for the probability that colors 1 and 2 appear and their first sites have respectively $U=1$ and $V=1$. Put
$$
  J(U)=\tfrac13\sum_{j=1}^N U_j(2/3)^{j-1},
  \qquad U=\overline u,\quad V=\overline v
$$
where the bar reverses and complements. Write $R_0=R(u,v)=R(v,u)\ge2/9$. The guards give
$$
 k_X=2\cdot3^N R_0 R(U,V)+O(N2^N),\qquad
 c_X=2\cdot3^N R_0 J(U)+O(N2^N).                               \tag{3}
$$
If $a$ is distinguished, the second formula uses $J(V)$.

To see the first formula, put the three colors into the gaps before, between and after the marked vertices in a chosen order. For nonempty gaps, the start tests read the first sites of the last two colors in gap order. The end tests read the last sites of the first two colors. The other order exchanges the roles of the two rows but has the same probabilities. In the split count put $a$ in the first path or the second. In each case its following gap starts at a win by $a$. The other start test uses the first site of the second path, a win by $b$. Only the gap preceding $a$ has an end test. Omitting assignments with an empty gap costs $O(2^N)$.

The error in (3) needs the **entire length** $N$ in the exponential. Separate the initial tests according to the time $i$ by which both tested colors first appear, and similarly separate the final tests by their reversed completion time $j$. If $i+j\le N$ the two events are independent. For larger sums the joint probability at fixed $i$ is bounded by the probability of an unfinished start by $i-1$ and an unfinished end by $N-i$. Those use disjoint sites and cost at most $4(2/3)^{N-1}$. The sum of the corresponding independent products at fixed $i$ satisfies the same bound. Sum over $i$. Missing required colors also cost $O((2/3)^N)$ in probability. This proves (3).

## When a ternary coefficient survives

For two fixed profiles divide the difference in (2) by $2\cdot3^N R_0$. The desired gain of either sign implies
$$
     |A R(U,V)+ B J(U)+ D J(V)|\ll NQ(2/3)^N,                    \tag{4}
$$
where $A$ is the difference of $h$'s and the two $L$'s enter with opposite signs in the appropriate columns. In particular if $A\ne0$ some row can be varied with its $J$ coefficient zero or of the same sign as $A$. If $A=0$ and either other coefficient is nonzero, use its row. Rename the variable row $V$.

Fix $U$. The coefficient of $V_i$ in $R$ is
$\tfrac13(2/3)^{i-1}p_i$, where $p_i$ is the probability of passing the color-1 test given the first color-2 site is $i$. Put $p=\sum_{j=1}^N U_j2^{-j}\ge3/4$. Up to site $i-1$ this conditional experiment uses two equally likely colors, so $|p_i-p|\le2^{1-i}$. Hence for $i\ge8$ the absolute coefficient in (4) is between $0.98$ and $1.02$ times
$$
                \tfrac13(2/3)^{i-1}(|A|p+|D|).
$$
The parenthesis is at least $3/4$. Vary only every second site from 8 through $N-s$. At the first difference the sum of all later absolute coefficients is at most $1.02\sum_{j\ge1}(4/9)^j=0.816$ times that first reference weight. Thus two different settings are separated by $\gg(2/3)^{N-s}$. Taking $s=\lceil\log_{3/2}(NQ)\rceil+O(1)$ forces at most one setting. Fixing the other bits gives precisely $O((NQ)^{\log_{3/2}(2)/2}(\sqrt8)^N)$ words, with the trivial bound if $s$ consumes the interval.

## When all three coefficients vanish

Now $h$ is common and so is $L$. If the distinguished vertex changed, both $L$'s vanish. Every vertex of each nonempty terminal must then be tagged, since any untagged singleton could end the first slot. Thus $k=\alpha=h$ for nonempty terminals and (2) is just $h k_X$. For an empty terminal the same identity is immediate using $H(X+b+C)=k_X$ directly. We can therefore use the same distinguished vertex on both sides in this case.

Keep $b$ distinguished and let $x=\sum_{j=1}^N u_j2^{N-j}$. The coefficient of $v_i$ in $e_X$, for $i<N$, is
$$
      z_i=u_i+\sum_{j<i}2^{i-j-1}u_j
          =\theta 2^{i-1}+O(1),\qquad
      \theta=\sum_j u_j2^{-j}\ge3/4 .
$$
Indeed all sites following $i$ must precede $a$, ending there in a loss by $a$ since $u_N=0$. The path after $a$ finishes at $i$, and can start at any winning site $j\le i$ with the indicated number of intermediate choices.

If the orientation of $ab$ is unchanged, the difference is $\Delta k\,h_X-\Delta\alpha\,e_X$. The first term alone cannot give two for large $N$. Otherwise for fixed $u$ and fixed last bit of $v$, $e_X$ is prescribed. The sum $\sum_{i<N}2^{i-1}v_i$ is then forced into an interval of length $O(N)$, giving only $O(N2^N)$ words.

If the orientation changes, subtract the $b\to a$ board from the $a\to b$ board. The change of $c_X$ is independent of $v$ since it only tests the tag on $a$ in the changed assignments. For fixed $u$, the difference of the $k_X$'s is affine in $v$ by the [adjacent-apex formula (3)](chan-pak-four-letter-quotients.md#the-exact-dyadic-response-and-the-splice-correction). For $1<i<N$ its coefficient is
$$
 1-u_{i-1}+u_{i+1}+\sum_{j>i}2^{j-i-1}(1-u_j)
                 +\sum_{j<i}2^{i-j-1}u_j
 =\eta 2^{N-i}+\theta2^{i-1}+O(1),\qquad
 \eta=\sum_j(1-u_j)2^{j-N-1}\ge3/4.
$$
The two $e_X$'s have the same coefficients $z_i$. After division by $h$ the total coefficient at $v_i$ is therefore $\eta2^{N-i}+O(2^i)$ since $|\Delta\alpha|\le h$. Vary just $v_3,\ldots,v_{\lfloor N/2\rfloor}$. The binary sum of these digits weighted by $2^{N-i}$ is determined to $O(2^{N/2})$, and its spacing is at least $2^{N/2}$. This leaves $O(1)$ settings, completing (1).

**Consequence for a fixed lower construction.** For any fixed finite menu of lower profiles, the upper terminal can still be chosen freely. The guarded lower counts are $\asymp 3^N$ by (2), and a neighbor has the same scale. Summing (1) over possible lengths gives
$$
  O\left((\log T)^{\log_{3/2}(2)/2} T^{\log_3\sqrt8}\right)
$$
lower counts at most $T$ admitting an exact neighbor in this model. The exponent is less than $0.947$.

## An absolute failure with no height bound

**PROVED with a finite certificate.** On the word $33030030303$ the two rows agree. With either choice of distinguished vertex, the two choices for its win bit against the other apex give the following left data.

| tag on other apex | $h_X$ | $k_X$ | $c_X$ | $e_X$ |
|---:|---:|---:|---:|---:|
| 0 | 573 | 19365 | 68985 | 573 |
| 1 | 573 | 19365 | 70671 | 573 |

All entries are multiples of three. Appending a letter 3 adds a sink for the board on the left with both apices. It leaves $h_X,k_X$ unchanged, gives $e_X'=h_X$ and $c_X'=2c_X+h_X$. For the last formula insert the new sink into either slot, with the extra $h_X$ assignments when it alone starts the second. Thus (2) is divisible by three for every terminal on all words $33030030303\,3^m$, $m\ge0$. No pair of such extensions can differ by two. This example has a final 3, outside the $00$ guard in (1).

There is also a guarded example if the direction $a\to b$ and distinguished vertex $b$ are retained. On $33300300$ the same data are $(195,4263,5598,36)$, all divisible by three. Neither example excludes moving the cut, changing the input word, or allowing independent arbitrary terminal contacts to both marked vertices. Unrestricted Chan–Pak remains **OPEN**.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_adaptive_marked_cut.py`. The [checker](../04-computation/experiments/chan_pak_adaptive_marked_cut.py) computes both divisibility examples by path counts on subsets indexed by endpoint. It also tests the $e_X$, $c_X$ and adjacent-apex differences for both orientations on all 85 guarded words with zero to three inner letters. The estimates at arbitrary lengths are analytic.
