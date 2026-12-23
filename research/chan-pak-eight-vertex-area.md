# Four contact edits read the signed area of a square walk

**PROVED with an eight-vertex certificate.** For an arbitrary word $w$ over four letters, write $x_j=(u_j,v_j)$ for the bits of letter $2u_j+v_j$. There is a pair of ordinary tournament constructions with
$$
       H_+(w)-H_-(w)=2-2\mathcal A(w),\qquad
       \mathcal A(w)=\sum_{j=1}^{n-1}\det(x_j,x_{j+1}).            \tag{1}
$$
Both heights are $\Theta(3^n)$ uniformly. The edit changes four arcs in a fixed block. The determinant is over the integers, so $\mathcal A$ measures signed area in half-squares on closing the walk through the origin.

* **All inputs, constant overhead.** Keep both contact bits of every input vertex. Choose the chain order by reversing one prefix and insert two zero sites. This gives $+2$ on every input with $n+15$ vertices. A cut mark consisting of one index and one bit recovers the original word.
* **Fixed order, no recoding.** The exact number of successful words of length $n$ is
  $$
    B_n=\binom{2n}n+\binom{2n}{n-1}+[n\text{ odd}]\binom n{(n-1)/2}
       \ \sim\ \frac{2\cdot4^n}{\sqrt{\pi n}}.                   \tag{2}
  $$
  This is exponentially larger than $3^n$ and a vanishing fraction of all $4^n$ words.
* **Reversible without a mark.** All $4^n$ inputs inject into successful chain words of length $n+\tfrac12\log_4 n+O(1)$. The coefficient is optimal for this fixed pair and one common output length.

These count presentations. Different addresses may give the same integer or isomorphic tournaments. Formula (1) changes the original marked construction and does not preserve the lower height of [the $2H(X)$ pair](chan-pak-remarking-23-and-seven.md#four-choices-per-site-and-the-exact-cost). Both apices now have independent contacts across the cut, outside the [one distinguished vertex obstruction](chan-pak-adaptive-marked-cut.md).

The [alternating endpoint extension](chan-pak-alternating-endpoints.md) gives the response on every ordinary tournament and a different implementation preserving the entire first row in its original order.

## The boards

Use a prefix $D$ on vertices 0 through 7 with outneighbor masks
$$
                  (166,236,248,241,227,64,129,32).
$$
Each entry uses bit zero for vertex zero. This is the cyclic regular five on $0,\ldots,4$ and a directed triangle on $5,6,7$. The five beats the triangle except for the single return $6\to0$. Give apices $a\to b$ the following **win** masks on $D$.

| board | $a$ | $b$ |
|---|---:|---:|
| minus | 106 | 32 |
| plus | 116 | 32 |

The edit flips the incidences with vertices 1,2,3,4. After $D$ put the transitive chain $0\,w\,00$ in word order, with $D$ beating all of it. Letters give the wins of $a,b$. The first zero and last two zeros are fixed. Both boards are strong. All ordinary vertices reach the apices via the final site, $a$ reaches the initial five and hence the rest, and $b$ reaches the chain and thence $a$.

The empty word gives $(34937,34939)$ and $222$ gives the twin primes $(627377,627379)$. The reflected square walks $231$ and $132$ give gains $-2$ and $6$. Their letter multiplicities and plain XOR agree.

## Why one edge of the walk survives

Split a Hamilton path into three slots in either apex order $\alpha,\beta$. Enforce the starts of slots one and two when present, numbering slots from zero. Retain three state indices as in the [seven-vertex transfer](chan-pak-two-apex-prefix-transport.md#a-constant-contribution-that-survives-the-ternary-expansion).

* $r=0,1$ records whether slot zero ends at a win of $\alpha$, with empty counted as zero.
* $s=0,1,2$ means slot one is empty, ends at a loss of $\beta$, or ends at a win of $\beta$.
* $t=0,1$ records use of slot two.

Index a state by $6r+2s+t$ in each order, $a,b$ first. For a site with wins $p,q$ in that order its three possible slots send the state respectively to $(p,s,t)$, $(r,1+q,t)$ if $s>0$ or $p=1$, and $(r,s,1)$ if $t=1$ or $q=1$. Call this transition $M_i$ for letter $i$. Acceptance $f$ sums indices 0 to 3 in the first order and 2,3 in the second.

**FINITE-EXACT lemma.** Through the fixed initial zero, half the difference of the two state rows is
$$
 d=(0,1,1,2,-1,0,0,-1,0,-2,0,0\mid
         0,-1,-1,-2,1,2,0,1,0,0,0,0).
$$
For the finite enumeration, partition $D$ into three ordered paths, allowing empty paths. A subset DP for paths by first and last vertex supplies each slot with its multiplicity. Test the two starts, add the multiplicity to the indexed state and apply $M_0$. Both individual rows have positive entry at index 3. Hence each of the $n$ sites may go to any of three slots independently, followed by the two fixed zeros in slots zero and one, respectively. This proves the lower height bound. The upper bound counts at most three choices per new site per prefix arrangement.

One has $df=1$ and $d M_i f=1-\det(i,3)$, identifying each letter with its vector. For each of the sixteen pairs put $z=(d M_i-d)M_j$. Its support in either order lies in indices $3,5,9,11$, where both starts are present. Write its two tables in that order as
$$
        \begin{pmatrix}a&b\\c&e\end{pmatrix},\qquad
        \begin{pmatrix}f_0&g\\h&k\end{pmatrix}.
$$
Direct substitution gives
$$
 a+b+c+e=f_0+g+h+k=0,\qquad
 a+b+f_0+h=a+c+f_0+g=0,\qquad a+f_0=-\det(i,j).
$$
These identities are checked exhaustively below. The last expression is the output for **any** continuation. Indeed using both initial slots kills the difference by the table totals. Using just one kills it by exchanging slots zero and one between opposite apex orders, by the crossed marginal sums. Only the assignment entirely in the last slot survives. Thus inserting $i$ before $j$ at the start of the variable word contributes $-\det(i,j)$ to the half-gain. Telescope over $w00$. The last letter is zero and every determinant involving it vanishes. This proves (1).

## Two zero sites suffice for every input

Let $d_j=\det(x_j,x_{j+1})$ for $1\le j<n$, with $d_0=d_n=0$. For $0\le i\le n$ consider
$$
             x_i\cdots x_1\ \ 00\ \ x_{i+1}\cdots x_n .
$$
Its area is $a_i=\sum_{j>i}d_j-\sum_{j<i}d_j$. Thus $a_0=\mathcal A(w)$, $a_n=-\mathcal A(w)$ and $a_{i+1}-a_i=-d_i-d_{i+1}$. Scan until zero is reached or crossed. Each step has magnitude at most two. If zero is skipped, the consecutive values are $1,-1$ or $-1,1$. Then $d_i=d_{i+1}=a_i$. Use
$$
             x_i\cdots x_1\ \ 0\ x_{i+1}\ 0\ \ x_{i+2}\cdots x_n
$$
instead. Its area is $a_i-d_{i+1}=0$. This includes all widths, using the first construction for an empty word.

The two boards use **exactly the same** new chain. Order selection precedes the four flips. Deleting the two zeros at the marked positions and reversing the prefix recovers the input. If positional order matters more than literal contacts, swapping the two bits at every site of that prefix gives exactly the same sign change without reversing the order. It is a reflection of the square.

More generally any even gain $2m$ is possible by separating the balanced word from an extra walk by a zero and adding area $1-m$. The walk $231$ has area two and $23$ has area one. Use zeros between copies, reversing the walks for negative area. This costs $O(1+|m|)$ sites, as compared with [logarithmic cost for multiples of six](chan-pak-terminal-guard-interpolation.md#all-multiples-of-six-and-a-permanent-obstruction).

## The Nim bits and the exact price of reversibility

In counterclockwise order the four letters are $0,2,3,1$. The position in that cycle is the two-bit number
$$
                  \theta(u,v)=2v+(u\mathbin{\mathrm{XOR}}v).
$$
For each step read the difference of these positions modulo four as $0,+1,0,-1$ on residues $0,1,2,3$. The two zero readings mean stay and move to the opposite corner. This distinction is the extra bit needed for inversion. On a closed walk the sum of the readings is twice $\mathcal A$. Indeed replacing each vector $x$ by $2x-(1,1)$ multiplies the closed determinant sum by four and each new edge determinant is twice its reading. The original determinant sum is unchanged by adding the edges to and from the origin.

Start at corner zero, take the $n$ freely chosen steps, then close to zero. At every site the four steps are independent choices. Before closing, the counts by total reading $s$ are the coefficients of
$$
              (z+2+z^{-1})^n=z^{-n}(1+z)^{2n}.
$$
For $s=0$ the endpoint has even position, so closing contributes zero. For $s=\pm1$ exactly half the words having a zero reading close correctly, by toggling the first such step between the two zero types. Without zero readings the final position is $s\bmod4$ and all those words work. There are $\binom{n}{(n-1)/2}$ such words at each sign for odd $n$ and none for even $n$. No other $s$ works. This gives (2), including $B_0=1$ with the out-of-range term zero.

For a reversible encoding take the least $m$ with $B_m\ge4^n$. Regard the input as a base-four integer and use the successful word at that zero-based lexicographic index among words of length $m$. The same binomial count computes each subtree size. From current angle $a$, partial sum $s$ and $l$ sites remaining, for each final sum $r=0,\pm1$ set $d=r-s$. Start with $\binom{2l}{l+d}$. At $r=\pm1$ subtract the words with no zero step, halve, and restore the subtracted count only if $a+d\equiv r\bmod4$. The no-zero count is $\binom l{(l+d)/2}$, zero for invalid indices. This produces both ranking and unranking without enumerating exponentially many words. Equation (2) gives $m=n+\frac12\log_4 n+O(1)$ and heights $O(3^n n^{(\log_4 3)/2})$. Fewer than $m$ sites cannot give this injection at a common length.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_eight_vertex_area.py`. The [checker](../04-computation/experiments/chan_pak_eight_vertex_area.py) verifies the sixteen identities, all balances and inverses through length seven, the transfer heights through length five, and four direct adjacency tests including trial division of the twin primes. The first eight $B_n$ are $1,4,10,38,126,472,1716,6470$.

**OPEN.** The construction makes the difference exactly two at a ternary height scale. The lower count is not prescribed. Even a reversible choice of the successful word need not recover its index from the lower count. In particular this does not prove Chan–Pak.
