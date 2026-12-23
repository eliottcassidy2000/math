# The hidden fourth as an alternating sum over path endpoints

**PROVED with a finite block certificate.** The [area switch](chan-pak-eight-vertex-area.md) extends from a word to **every ordinary tournament** $X$. On an appropriate marking it replaces the gain $2H(X)$ of [the old cut](chan-pak-remarking-23-and-seven.md#the-four-integers-to-keep) by twice the number of paths ending at one specified vertex. A single endpoint of weight one cancels exactly $2(H(X)-1)$ in the gain. This changes the boards. It does not keep the original lower count.

Three consequences give different tests for the missing ordinary height.

* Restoring the independent second row converts the endpoint selector **exactly** into the [diagonal interaction](chan-pak-terminal-scale-dichotomy.md). This identifies the geometric area and the simultaneous Nim flips by changing which vertex is the apex.
* All $4^n$ inputs now work at $\Theta(3^n)$ height **in their original order**, with the entire first contact row unchanged. Complement one prefix of the second row and add a bounded number of sites. For every fixed first row the exact number of successful second rows is at least $c\,2^n/\sqrt{n+1}$. The square-root cost is sharp.
* A second switch on the opposite end cancels the dependence on **both unchanged rows**. The resulting uniform gain is 96. Both outputs are multiples of three. This matching of the two ends does not give gain two.

## An alternating endpoint matrix

Write $h=H(X)$, including $H(\varnothing)=1$. Give the vertices win-bit columns $x_i=(a_i,b_i)$ of the two apices. Let $F,E$ be the sums of $x_i$ over the first and last vertices of full paths respectively. Define
$$
 M_{ij}=\sum_{P:i\leadsto j}(-1)^{|P|} H(X\setminus P),\qquad
 \mathcal A(X)=\sum_{i,j} M_{ij}\det(x_i,x_j),
$$
using nonempty simple directed paths and counting vertices in $|P|$. Put
$$
 \Psi(X)=\mathcal A(X)+E_a-E_b,\qquad G(X)=h-\Psi(X).
$$
On a chain $M$ has minus ones on the diagonal and ones immediately above it. All longer spans vanish by summing over subsets of intermediate sites. Thus $\mathcal A$ extends the word area literally.

**Switch law.** Use the eight ordinary sites and the initial zero from the [area pair](chan-pak-eight-vertex-area.md#the-boards) as a left block $P_\pm$, then append $X$ with all ordinary cross arcs forward. No final zeros are required. With the two apices in place,
$$
                H(P_+ X)-H(P_- X)=2G(X).                       \tag{1}
$$
Here and below displayed products of blocks identify the same two named apices. In particular set $b=0$ and let $a$ beat every vertex except $c$ in $X$. Then $\mathcal A=0$ and $G(X)$ is exactly the ending weight of $c$. This works on arbitrary ordinary $X$, with no primality or transitivity requirement.

**Proof.** Use the loss masks $A=\mathbf 1-a,\ B=\mathbf 1-b$ and [terminal readings (1) and (2)](chan-pak-terminal-guard-interpolation.md#path-readings). Contracting the half-difference of the prefix states with the terminal column gives
$$
             z_{BA}-z_{AB}+v_A-v_B+r_{BA}-r_{AB}.               \tag{2}
$$
This finite calculation uses only the two constant state rows. The checker evaluates the seventeen formal coordinate vectors.

Work with commuting square-zero variables, diagonal variable matrix $Z$, ordinary adjacency $C$, and path matrix $N=(I-ZC)^{-1} Z$. Write $U=1+\mathbf1^\top N\mathbf1$ and $J=\mathbf1\mathbf1^\top$. The tournament identity $C+C^\top=J-I$ gives
$$
                U N(-Z)^\top=-U N+N J N .                       \tag{3}
$$
Indeed $N(-Z)^\top=-(I+ZC^\top)^{-1} Z$. The diagonal correction $-Z$ in the inverse disappears against the next $Z$ since $Z^2=0$. Inverting the remaining rank-one update of $I-ZC$ gives (3), also by multiplication. Extracting the full monomial of $U N(-Z)$ gives $M$. The row and column sums are minus the numbers of full paths respectively **ending** and **starting** there, by multiplying (3) by the all-ones vector on either side.

Contract (3) with the two loss masks, using $e_{AB}=1$. Expression (2) becomes
$$
          h+v_A-v_B+B^\top M A-A^\top M B.
$$
Expanding the complements and using the row and column sums gives $h+E_b-E_a-\mathcal A(X)$. This proves (1).

## Moving an apex through the cut

Start with a chain and a vertex $c$ beating sites flagged by $u_i$. Call the resulting ordinary tournament $Y$. A second bit $v_i$ gives the wins of $b$ against the chain. Let $b$ lose to $c$, and let $a$ beat the chain but lose to $c$. Insert a singleton $s$ immediately before $Y$, beating $Y$, with win bits $(1,0)$. Use $X=sY$ in (1).

For **any** $Y$ in this setup, writing $b$ also for its win mask and $e_c$ for a unit vector, substitution of $a=\mathbf1-e_c$ gives
$$
 G(sY)=\#\{\text{full paths of }Y\text{ ending at }c\}
                    + e_c^\top (M_Y-M_Y^\top)b .               \tag{4}
$$
Indeed the new singleton adds $F_b(Y)$ to the area, canceling the first-vertex term from expanding $a$. This follows either by the join formula below or by summing all paths starting at $s$.

For the chain with $c$ adjoined, paths from $c$ to site $j$ leave a chain unused. Summing their intermediate subsets gives $M_{cj}=u_j-u_{j-1}$ with $u_0=0$. Reversing the calculation gives $M_{jc}=u_{j+1}-u_j$ with $u_{m+1}=1$ at length $m$. If the last site has letter zero, the ending weight at $c$ is exactly one and the spurious right boundary is multiplied by $v_m=0$. Consequently for chain $2010\,w\,00$ (letter $2u_i+v_i$),
$$
          G(sY)=1+J(w),\qquad
 J(w)=\sum_{i=0}^n (u_{i+1}-u_i)(v_{i+1}-v_i),                 \tag{5}
$$
where **both** rows of $w$ have zero boundary values. This is summation by parts. The fixed sites add no simultaneous change. Removing the second row gives the exact endpoint selector. Restoring it introduces a signed nearest-neighbor error, not a full copy of $H(Y)$.

In particular the two boards at $w=\varnothing$ have counts $11298539,11298541$. The interval containing the heights remains between positive constant multiples of $3^n$. Reinterpret $c,b$ as the two apices, and include $a$ in the ordinary prefix, which beats the entire chain. Hence at most three slots are available per site. For the lower bound take a path through that ordinary prefix, then the chain in three slots separated by $c,b$ in order. Put the initial 2 and the following 0 in slot one, the 1 and the following 0 in slot two, indexing from zero. Slot zero ends in a vertex beating $c$ by choosing the prefix path to end at $s$ (all other prefix vertices beat $s$). After placing all free sites arbitrarily, assign the final zeros to close slots zero and one in place of the earlier ends. Thus all $3^n$ assignments work.

## Keeping the whole first row

These repairs work for both (5) and the [smaller diagonal boards](chan-pak-terminal-scale-dichotomy.md#the-second-construction). Write
$$
    k_i=2u_i-u_{i-1}-u_{i+1},\qquad J=\sum_i k_i v_i .
$$

**Fixed overhead with a mark.** Pad $w$ by a zero letter on each side. On the padded word $\sum_i k_i=0$. Complement a growing prefix of the second row. The sum moves from $J$ to $-J$ in steps of magnitude at most two. Stop at $s=0,1$ or $-1$. Append a control block with first row $0110$. Give it second row $0000$ if $s=0$, $1000$ if $s=1$, and $0100$ if $s=-1$. The block contributes $-s$ and the joining edge has constant first bit. This gives exactly two with six added sites. The original letters remain in order. Knowing the prefix length suffices to invert. At no point is the first input bit at any site changed.

**Sharp count without editing.** Fix **any** first row of length $n\ge1$. Let $p,q$ count indices with $|k_i|=1,2$, put $m=p+q$, and take $d=u_1+u_n$. The total number of changes of $u$, including the two zero boundaries, is $M=\sum_{k_i>0}k_i$. In particular $M$ is even and $2M= p+2q+d$. The exact number of successful second rows is
$$
 B(u)=2^{n-m}[z^M]\,(1+z)^p(1+z^2)^q,\qquad
 \min_u B(u)=\binom{n-1}{\lfloor(n-1)/2\rfloor}.               \tag{6}
$$
Indeed $\sum_i |k_i|(u_i\mathbin{\rm XOR}v_i)=M-J$. This is where ordinary weighted addition after the Nim step is necessary.

For the minimum take $p>0$ first. Set aside one weight one to handle parity. When $j$ of the remaining $p-1$ ones are chosen, the number of twos needed is
$$
 x=\lfloor(M-j)/2\rfloor .
$$
Compare this with $y=\lfloor m/2\rfloor-j$. In fact $\binom qx\ge\binom qy$ with invalid indices interpreted as zero. To see this, write $K=\lfloor m/2\rfloor$, so $x=\lfloor(y+M-K)/2\rfloor$ and
$$
                 0\le M-K-q/2=(d+(m\bmod 2))/2\le 3/2 .
$$
Thus $|x-q/2|\le |y-q/2|/2+3/4$. The two distances differ by an integer, so $x$ is at least as close to the center. Summing against $\binom{p-1}j$ gives at least $\binom{m-1}{\lfloor m/2\rfloor}$ by Vandermonde. The $n-m$ free bits bring this up to at least the claimed bound, since increasing the top index of a central binomial coefficient by one at most doubles it. When $p=0$, $M/2=\lceil q/2\rceil$ and the central binomial estimate is immediate, including $q=0$.

For even $n$ take the alternating row starting with 1. Then $p=1,q=n-1,M=n$. For odd $n\ge3$ take the alternating row starting with 0, with $p=2,q=n-2,M=n-1$. Both give equality by direct substitution. For $n=1$ take $u=1$. This also proves $B(u)\asymp 2^n/\sqrt{1+m}$ uniformly. The upper bound follows by conditioning on everything except the more numerous nonzero weight class and using its largest binomial coefficient.

**Reversible without a mark.** Extend $u$ by $t$ zeros. Use the original second row as a binary index in the successful second rows of the extended first row. The coefficient in (6) on the remaining positions counts each branch after subtracting the assigned weights. This gives ranking and unranking in polynomial time. The least $t$ with $\binom{n+t-1}{\lfloor(n+t-1)/2\rfloor}\ge2^n$ suffices. Thus $t=\frac12\log_2 n+O(1)$, sharp to an additive constant when the new first row must be fixed given $u$ and extend it. In fact on an alternating input at least $n-1$ nonzero coefficients persist under every extension. The upper bound on $B$ then forces the same cost. The price is larger than [joint coding](chan-pak-eight-vertex-area.md#the-nim-bits-and-the-exact-price-of-reversibility) since only the new second-row positions carry extra information.

## A two-ended cancellation and its cost

For marked ordinary blocks $X,Y$ with arcs forward, splitting the alternating paths at the cut gives
$$
 \mathcal A(XY)=h_Y\mathcal A(X)+h_X\mathcal A(Y)+\det(E(X),F(Y)).
$$
Indeed the two diagonal pieces of the matrix scale by the other ordinary height. In the crossing piece the sign factors and the two negative endpoint sums multiply. In particular if the first vertex of every full path in $Y$ is beaten by both apices, then
$$
                    G(XY)=h_X G(Y)-h_Y\Psi(X).                  \tag{7}
$$
Let $X^*$ take the converse and exchange apex names. Then $M$ transposes, the two win bits become $(1-b,1-a)$, and $\Psi(X^*)=\Psi(X)$. Explicitly the area acquires $E_a-E_b-F_a+F_b$, while the new ending difference is $F_a-F_b$.

Take $Q_\pm$ to be the same prefix as $P_\pm$ except that the two win masks on the eight sites are $(32,116)$ for minus and $(32,106)$ for plus. The apex edge remains $a\to b$. The same finite contraction (2) holds for this pair. The readings on the four reversed blocks are

| block | $h$ | $F$ | $G$ |
|---|---:|---|---:|
| $P_-^*$ |105|$(105,105)$|125|
| $P_+^*$ |105|$(105,105)$|133|
| $Q_-^*$ |105|$(105,105)$|77|
| $Q_+^*$ |105|$(105,105)$|85|

Consequently for **every** two-marked ordinary $X$,
$$
             H(P_- X Q_+^*)-H(P_+ X Q_-^*)=96h_X .              \tag{8}
$$
Compare each side to $P_-XQ_-^*$. After converse the first half-change is $125h_X-105\Psi(X^*)$ and the second is $77h_X-105\Psi(X)$. The two errors cancel identically. The four combinations relative to the common base have half-changes
$$
 0,\quad 125h_X-105\Psi(X),\quad77h_X-105\Psi(X),\quad
 210h_X-210\Psi(X).
$$
In particular the two crossed boards give universal gain 96 on a chain. Both are divisible by three for every chain word. To certify this last statement, start at each prefix row modulo three, close under the four transition matrices, and evaluate the opposite terminal column throughout. The two closures have sizes 324 and 18. Both read zero. This demonstrates the difference between canceling every free-site term and obtaining the desired integer constant.

## Reproduction and boundary

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_alternating_endpoints.py`. The [checker](../04-computation/experiments/chan_pak_alternating_endpoints.py) verifies both formal contractions, the reversed-block table and the modulo-three closures. It compares (1) and (8) on all words through length three, also with a fixed marked directed triangle appended. It checks (5) through length four, and the prefix repair, inversion and conditional counting on every word through length seven. The minima for lengths 1 through 7 are $1,1,2,3,6,10,20$.

**OPEN.** The conditional count preserves a named row, so any construction that already prescribes that row can keep it while obtaining gain two. The [guarded height windows](chan-pak-guarded-height-windows.md) separate exponentially many actual lower heights for every such row and place them near an arbitrary target. The equality needed in Chan–Pak still concerns one specified ordinary integer. The [signed dyadic bands](chan-pak-signed-dyadic-trees.md) and independent [fixed-slope runs](chan-pak-fixed-slope-runs.md) enforce this equality only for restricted targets. Neither inverting a word nor balancing (5) inverts the height.
