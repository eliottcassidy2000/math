# One common induced product for a height and its septuple

**PROVED with explicit finite seeds.** Let $U$ be any finite nonempty tournament, $h=H(U)$ its number of directed Hamiltonian paths, and $z=Z(U)$ its number of ordered covers by two paths, either of which may be empty. Put
$$N=37931h+43031z.$$
There are two one-arc reversals between strong tournaments with height pairs
$$N+14h\longrightarrow N,\qquad 7N+14h\longrightarrow7N.$$
In **all four** tournaments the same two rooted isomorphism types occur as disjoint induced subtournaments. They are a fixed four-site tournament with two paths starting at its mark and $B\to U$, where the fixed six-site tournament $B$ has seven paths starting at its mark. Their marked product is exactly the loss. The input $U$ and the two certified factor boards survive both edits. The two hosts have orders $|U|+16$ and $|U|+17$.

A second pair works for every $U$ with $N=7143h+22118z$ and common marked product $2\cdot10h$. These coefficients permit a prime-to-prime drop paired with a septuple-of-prime to septuple-of-prime drop. The first pair has an exact obstruction modulo three to that stronger arithmetic pattern. The construction does not establish infinitely many prime values. For the unrestricted existence question, five is a counterexample even for reducible hosts, because disjoint induced marked factors at height five cannot supply an attainable drop. Whether every prime $p\ge11$ admits the required common marked drop onto $p$ and $7p$ remains open.

## Why only two readings of the input suffice

For a rooted tournament write $S_r,E_r$ for spanning-path counts starting and ending at $r$. Let $R_r,R'_r$ count two-path covers with a distinguished path starting or ending at $r$, respectively, and an optional second path. Thus $Z(U)=\sum_{I\subseteq U}H(I)H(U-I)$ with $H(\varnothing)=1$. Both $H$ and $Z$ multiply on ordinal sums $G\to U$, since paths in each slot concatenate in component order.

Take two strong donors $K_+,K_-$ differing at one internal arc, rooted at $j$, with common $H=a$, common $R_j=b$ and ending counts $e-\delta,e$, respectively. For a right board $W$ rooted at $r$, reverse the sole interface arc $j\to r$ in the ordinal sum $K\to W$. The lower height is $aH(W)+bR'_r(W)-eS_r(W)$ and the decrease from $K_+$ to $K_-$ is $\delta S_r(W)$. Paths traversing the reversed interface split into independent marked two-path covers. The forbidden forward traversal removes $E_jS_r$ from the unmodified ordinal sum. [Marked one-arc join](../chanpak_marked_product_switch_20261202/ONE-ARC.md)

Fix a prefix $V$ rooted at $r$ with $s=S_r(V)>0$, and put $D=V-r$, $A=\sum_{r\to i,\,i\in D}R_i(D)$. Form $V\to U\to t$ with $V\to t$, then reverse $r\to t$ to $t\to r$ to form $W$. The fixed guard $t$ supplies the second reading of the arbitrary tournament $U$. With $h=H(U)$ and $z=Z(U)$,
$$
\begin{aligned}
H(W)&=H(V)h+[A+H(D)]z,\\
R'_r(W)&=R'_r(V)h+Z(D)z,\\
S_r(W)&=s h .
\end{aligned}
$$

For the first identity consider the position of $t$ in a spanning path. A path ending at $t$ traverses $V$ then $U$, giving $H(V)h$. Otherwise $t$ must immediately precede $r$. Before and after $t,r$ there are two ordered paths on $D\to U$, whose slots may be empty. If the second contains some of $D$, it must start at a neighbor $i$ beaten by $r$, giving $A$ choices in $D$ and $z$ in $U$. If it contains none of $D$, the first slot traverses all $D$ and the two $U$ slots are arbitrary, giving $H(D)z$. In either case the first slot can end at $t$, or be empty. For $R'_r(W)$, if the distinguished path uses $t$ it ends in $t,r$ and the two slots split $D\to U$ in $Z(D)z$ ways. Otherwise $t$ ends the other slot, all of $U$ belongs to that slot, and the contribution is $R'_r(V)h$. For $S_r(W)$, starting at $r$ forces $t$ to end the path and gives $s h$. The path counted by $s$ lets $r$ reach every prefix vertex, every prefix vertex reaches $t$ through $U$, and $t$ reaches $r$. This proves that $W$ is strong for every $U$. The strong donors and $W$ have interface arcs in both directions, so the four outputs are strong.

Thus a whole construction has lower count $Ph+Qz$ and loss $Gh$, with the constants
$$P=aH(V)+bR'_r(V)-es,\quad Q=a[A+H(D)]+bZ(D),\quad G=\delta s.$$
Matching $(P,Q,G)$ to $(7P,7Q,G)$ is sufficient for the exact septuple transfer on every payload. The [earlier marked tail](../chanpak_absolute_entropy_27_31_33/TAIL.md) fits prescribed heights by choosing an individual binary word. Here the input may have arbitrary strongly connected components, and the coefficient match holds before that input is chosen.

## Finite witnesses

Rows encode outgoing neighbors as bitmasks on zero-based vertices. In the [replay](marked_check.py), each of the following four upper donors, its single edited arc, and the complete prefix rows are explicit. The prefix root is its last vertex.

| Lower form | $(a,b,e,\delta)$ | $(H(V),R'_r(V),s)$ | $(H(D),Z(D),A)$ | $(P,Q,G)$ |
|---|---|---|---|---|
| First | $(33,34,16,2)$ | $(173,951,7)$ | $(73,1088,110)$ | $(37931,43031,14)$ |
| Its septuple | $(287,385,71,2)$ | $(177,559,7)$ | $(29,640,162)$ | $(265517,301217,14)$ |
| Second | $(29,31,11,2)$ | $(109,132,10)$ | $(13,416,305)$ | $(7143,22118,20)$ |
| Its septuple | $(371,456,84,2)$ | $(51,70,10)$ | $(17,224,125)$ | $(50001,154826,20)$ |

The first pair has identical induced marked factors as follows. Host labels run consecutively through $K,V,U,t$. The four-site board has rows $(2,4,9,3)$, marked at site 3. Its embeddings, in row order, are $(2,3,0,1)$ and $(4,0,1,2)$. The fixed board $B$ has rows $(2,12,17,53,3,23)$, marked at site 5. Its embeddings are $(9,14,8,6,13,7)$ and $(13,8,12,9,15,11)$. All six selected vertices beat $U$. Each induced board omits at least one end of the edited arc, and the two embeddings in each host are disjoint. In the second pair the factor 2 has an unchanged four-site witness in each donor. The right marked start on each $W$ equals $10h$.

**FINITE-EXACT examples.** The first pair on payload $(38,60,24,49,33,4)$ has $(h,z)=(29,320)$ and $N=14{,}869{,}919$ prime, with loss 406. The second pair gives $N=184{,}087$ prime with loss 20 on the transitive three-site payload. For both upper endpoints to retain the corresponding arithmetic types, take the ordinal sum of payloads $(2,12,9,1)$, $(78,28,120,112,33,67,18)$, and a singleton. Their $(h,z)$ readings are $(5,32),(133,1628),(1,2)$, giving $(665,104192)$. At $p=2{,}309{,}268{,}751$ the second pair reads
$$
2{,}309{,}282{,}051\longrightarrow 2{,}309{,}268{,}751,\qquad
7\cdot2{,}309{,}270{,}651\longrightarrow7\cdot2{,}309{,}268{,}751 .
$$
All three displayed prime factors pass exact trial division. Each physical arc costs $13{,}300=2\cdot6{,}650$.

The order parity explains a difference between the forms. For $n=|U|$ we have $z\equiv(-1)^n h\pmod3$. Indeed, a packing of $k$ disjoint odd directed cycles covering $m$ sites contributes $2^k$ to $h$. For $z$, each occupied cycle must choose one of two slots, and so must each of the $n-m$ uncovered vertices, multiplying that contribution by $2^{k+n-m}\equiv(-1)^n\pmod3$. Here $m\equiv k\pmod2$. In the first form $P\equiv Q\equiv2\pmod3$, so a prime $p>3$ forces $n$ even and $p\equiv h\pmod3$. Both upper heights $p+14h$ and $7p+14h$ are then multiples of three. The second form has $P\equiv0$, $Q\equiv2$ and its example above has $n=12$. [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md) · [Grinberg and Stanley](https://arxiv.org/abs/2307.05569)

## Exact inverse and the cost of a bounded loss

Within either pair a prime target $p$ has both required strong neighbors exactly when some $U$ satisfies the **single** equation $p=Ph+Qz$. The registers satisfy $z\ge2^n$ since every induced tournament has a spanning path, and $z\ge(n+1)h$ since the $n+1$ cuts of each spanning path give distinct ordered two-path covers. The first inequality bounds $n$ by $\lfloor\log_2((p-P)/Q)\rfloor$ when the right side is defined. Since $z$ is even by slot exchange, $\gcd(P,2Q)=1$ gives $h\equiv P^{-1}p\pmod{2Q}$. Also $\gcd(h,z)=1$ is necessary at a prime, since $p>h,z$. These are finite tests for this construction.

More sharply, at any fixed positive loss $Gh$, its exact set of lower counts is a finite union of sequences
$$Ph+Qz_0\,2^j.$$
Indeed, delete all singleton strong components of $U$. The remaining core has the same $h$ by ordinal multiplicativity. It has at most $3\log_3 h$ vertices by the strong-component floor, hence finitely many possible $z_0$. Each singleton contributes a factor 2 to $z$, and every number of singleton insertions occurs. For $h=1$ the core is empty, $z_0=1$, and $j\ge1$. For realizable $h>1$ we have $j\ge0$. This proves an $O_{h,P,Q}(\log X)$ upper bound on the number of distinct targets through $X$ at fixed loss. A finite collection of such pairs with bounded losses reaches a zero-density subset of the primes, even though every one of its realizations transfers exactly to seven times its value. [Singleton-free order bound](../session149_tournament_spectrum_20261103/decision/DECISION.md) · [Busch's strong-tournament path minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)

This obstruction tolerates growing losses. For $h\le D$, put $M=\lfloor3\log_3 D\rfloor$. All cores together have at most $\sum_{m=0}^M2^{\binom m2}$ labeled representatives, each giving $O(1+\log X)$ heights through $X$. Consequently for every $0<c<\sqrt{2}\log(3)/(3\sqrt{\log2})$, only a relative-density-zero set of primes through $X$ can use $h\le\exp(c\sqrt{\log X})$ in any fixed finite collection with positive $P,Q,G$. The count is $X^{9c^2\log2/(2\log^2 3)+o(1)}$ and the exponent is strictly below one. This lower bound on the loss for almost all primes is specific to a finite collection of these two-register substitutions. The small-prime obstruction below rules out a universal assertion even with reducible hosts. Existence for every prime $p\ge11$, or even for all sufficiently large primes, remains open.

Run `python3 -B marked_check.py --literal` from this directory. It verifies the four fixed signatures, the rooted embeddings, the three prime examples and the direct height counts of all eight full singleton-payload hosts. Independent guarded-receiver checks cover every labeled payload through order three, and the modulo-three identity is checked on all labeled tournaments through order five.

## A Fermat progression forces growing loss in the two-register construction

**PROVED.** Fix positive $P,Q,G$ and $q\in\{1,7\}$ with $P>q$. If the substitution $Ph+Qz$ reaches $q(2^k+1)$, its physical loss satisfies
$$Gh\ \gg_{P,Q,G,q}\ 2^{\,k/(2+3\log_3 2)}.$$
Thus even an arbitrarily chosen input at each exponent cannot give an infinite constant-loss progression in either of the two coefficient pairs above.

Write $z=2^j z_0$ after deleting $j$ singleton strong components. For a fixed vertex subset $I$ of the remaining $n_0$-site core, any pair of spanning paths on $I$ and its complement can be merged canonically. Compare their current first vertices, append the one beating the other, and continue. The appended vertex points to either possible next vertex, and restricting the merged path to the two subsets recovers the inputs. Hence $H(I)H(I^c)\le h$ and $z_0\le2^{n_0}h\le h^{1+3\log_3 2}$. If $Ph-q\ge2^k$, the conclusion follows from that stronger lower bound on $h$. Otherwise $0<Ph-q<2^k$. From $Q2^j z_0=q2^k-(Ph-q)$ its 2-adic valuation is $v_2(Ph-q)$, so $2^j\le Ph-q$. Consequently $q(2^k+1)\le Ph+PQh^{2+3\log_3 2}$.

## A fixed periodic binary tail cannot reach infinitely many Fermat targets in the earlier bank

**PROVED with a finite coefficient check.** In the entire earlier 26-donor, 52,570-seed bank, fix $q=1$ or $7$. The canonical binary tail words that land on $q(2^k+1)$ contain no infinite regular language. In fact each sequence of tails given by a fixed prefix, arbitrarily many copies of a fixed nonempty word, and a fixed suffix hits only finitely many such heights. The exponent $k$ may vary freely. This applies separately to each target, hence precludes generating both by this kind of repeated tail at common loss. It leaves open nonregular choices of words and other donors. [Binary tail law and bank definition](../chanpak_absolute_entropy_27_31_33/TAIL.md)

Take the tail law $P(Y)=P_0+\beta Y+\alpha F(Y)+\gamma(Y\bmod2)$, where $F(2t+1)=F(t)$ and $F(2t)=F(t)+t+(t\bmod2)$. First suppose the repeated $m$-bit word $w$ contains both digits. After $l$ copies, the height is exactly $C2^{ml}+Ll+E$ for $l\ge1$, with $L>0$. To see the sign, write the periodic digits in reading order $b_i$, and let $x_i=0.b_{i+1}b_{i+2}\cdots$ in binary on the infinite periodic extension. If the initial prefix has integer value $t_0$ and $t_i$ is its value after the next $i$ digits, then $t_i=2^i(t_0+x_0)-x_i$. Each appended zero increases $F$ by $t_i+(t_i\bmod2)$, while an appended one costs zero. The exponential contributions sum geometrically over complete periods. The remaining increment per period is
$$\sum_{i:\ b_{i+1}=0}(b_i-x_i).$$
The initial prefix parity affects one term by a fixed constant. In each cyclic run of $r$ zeros the sum of the preceding digits is one, and the sum of the $x_i$ is at most $\sum_{j=1}^r2^{-j}<1$. The displayed increment is strictly positive. Appending a fixed suffix adds a fixed affine function of $t_{ml}$ to $F$, with a parity correction constant for $l\ge1$. Thus the full height has the asserted positive drift $L$ since $\alpha>0$. Infinitely many exact targets would give $2^{k-ml}\to C/q>0$ along those hits. The powers of two are discrete near that limit, so their exponents eventually differ by a constant, contradicting $L>0$.

It remains to treat a repeated single digit, since an all-zero or all-one block only restricts the run length to multiples of $m$. Let the fixed suffix have $v$ bits, integer value $u$ and $D=2^v$. Put $c=D-1-\operatorname{rev}_v(u)$, reversing exactly $v$ bits. Expanding the recurrence gives $F(Dt+u)=F(t)+ct+F(u)+[v>0,\,u<D/2](t\bmod2)$. For a growing run of ones the leading coefficient of the height is a positive integer times $D\beta+\alpha c$. For growing zeros it is a positive integer times $D\beta+\alpha(c+1)$, provided the height grows. Infinite hits force the odd part of this bracket to divide $q$. Since $\beta>7$ throughout the bank, the bracket is larger than $qD$ and hence divisible by $D$. The coefficient $\alpha=aH(V-r)$ is odd by Rédei parity. Thus $D\mid c$ in the first case and $D\mid(c+1)$ in the second. The suffix consists entirely of the repeated digit and can be absorbed into its run.

For the resulting pure suffix write the tail integer as $d2^b$ or $d2^b-1$, with $d$ odd and fixed. The complete necessary and sufficient tests, allowing an integer shift of the growing exponent, are

| Repeated digit | Required odd part | Required intercept |
|---|---|---|
| Zero | $d\operatorname{odd}(\beta+\alpha)=q$ | $P_0+\alpha(F(d)-d+1)=q$ |
| One | $d\operatorname{odd}(\beta)=q$ | $P_0-\beta+\gamma+\alpha F(d-1)=q$ |

For $q=1,7$ the full bank has respectively 27 and 71 slope-compatible rows counted with multiplicity over seeds and donor signatures. Zero satisfy the intercept in either case. The 23-signature subbank with left induced marked witnesses has counts 25 and 68 before the intercept test. Finally, any infinite language of canonical binary words accepted by a finite automaton contains all the words in some fixed prefix, nonempty repeated block, fixed suffix family, by repeating a visited state on a sufficiently long accepting run. Every fixed coefficient row has only finitely many hits on that family, and the bank is finite.

The two shell commands below reproduce the full finite coefficient check from this directory. The first uses nauty's `gentourng`; the second uses standard Python. Adding `--two-marks` to the generator gives the marked subbank.

~~~sh
python3 -B ../chanpak_absolute_entropy_27_31_33/tail_targets.py --order 8 --kernels-through 7 --emit > /tmp/septuple-fermat-tail-bank.txt
python3 -B marked_check.py --tail-bank < /tmp/septuple-fermat-tail-bank.txt
~~~

## Five is a counterexample even when reducible hosts are permitted

**PROVED.** No one-arc reversal in any finite tournament can land strictly downward on $H=5$ with loss equal to the product of marked starting-path counts on two disjoint induced subtournaments present unchanged on both sides of the reversal. Consequently the same requirement at $p$ and $7p$ fails at $p=5$, including when either factor is allowed to equal one.

Indeed the components multiply in ordinal order. Since five is prime, every tournament of height five is a sequence of singleton components and one nontrivial strong component of height five. The strong-component minimum is already nine at order five and greater than five thereafter. The component is the unique strong four-site tournament, with representative rows $(2,12,9,1)$ and marked starting counts $(1,1,2,1)$. Any induced board with more than one spanning path contains a cyclic triangle, and every cyclic triangle belongs to those four sites. Two disjoint induced boards therefore cannot both have marked count greater than one.

In any induced board the only possible marked starting counts are $0,1,2,3,5$. If the path starts in a singleton before the selected core, the remaining selected core contributes its full path count, one of $1,3,5$. If it starts inside the core, a preceding singleton forbids a spanning path from that mark. Without a preceding singleton the count is a marked count of an induced subtournament of the four-site core, at most two. A trailing singleton cannot start a spanning path unless it is the first available component. Thus any positive even product on two disjoint induced boards is exactly two. All tournament heights are odd, so any strict marked drop would have to be $7\to5$. No finite tournament has height seven. This argument concerns factors present in the landing tournament. [Strong-component minimum and ordinal products](../session149_tournament_spectrum_20261103/decision/DECISION.md) · [THM-1370, exclusion of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
