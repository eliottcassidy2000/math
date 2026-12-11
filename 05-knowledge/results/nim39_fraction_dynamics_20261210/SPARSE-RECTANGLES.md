# How many odd steps does an affine denominator synchronize?

**PROVED.** Let $Q$ be the classical accelerated Collatz parity code on the dyadic integers. Fix a positive odd integer $s$, an ordinary integer $b$, and a positive integer $m$. Use the inverse input section $F^{-1}(w)=sQ^{-1}(w)+b$, so the forward section is $Q((x-b)/s)$. Independently and uniformly choose two $r$-bit words $u,v$ of Hamming weight exactly $m$, and choose independent uniform $t$-bit upper words $Y,Z$. The four *output* addresses
$$
 u+2^rY,\quad v+2^rY,\quad u+2^rZ,\quad v+2^rZ
$$
are a losing Nim position. Let $P_{m,r,t}(s,b)$ be the probability that the four inverse images remain losing modulo $2^{r+t}$. Repeated heaps are included. Write $e=(m-v_3(s))_+$, $D=3^e$, and define $J(1)=1$, $J(3^e)=2\cdot 3^{e-1}$ for $e>0$. Then
$$
 P_{m,r,t}(s,b)=\frac1{J(D)}
 + O_{m,s,b}\left(\frac1r+
 \mathbf1_{D>1}\,2^{-\lfloor(t-1)/\max(1,\lceil\log_2 D\rceil)\rfloor}\right)
 \qquad(r\ge m,\ t\ge1).
$$
In particular the joint limit exists as $r,t\to\infty$ at **any relative rates**. Independent Haar upper words with complete dyadic equality give the same limit with error $O_{m,s,b}(1/r)$. Requiring $u\ne v$ and $Y\ne Z$ changes the probabilities by at most $1/\binom rm+2^{-t}$ whenever these choices exist.

| Number of odd steps $m$ in each prefix | Native $s=1$ | $s=3$ | $s=9$ | $s=27$ |
|---:|---:|---:|---:|---:|
| 1 | 1/2 | 1 | 1 | 1 |
| 2 | 1/6 | 1/2 | 1 | 1 |
| 3 | 1/18 | 1/6 | 1/2 | 1 |
| 4 | 1/54 | 1/18 | 1/6 | 1/2 |

Thus the two-odd rectangle experiment recovers 9 as the **least positive odd inverse scale** giving asymptotically complete synchronization. Adding a factor of three synchronizes the entire third layer, where the scale 9 retains only half. At fixed scale the limiting law is independent of the integer intercept. A complete explanation of global maximality at $(s,b)=(9,2)$ must accordingly use information outside this family. [Full energy search](SECTION-SEARCH.md) · [Two-odd column selecting the intercept](RATIONAL-CARRY.md)

## Exact all-width maximization of the two-odd rectangle tensor

**PROVED.** Set $s=9$, $m=2$, allow any dyadic intercept $b$, and let $r\ge5$, $t\ge2$ (including $t=\infty$). Put $N=2^r$ and $C=\binom r2$. On this entire four-corner test, the **maximum over all intercepts** is
$$
       1-\frac{2(C-1)}{C^2}(1-\kappa_t),\qquad
       \kappa_t=\frac13+\frac23\,4^{-(t-1)},\quad \kappa_\infty=1/3.
$$
It is attained at exactly the residues
$$
      b\bmod N\in\{0,1,2,3,4\}\ \cup\ [7N/8,N).
$$
Consequently the intercepts maximizing the tensor **simultaneously at every width** are exactly the nine ordinary integers $-4,-3,\ldots,4$. The proposed winner $b=2$ is one of them. The two-odd rectangular symmetry alone leaves eight competitors; the more discriminating inverse two-flip readings select $2$. [Unmarked two-flip theorem](RATIONAL-CARRY.md)

For a word with its ones at $i<j$ write $A=3\cdot2^i+2^j$. Take $0\le b<N$: any common higher part of $b$ translates the two independent uniform high inputs equally and preserves the probability. The raw low prefix is $b-A\bmod N$ and its high offset is $u=\lfloor(b-A)/N\rfloor$. The three possible offsets are $-2,-1,0$. Each ordered pair of prefixes with adjacent offsets passes with probability $\kappa_t$, the collision probability for $X\oplus(X+1)$. Indeed the first $t-1$ possible run-ending positions have masses $2^{-j}$, $1\le j\le t-1$, and the remaining mass $2^{-(t-1)}$ gives the all-ones difference. For offsets two apart the collision probability is $\kappa_{t-1}$, strictly less than one for $t\ge3$. Equal offsets pass with probability one.

The smallest two values of $A$ are 5 and 7. The largest two are $5N/4$ and $7N/8$; only the largest exceeds $N$. If $b<N/4$ there is exactly one prefix at offset $-2$ and there is at least one at $-1$ (use $7N/8$). If $b\ge N/4$ the $-2$ bin is empty, at least two words occur at offset zero, and the largest word is at $-1$. A split into two adjacent nonempty bins always gives at least $2(C-1)$ ordered cross pairs, with equality precisely for sizes one and $C-1$. With all three bins occupied one has $2\le n_{-1}\le C-2$, since both $5N/8$ and $7N/8$ lie strictly above $b$ and below $b+N$. Thus the adjacent pair count alone is $2n_{-1}(C-n_{-1})>2(C-1)$, including at $t=2$ when the two outer offsets are indistinguishable. The listed residues are exactly the splits with one exceptional prefix and no third bin. At the next width a low maximizing residue can only take a zero top bit, and a high maximizing residue can only take a one. Starting at width five gives the nine simultaneous maximizers.

## The high sections become a uniform family of distinct offsets

If the ones in $w$ occur at $i_1<\cdots<i_m<r$, let $A_w=\sum_{j=1}^m 3^{m-j}2^{i_j}$. The inverse branch identity is
$$
 Q^{-1}(w+2^r z)=3^{-m}\big(2^rQ^{-1}(z)-A_w\big).
$$
Write $s/3^m=p/D$ in lowest terms. Let $x_w$ be the canonical residue of $b-pA_w/D$ modulo $2^r$. After dropping these $r$ bits, the raw tail has the exact common slope $p/D$ and offset $n_w/D$, where
$$
        n_w=(bD-pA_w-Dx_w)/2^r\in\mathbb Z .
$$
On $0<pA_w-bD<2^r$ one has $-D\le n_w\le-1$. This event has probability $1-O_{m,s,b}(1/r)$: removing a fixed number of positions at the high end ensures the upper bound, and requiring the last selected position to exceed a fixed constant ensures the lower one. When $D=1$ the only good offset is $-1$.

For $D>1$ the residue $n_w$ modulo $D$ is $-p 2^{-r}A_w$. Partition the $r$ bit positions into complete intervals of length $J(D)$ and a final incomplete interval. Except with probability $O_m(J(D)/r)$, all selected positions occur in different complete intervals. Conditional on their ordered interval indices, their residues inside those intervals are independent and uniform. The last term $2^{i_m}$ of $A_w$ is uniform on the units modulo $D$ since 2 generates the units modulo a power of three (inductively $v_3(2^{2\cdot3^k}-1)=k+1$). The other terms give an independent multiple of three, whose addition preserves the uniform unit law. Multiplication by $-p2^{-r}$ permutes the units. Thus the good high offsets approach the uniform law on the $J(D)$ negative unit representatives in $[-D,-1]$, in total variation at rate $O_{m,s,b}(1/r)$. The probability that two independent good offsets coincide differs from $1/J(D)$ by $O_{m,s,b}(1/r)$. This argument uses the actual high sections, retaining the low raw residue and its carry.

## From equal offsets to a four-heap test

The two copies of each low raw prefix cancel in the four-way XOR. If $n_u=n_v$ their two tail functions coincide and the rectangle survives identically. For two different good offsets put $c=(n_v-n_u)/D$. It is a rational noninteger with $|c|<1$. The candidate high derivative has law $X\oplus(X+c)$ for a Haar $X$, since multiplication by $p/D$ preserves Haar measure. The two rows at $Y,Z$ have independent copies of this law. It is atomless at infinite precision. Indeed for a prescribed output difference $d$, the identity $c=d-2(X\mathbin{\rm\ AND}d)$ fixes infinitely many bits of $X$ when $d$ has infinite support and forces $c$ integral when $d$ is finite.

At finite precision each current carry after dropping $j$ bits has denominator $D$ before reduction and numerator a nonzero integer with absolute value less than $D$. This follows by subtracting the two low representatives from $c$ and dividing by $2^j$. Nonintegrality is preserved. A run of $L=\lceil\log_2 D\rceil$ equal source and target bits would make that numerator divisible by $2^L$, which is impossible. Every possible $t$-bit derivative therefore contains at least $\lfloor(t-1)/L\rfloor$ ones below its top bit. The same AND identity modulo $2^t$ fixes the source bits at all those places, so every atom has probability at most $2^{-\lfloor(t-1)/L\rfloor}$. Its collision probability is bounded by its largest atom. Adding the exceptional prefix probability proves the estimate. These rectangles sample two independent high words after sharing their low prefixes; in a uniformly chosen arbitrary losing four-heap position the same conditioning has a different weight.


## One positive fourth-order score has the rational optimizer at every width from nine

**PROVED.** For an $H$-bit affine section $F(x)=Q(c(x-z))$, $H\ge9$, retain the measured four-bit paired term $3J_{H-1,4}$ of its last Walsh increment. Add the mean of the genuine two-odd rectangle survival probabilities at cuts $5\le r\le H-2$, always using the full $H$-bit board:
$$
       S_H(F)=3J_{H-1,4}(F)+\frac1{H-6}
               \sum_{r=5}^{H-2} P_{2,r,H-r}(c^{-1},z).
$$
The rectangle experiment itself is defined for any dyadic unit $c$ by applying its inverse section to the four addresses. The maximum of this scalar over **every** odd slope and intercept is attained precisely at
$$
 (c,z)\equiv(1/9,2)\quad\text{or}\quad(-1/9,-3)
               \pmod{(2^{H-1},2^{H-2})}.
$$
In particular every winner has exactly the unrestricted $H$-bit energy of $Q((x-2)/9)$. The same result holds with any strictly positive probability weights on the listed cuts. The score is a sum of measured fourth-order quantities; the ordinary unrestricted count has an additional signed term and different sampling weights. [Four-bit pairing and its sharp gap](NATIVE-RESIDUAL-SELECTOR.md) · [Unrestricted increment identity](NATIVE-RESIDUAL.md)

At the rational map, the rectangle loss at every cut is at most $(4/3)(C-1)/C^2\le3/25$ since $C\ge10$. A map outside the four-bit maximizing classes loses at least $9/32$ in $3J$, while its greatest possible gain on the rectangle term is $3/25$. Hence it loses overall by at least $129/800$. Inside those classes, complement all raw addresses if needed. The resulting positive inverse slope is $9\bmod2^{H-1}$ and $z=2\bmod16$. Changing the inverse slope by $2^{H-1}$ corresponds on the raw board to flipping the top bit by a binary affine function of the lowest bit: $Q^{-1}(w)\bmod2=(F^{-1}(w)-z)\bmod2$. This preserves every four-way XOR test, so use slope 9. The rational intercept maximizes every cut individually. The cut $r=5$ and $z=2\bmod16$ force $z=2\bmod32$. Each later cut forces its next bit to zero by the preceding interval theorem. Conversely any such intercept maximizes every cut. Shifting an intercept by a multiple of $2^{H-2}$ is a binary affine permutation on the two highest raw bits, so the unrestricted energy is identical throughout the stated classes. The proof establishes a single finite-board all-width selection result without assuming a sign for a connected fourth moment.


**The exact cost of the last wrong bit.** For uniform cut weights write $R=H-2$, $C=\binom R2$. Within the positive gauge the runner-up has the correct slope and $z=2+2^{R-1}\bmod2^R$; raw complement gives the other gauge. The gap is exactly
$$
                 \frac{(R-1)(C-R-1)}{(H-6)C^2}\sim\frac{2}{H^2}.
$$
At the first bad cut $r$, the intercept is $2+2^{r-1}\bmod2^r$. Exactly $r$ words have $A$ above it: all $r-1$ with top bit set, and the word at $r-3,r-2$. The two occupied adjacent bins therefore have sizes $r$ and $\binom r2-r$. The loss at that cut is $2(1-\kappa_t)B(r)$, with
$$
              B(r)=\frac{(r-1)(\binom r2-r-1)}{\binom r2^2}
                  =\frac{2(r^2-3r-2)}{r^2(r-1)}.
$$
It is attained at the last cut with factor one. At an earlier bad cut the factor is at least $5/4$. The quantity $B(r)$ decreases for integers $r\ge6$, since the numerator of $B(r)-B(r+1)$ has the sign of $r^3-4r^2-11r-2>0$. Also $5B(5)/4>B(6)$. Thus every earlier first error incurs strictly more, and the excluded pairing classes lose at least $129/800>B(R)/(H-6)$. All other cuts are already maximal for the stated runner-up.

**The score has a real boundary.** At width nine, take the same slope $c=1/9$ but inverse intercepts $114$ and $34$. Both maximize $3J$. Their rectangle means are $12973/15680$ and $61073/78400$, respectively, so the score prefers 114. Their actual unrestricted counts are $6{,}904{,}256$ and $7{,}068{,}608$, so the unrestricted order is reversed. The unrestricted winner at that width remains $2$. This finite example rules out using a general ordering implication to transfer the proof to ordinary energy. [Exact unrestricted evaluator](section_search.cpp) · [Rectangle replay](sparse_rectangles.py)

**Their total weight in ordinary Nim is bounded independently of the width.** At one cut, $\binom r2^2 2^{2(H-r)}$ ordered output triples have the rectangular orientation in the definition. Since the unrestricted normalized energy divides counts by $4^H$, their exact contribution is $\binom r2^2 4^{-r}P_{2,r,H-r}$. Summing even all six orientations at every cut gives an upper bound
$$
       6\sum_{r\ge5}\binom r2^2 4^{-r}=517/432 .
$$
Overlaps between cuts can only lower the union count. The series value follows by applying $(x\,d/dx)^j$ to $1/(1-x)$ for $j=2,3,4$, then subtracting the terms through $r=4$ at $x=1/4$. Thus perfect knowledge of these protected rectangles alone can account for only a bounded amount of the unrestricted energy. A difference of linear slopes must reside elsewhere.

## Varying the intercept and allowing the number of odd steps to grow

**PROVED.** At any fixed positive integer scale $s$, changing the integer inverse intercept by one affects the weight-$m$ rectangle law only if the low output word of $Q((-1-b)/s)$ modulo $2^r$ has Hamming weight $m$. Uniformly in upper width it changes the probability by at most $2/\binom rm$. Indeed the addition of one to the raw addresses changes a high section only at the unique wrapping low raw prefix $2^r-1$. The low XORs still cancel. Consequently at scale 9 the change from inverse intercept 2 to 3 affects *only weight one* at every low width, since $Q(-1/3)=1$. This explains one specific failure of intercept discrimination on the two-odd rectangle sector.

For complete upper words there is an exact unmarked formula at all widths. If $n_w$ are the high offset numerators above and $w,v$ range over all weight-$m$ words, then
$$
 P_{m,r,\infty}(s,b)=\binom rm^{-2}\sum_{w,v}\kappa((n_w-n_v)/D).
$$
Here $\kappa(c)=0$ for rational nonintegers, $\kappa(0)=1$, $\kappa(-c)=\kappa(c)$, $\kappa(2c)=\kappa(c)$ on integers, and $\kappa(2c+1)=(\kappa(c)+\kappa(c+1))/4$. For an odd shift, conditioning on the source low bit gives two equiprobable high shifts $c,c+1$ whose possible high XORs have opposite parity. In particular $\kappa(1)=1/3$. Averaging over $b\bmod2^r$ removes the placement of the raw prefix interval: a pair with integral displacement $d=p(A_w-A_v)/D$ contributes the piecewise linear interpolation of $\kappa$ at $d/2^r$, and a nonintegral displacement contributes zero. Indeed an interval cut translated uniformly gives the two consecutive integer high carries with weights equal to their linear interpolation coefficients. [Exact finite and complete evaluator](sparse_rectangles.py)

**Growing weights.** For fixed positive $s$, fixed integer $b$ and any fixed $0<\eta<1$, the relative estimate
$$
 P_{m,r,\infty}(s,b)=\frac{1+o(1)}{J(D)}
$$
is uniform for $1\le m\le (1-\eta)\log_3 r$. It also holds at finite width $t$ if $t/(1+m)^2\to\infty$. To see why relative error can be controlled, condition on the first $m-1$ selected positions. The last position is uniform in the remaining interval of length $l$ with $\mathbb E(1/l)=m/r$ by cancellation in the count of subsets (also valid for $m=1$). The conditional probability of any permitted residue for $A_w\bmod D$ differs from $1/J(D)$ by at most $1/l$, since full periods cycle through all the units. For the residue masses $p_j$, one therefore has
$$
 \max p_j\le J(D)^{-1}+m/r,\qquad
 0\le\sum_jp_j^2-1/J(D)\le J(D)m^2/r^2.
$$
The exceptional mass $\beta$ outside the canonical negative offset representatives is $O_{s,b}((m+1)^2/r)$. Excluding the top $O_{s,b}(m+1)$ bit positions bounds $pA_w$ by $2^r-|b|D$ for large $r$ in the stated range. Requiring the first selected position to exceed a fixed constant costs $O_{s,b}(m/r)$ and ensures $pA_w>bD$ via $pA_w/D\ge(s/3)2^{i_1}$. Distinct residue classes have zero complete collision probability even among exceptional offsets, whereas equal good representatives always collide. Thus the complete probability lies between $\sum p_j^2-2\beta\max p_j$ and $\sum p_j^2$. Since $J(D)m/r=o(1)$, the relative conclusion follows. For $D=1$ the same estimates use the single residue.

At finite precision even a bad offset has $|n_w|/D=O_{s,b}(1)$, since $A_w\le 2^r(3/2)^m$. For two distinct residues every nonintegral carry numerator stays $O_{s,b}(D)$, including after dropping more bits. The longest possible zero run is $O_{s,b}(m+1)$. The earlier maximum-atom argument bounds the additional probability of a cross-residue collision by $2^{-\lfloor(t-1)/(C_{s,b}(m+1))\rfloor}$. This is $o(1/J(D))$ under the stated finite-width condition.
