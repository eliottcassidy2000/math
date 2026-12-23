# More than a scalar's worth of primitive tournament ports

**PROVED with a finite alphabet certificate.** Let $(h,u)$ be a [rooted tournament port](chan-pak-prime-port-matching.md#a-port-and-a-scale). Here $h$ counts Hamilton paths, $u$ counts ordered two-path splits in which the first may be empty and the second starts at the root. Primitive means $\gcd(h,u)=1$.

Fix $\beta,\gamma\ge0$ with $\beta+\gamma<1$, and positive constants $c,d$. For all sufficiently large real $X$, prescribe a box
$$
     a\le u/X\le a+w,\qquad y\le h/u\le y+z,
     \qquad w=cX^{-\beta},\quad z=dX^{-\gamma},                   \tag{1}
$$
where $a$ ranges over a fixed compact subinterval of $(0,\infty)$ and $[y,y+z]\subset[0,1]$. Then the box contains at least
$$
                        X^{1.258(1-\beta-\gamma)}                \tag{2}
$$
**distinct realized primitive ports**, on $O(\log X)$ vertices each. In particular every fixed box has more than $X^{1.258}$ of them at large scale. For fixed boxes the exponent has a little slack.

The point is a lower bound on actual pairs remaining after forgetting the tournament, all labels, the root history and common divisors. The [three-count inverse](chan-pak-endpoint-inverse.md) retains an extra count. Here the two coordinates alone decode the choices. In [the target matching](chan-pak-prime-port-matching.md) this puts a tournament at one end of many distinct exact integer solutions for **every** large prime and sevenfold target. The second endpoint remains open.

## The two readings of an ordinal word

Use the [ordinal selector identities and its 65 pair](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md). A letter is a tournament $C$ with a subset $U$ of contacts. Write $g=H(C)$ and $f$ for the number of ordered two-path splits with either part allowed empty. Of those splits $P$ counts second paths starting in $U$, $Q$ first paths ending outside $U$, and $E$ splits in which the first ends and the second starts in $U$. Let $S,T$ count full paths ending in $U$, starting outside $U$, respectively. Add an apex beating precisely $U$, take the converse and root there. The port obtained is
$$
                   h=g+P-S-E,\qquad u=g+Q.
$$
In particular $P,Q\le f-g$. For the ordinal join $AB$, all edges point from $A$ to $B$ and contacts concatenate. Both $g,f$ multiply, and
$$
 P_{AB}=f_B P_A+g_A P_B,\qquad Q_{AB}=g_B Q_A+f_A Q_B .
$$
Using $S_{AB}=g_A S_B$, $T_{AB}=T_A g_B$ and the selector formula for $E$ gives
$$
 h_{AB}=g_B h_A+g_A h_B-g_Ag_B+P_AQ_B+S_A T_B .
$$
This has a useful bounded error after removing the product. Put $D=h-PQ/f$. Then
$$
 \frac{D_{AB}}{g_Ag_B}=\frac{D_A}{g_A}+\frac{D_B}{g_B}
      -1+\frac{S_A T_B}{g_Ag_B}-\frac{Q_A P_B}{f_A f_B}.
$$
Thus on any finite alphabet, including the guards below, $|D|=O(ng)$ for $n$ letters. If $u\ge f/2$, then
$$
                    h/u=P/f+O(ng/f).                            \tag{3}
$$
The two opposite readings are essential. $Q$ lets us read the first letter modulo a small integer. $P/f$ locates it in a short **real** interval.

## A 156-letter code

For a letter $i$ use subscripts $g_i,f_i,P_i,Q_i$. All the $g_i$ are coprime to all the $f_j$. For every pair $i\ne j$ require at least one of
$$
 \begin{split}
   Q_i g_j&\not\equiv Q_j g_i\pmod{\gcd(f_i,f_j)},\\
   [P_i/f_i,(P_i+g_i)/f_i]&\ \cap\
             [P_j/f_j,(P_j+g_j)/f_j]=\varnothing .
 \end{split}                                                   \tag{4}
$$
The [exact certificate](../04-computation/experiments/chan_pak_primitive_port_growth.py) constructs the following alphabet using only two singleton markings, small marked cores and padding by singletons.

| $f_i$ | $g_i$ | letters |
|---:|---:|---:|
| 2 | 1 | 2 |
| 32 | 5 | 6 |
| 128 | 5 | 2 |
| 256 | 5 | 4 |
| 256 | 19 | 44 |
| 272 | 23 | 4 |
| 296 | 23 | 2 |
| 512 | 5 | 2 |
| 512 | 19 | 12 |
| 544 | 23 | 60 |
| 592 | 23 | 18 |

The script enumerates the path splits by subset recursion, orders the candidates by $(f,g,P,Q,S,T,E)$ and takes a candidate exactly when compatible with all earlier accepted ones. In particular its finite claims can be reproduced with

```sh
python3 -B 04-computation/experiments/chan_pak_primitive_port_growth.py
```

For $s=629/500=1.258$ the sum of $f_i^{-s}$ over these letters exceeds one. Rounding each term **down** to a multiple of $10^{-9}$ already gives $1.000294080$. Integer powers certify each rounding.

For use in the proof pass to a large fixed block alphabet. Let $\sigma>s$ solve $\sum_i f_i^{-\sigma}=1$. Take long words of one fixed composition with proportions tending to $p_i=f_i^{-\sigma}$. By Stirling’s formula the logarithm of their multinomial count divided by the length is $-\sum p_i\log p_i+o(1)$, and this entropy is $\sigma\sum p_i\log f_i$. Prepend one independently marked singleton to each such word. We can therefore fix a finite family of $B$ blocks with common products $M$ for $f$ and $G$ for $g$ such that
$$
                 \log B/\log M>s,\qquad \gcd(M,G)=1.
$$
The singleton costs a bounded factor and can carry either tag. All blocks have the same letter length. Take $k$ independent choices of these blocks. The rest of the word below, except for a neutral choice, is fixed **before** these choices are made.

## Positioning the pair and keeping it primitive

Use this order, with every item joined by ordinal sum.

1. A tagged transitive prefix for the slope, followed by fully contacted guards with $(g,f)=(23,272),(23,296),(65,976)$.
2. The $k$ freely chosen blocks.
3. A string of $r=\lceil k/\sqrt{\log(k+2)}\rceil$ neutral choices of type $(65,976)$.
4. Fully contacted guards of types $(65,976),(19,256),(23,272)$.
5. A tagged transitive suffix for the scale.

The $65$ choices are the two witnesses in the selector note. They have $(g,f,P,Q,S,T)=(65,976,206,570,28,52)$ in common, with $E=40$ or $42$. They have identical effects on $P,Q$ and all surrounding terms except their own contribution to $h$. Thus using the second choice $j$ times subtracts exactly $2jg/65$ from the height of the whole word. Here and below $g,f$ without indices refer to the entire word. Fully contacted guards use the indicated cores with all vertices in $U$, so $Q=0$.

**Slope.** For $t$ tagged singletons $P$ is the integer with the successive contact bits read high first, and $Q$ uses their complements low first. Take $t=\lceil\log_2(8/z)\rceil$ and choose the bits so $[P/2^t,(P+1)/2^t]$ lies in the middle half of the required slope interval. Every continuation stays inside this dyadic interval in its $P/f$ reading. Add 16 further singletons before the first guards, choosing their tags so $Q$ of the entire transitive prefix is $0\bmod 17\cdot37\cdot61$. Indeed these bits can add $2^t$ times any integer from $0$ to $65535$. The first guards include all odd prime factors of all $f$'s, so $Q$ of the whole word is zero modulo these three primes as well. Consequently none divides $u$.

**Scale.** Write $F$ for the $f$ product through item 4. Take $k$ maximal with $F\le wX/C$ for a fixed $C>2\cdot65\cdot19\cdot23+10$. This is possible for large $X$. The prefix contributes $\gamma\log X+O(1)$ to $\log F$, the neutral choices contribute $o(k)$, and successive $F$ ratios are bounded for large $k$. Thus
$$
            k\log M=(1-\beta-\gamma)\log X+o(\log X).
$$
Choose an integer $q\equiv1\bmod 65\cdot19\cdot23$ with $[qF,(q+1)F]\subset[aX,(a+w)X]$, $q\ge1$. This is possible by the margin $C$. Use the shortest transitive suffix with $Q=q$, so its $f$ is the least power of two exceeding $q$. This gives
$$
                   u=qF+u_{\text{through item 4}},\qquad f/2\le u\le f.
$$
The last guards have $Q=0$ and $g$ product divisible by every prime in $\{5,13,19,23\}$. Hence $u\equiv qF$ at each such prime, a unit. In particular $\gcd(u,g)=1$. These two guard arguments use different ends of the word.

All letters together number $n=O(\log X)=O(k)$. The error in (3) is $O(n2^{-t}(G/M)^k)=o(z)$, placing the realized slope in (1) for all the words.

**Sieve.** Sample the $k$ free blocks independently and uniformly. For every odd prime $\ell\le k$ outside the seven guarded primes,
$$
                  \Pr(\ell\mid u)=1/\ell+O(\exp(-c_0k/\log(2k))) \tag{5}
$$
for some fixed $c_0>0$. In fact $u$ is a fixed shift of
$$
     f_{\rm before}\,g_{\rm after}
            \sum_{i=1}^k M^{i-1}G^{k-i} Q_i ,
$$
where before and after refer to the free segment and $Q_i$ is the block reading. These weights are units modulo $\ell$. Flipping just the initial singleton tag of a block changes $Q_i$ by $G$ up to sign, independently of its interior. Thus at a nonzero Fourier frequency each block costs at most $|\cos(\pi a_i/\ell)|$, with $a_i$ the centered nonzero residues of the frequency times its weight times $G$. They satisfy $Ga_{i+1}\equiv Ma_i\bmod\ell$. A run with $|a_i|<\ell/(M+G)$ satisfies exact equality between consecutive terms, and has length $O(\log(2\ell))$ by growth by $M/G>1$. Each run of that length plus one therefore contains a site whose cosine is bounded away from one in absolute value. Multiply and apply Fourier inversion to obtain (5).

It follows that $\mathbb E\sum_{\ell\mid u,\ 3\le\ell\le k}1/\ell$ over primes is at most $\sum_{j\ge3}j^{-2}+o(1)<1/2$. The larger prime divisors contribute $O(1/\log k)$ since $\log u=O(k)$. So a positive fraction of the block words have sum of reciprocals of all odd prime divisors of $u$ at most $3/4$. For each such word try $0\le j\le r$ neutral changes. The step $2g/65$ is invertible at each odd prime of $u$ and $h$ is odd. The union of all forbidden $j$ therefore has size at most
$$
             \tfrac34(r+1)+\omega(u)<r+1 .
$$
Here $\omega(u)=O(k/\log k)$ follows already from $\omega(u)!\le u$ and is $o(r)$. We can choose a primitive output. The neutral string alone would have produced only linearly many readings, with a large common divisor of their differences. Removing common factors from ports is precisely where that restricted control suffices.

## Why the resulting ports are different

Suppose two words produced the same $(h,u)$. They have the same $g$ so $Q$ agrees. Remove their common prefix using $Q_{AB}=g_BQ_A+f_AQ_B$. The products $g_B$ on the two remaining words agree even if their letters are in different orders.

If the next letters $i,j$ are the first difference in the free segment, $Q_B/g_B$ reduces to $Q_i/g_i$ modulo $f_i$ and to $Q_j/g_j$ modulo $f_j$. All denominators here are units. Thus the congruence alternative in (4) cannot hold. The two real intervals must be separated by at least a fixed $\eta>0$, by finiteness and strict separation. In the full $P/f$ readings this separation is multiplied by the common prefix ratio $g_A/f_A$. But (3) bounds the difference by $O(ng/f)$. After dividing out the prefix ratio this is at most $O(n(65/976)^r)=o(1)$ since the neutral string follows every free letter. This is impossible. Hence even different neutral corrections cannot merge distinct free words.

There are consequently $\gg B^k$ distinct primitive ports in the requested box. The strict inequality $\log B/\log M>1.258$ gives (2). The construction is asymptotic. The choice of block size via the entropy margin and the constants in (5) give no practical onset.

## From primitive ports to exact questions about the second tournament

**Corollary.** Write $N=p$ or $7p$ for an arbitrarily large odd prime $p$, and $X=\sqrt N$. There are at least $N^{0.629}$ pairwise disjoint ordered matches
$$
               hb+2uv=N
$$
with primitive endpoints, the first realized, and both slopes in $[0.7,1]$. They can be required to lie in
$$
         0.12X\le u\le0.13X,\qquad 2.5X\le v\le3.4X.
$$
Across this entire rectangle even the rough estimate $0.6N\le hb+2uv\le1.326N$ puts the modulus $N$ above the maximum uncertainty. No quotient remains to settle.

To prove this, take the left ports from (2). Given one, write $t=b/v$. At equality the possible right coordinates are
$$
              v=N/(2u+ht),\qquad b=Nt/(2u+ht).
$$
For $0.7\le t\le1$, the $v$ bound follows directly. The $b$ interval has length, in units of the congruence step $2u$,
$$
        \frac{0.3N}{(2u+h)(2u+0.7h)}
              \ge\frac{0.3}{8.1\cdot0.13^2}>2 .
$$
Take two consecutive representatives of $b\equiv Nh^{-1}\bmod 2u$ in this interval. Each is odd and gives an integral $v$. The gcd of $b,v$ divides $N$ and is less than $p$ for large $p$. For $7p$ at most one candidate has both coordinates divisible by seven, because the difference vector $(2u,-h)$ is primitive. Choose a primitive candidate. Distinct left ports cannot share a right port, since it determines $h$ modulo $2v$ and then $u$ exactly. This proves the corollary.

**Extension to every large odd target.** The special role of $p,7p$ here is that a constant aspect ratio suffices. For arbitrary odd $N$ let $D=2^{\omega(N)}=N^{o(1)}$. Use the same boxes with $X/D$ on the left and $XD$ on the right. The height bounds are unchanged and the interval contains at least $2D^2$ consecutive candidates. On the line of solutions each prime $\ell\mid N$ forbids at most one class of the step index modulo $\ell$, since the direction vector is primitive. Enlarge each forbidden set to one class if needed. Inclusion-exclusion and the Chinese remainder theorem leave at least
$$
             2D^2\prod_{\ell\mid N,\ \ell\ \mathrm{prime}}(1-1/\ell)-D
                     \ge D
$$
indices after rounding. Each remaining port is primitive. The strict power margin in the proof of (2) absorbs the factor $D$, so the same $N^{0.629}$ lower bound holds in these rescaled boxes. This gives a direct version of the local loss calculation on each individual line.

**OPEN.** The same growth theorem produces many actual right ports inside the right rectangle. There are order $N$ possible ports there, so two sets of size $N^{0.629}$ can still avoid each other. Independence would predict many hits but has not been established. The sharp missing input for this construction is a single actual right port among the returned candidates. A sufficient condition is fewer than $N^{0.629}$ absent primitive right ports in this rectangle. The [symmetric matching bound](chan-pak-prime-port-matching.md#dimension-as-probability) gives a different sufficient condition with a constant allowed hole fraction.

## The reversed edge as a question

The concurrent [independent-question theorem](chan-pak-exterior-questions.md#independence-with-one-question-already-specified) gives a sharper interpretation of the prime and sevenfold split. The [intact block result](chan-pak-independent-questions.md) allows every compatible fixed modulus for a homogeneous block. Here the single reversed edge breaks homogeneity. Ask of a uniformly chosen Hamilton path whether it uses that edge. The two fibers have sizes $hb$ and $2uv$. Before realization the same question can be asked on the disjoint union of two formal sets of these sizes.

For primitive ports the maximum entropy in nats of an independent question is exactly
$$
           \log\gcd(hb,2uv)=\log\gcd(h,v)+\log\gcd(b,u).
$$
Indeed independence requires answer probabilities whose denominators divide both fiber sizes. Uniformly splitting both fibers into their gcd many parts achieves the bound. The last equality holds prime by prime, since $h,b$ are odd and a prime cannot divide both coordinates of a port. Thus only a divisibility relation **across** the two ports can supply entropy after removing common divisors **within** each port.

**Arithmetic proportions.** In any symmetric sector with $I>0$ from the [matching count](chan-pak-prime-port-matching.md#how-many-answers-survive-the-arithmetic-conditions), fix an odd prime $\ell$ and let $N$ tend to infinity through odd multiples of $\ell$. Among the $D$ directed primitive matches the limiting fractions are
$$
 \Pr(\ell\mid u)\longrightarrow\frac1{\ell+1},\qquad
 \Pr(\ell\mid v)\longrightarrow\frac1{\ell+1},\qquad
 \Pr(\ell\nmid uv)\longrightarrow\frac{\ell-1}{\ell+1}.
$$
To prove the first assertion, restrict the outer sum in equation (5) of the matching count to $u$ divisible by $\ell$. All absolute error bounds remain valid. In the totient mean the coefficient $4/\pi^2$ is multiplied by $1/(\ell+1)$, since summing $\frac12\sum_{d\mid u,\ d\ {\rm odd}}\mu(d)/d$ with that restriction replaces the local factor $1-1/\ell^2$ by $1/\ell-1/\ell^2$. Partial summation and the same Möbius inversion on the right preserve the factor. Now use symmetry and disjointness. If $\ell$ divides both $u,v$ it also divides $hb$, contradicting primitivity.

At $N=7p$ with $p$ a large prime all coordinates here are less than $p$. The entropy is $\log7$ on the two cross classes combined, asymptotically one quarter of matches, and zero on the other three quarters. At $N=p$ it is zero everywhere. These are proportions of arithmetic matches, with no assumption about which ones are realized. In the [volume checker](../04-computation/experiments/chan_pak_port_volume.py) at $N=7000021$ and $(L,R,\lambda)=(0.46,0.8,0.6)$ the exact counts are $3508,3508,21372$, respectively.

**All three alternatives survive construction at the left.** In the asymmetric corollary for $7p$ there are at least $N^{0.629}$ one-ended matches of each type separately. For the first require $(u,h)\equiv(0,1)\bmod7$, for the second $(1,0)$ and for the third $(1,1)$. Then every primitive completion lies in the desired class by (1) of the matching note. To see that these requests cost only a constant factor, (5) here also gives uniform residues of $u$ modulo $7$ and $7\ell$ for each unguarded odd prime $\ell\ne7$ up to $k$. The same cosine argument works for every nonzero frequency of a composite modulus coprime to all weights, with the run length bounded in terms of the full modulus. Thus after conditioning on $u$ modulo seven the expected reciprocal sum **excluding seven** still has the stated bound. Restrict $j$ to one class modulo seven for the requested $h$. Its step is now a unit at all other unguarded odd primes, and the number of trials still dominates $\omega(u)$. This proves the claim with the same strict exponent margin. The presence or absence of this independent question alone cannot decide whether the other endpoint occurs.
