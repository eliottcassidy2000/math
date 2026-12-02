# Inverting the absolute heights in two synchronized switch families

**PROVED with finite-exact seeds.** Two families of strong tournaments admit an inverse from a prescribed integer $N$. Whenever $N$ is accepted, the same word constructs a second tournament of height exactly $7N$. At depth $k$, reversing any one of the $k$ designated arcs changes the corresponding bit. The two families together accept $\Theta(X^{\log 2/\log 296})$ ordinary heights through $X$. They supply explicit prime and septuple values far above the verified prefix while leaving most primes outside this architecture.

The [four-coordinate paired recursion](../chanpak_moonshine_prime_blocks_20261118/PAIRED_RECURSION.md) already transports an exact sevenfold relationship through arbitrary rooted attachments and supplies the height-29 seed in converse coordinates. The [six-vertex internal switch](../chanpak_marked_product_switch_20261202/PRODUCT.md) keeps two kernel readings fixed while changing the endpoint count. Here the loss at each position has a distinct size and a controlled power of 23. These facts permit absolute inversion of the resulting family and identification of the switched arc from two specified targets.

## Transfer and the paired seeds

Keep a marked vertex $b$ in a tournament $B$. Its state is $(h,r,s,d)$, where $h=H(B)$, $s$ counts Hamiltonian paths starting at $b$, $d=H(B-b)$ with $H(\varnothing)=1$, and $r$ counts partitions into two ordered path slots, the first ending at $b$ and the other optionally empty. For new rooted kernel $(K,a)$ write $u=H(K)$, $s_a,e_a$ for its start and end counts, $v,w$ for its two-slot reads with a distinguished start and end at $a$ respectively, and $z$ for its two unrestricted optional slots. Put all arcs from $K$ to $B$ except $b\to a$ and retain $b$. The inherited rule, written in this orientation, is
$$
  (h,r,s,d)\longmapsto
  (uh+vr-e_a s,\quad zr-wd,\quad s_a d,\quad ud).
$$
In particular, any incoming factor of seven in every coordinate persists for any word of common rooted kernels. The following outgoing adjacency masks specify four literal strong seeds. Neither lower state has a common factor.

| Lower state | Lower rows and zero-based root | Upper rows and zero-based root |
|---|---|---|
| $(29,31,11,13)$ | $16,25,3,5,44,15$ at 5 | $16,65,11,35,14,87,157,63$ at 7 |
| $(37,38,10,11)$ | $10,12,33,20,39,11$ at 4 | $16,25,67,133,44,15,59,119$ at 7 |

For each row the upper state is seven times the lower. These were found by comparing rooted profiles of the [archived tournaments of order eight](../../../session212/cycle-spectrum/tournaments8.txt) and induced prefixes. Only the four displayed witnesses enter the proof. One immediate consequence is that for *every* rooted $K$ both $29u+31v-11e_a$ and $37u+38v-10e_a$ have sevenfold partners. When $s_a(K)$ stays fixed across a varying kernel family, the marked start after this attachment stays equal to $s_a d$. A subsequent six-site switch has fixed gap $2s_a d$ throughout, and its partner has seven times that gap. The [tail construction](TAIL.md) uses that specialization.

The selected kernel has outgoing masks $(2,28,57,49,33,3)$ and root 0. Let bit $\epsilon=1$ reverse $1\to4$ and bit zero retain it. In the order $(u,v,e_a,z,w,s_a)$ the two kernel vectors are $(23,24,8+2\epsilon,296,75+12\epsilon,1)$. Every step is therefore
$$
 (h,r,s,d)\ \longmapsto\
 (23h+24r-(8+2\epsilon)s,\ 296r-(75+12\epsilon)d,\ d,\ 23d).
$$
Both kernels are strong and the joins have arcs in both directions, so both seed families remain strong.

## The inverse from an integer

Write $s_0,d_0$ for the seed entries and $s_j=d_{j-1}$, $d_j=23^j d_0$. At a fixed depth $k$, changing bit $j$ from zero to one immediately subtracts $2s_{j-1}$ from the height and $12d_{j-1}$ from the marked two-slot count. Later steps transport these differences by the upper triangular matrix with rows $(23,24)$ and $(0,296)$. Thus the final loss for that bit is
$$
   L_j=2\cdot23^t s_{j-1}
      +288d_{j-1}\frac{296^t-23^t}{273},\qquad t=k-j .
$$
It is independent of the other bits. If $M_k$ is the all-zero height, every word gives $M_k-\sum_{j=1}^k\epsilon_jL_j$. Moreover
$$
 L_j-\frac{296}{23}L_{j+1}
   =2\cdot23^t s_{j-1}+
       (288-592/23)23^{t-1}d_{j-1}>0\quad(j<k).
$$
Each loss exceeds the sum of all later losses. To invert $N$, compare $M_k-N$ successively with $L_1,\ldots,L_k$, subtracting a loss when it fits. The final remainder must vanish. Distinct words then have distinct heights.

There is also a low-digit inverse. For $k\ge3$ and $1\le j\le k-2$, the exact 23-adic valuation of $L_j$ is $j-1$. In the second term of its formula, $d_{j-1}$ contributes exactly this many factors, and $288,273,296$ are units at 23. The first term has higher valuation. The last two losses are $290d_0\,23^{k-2}$ and $2d_0\,23^{k-2}$. Their four subset sums, after division by $d_0\,23^{k-2}$, give the distinct residues $0,2,14,16$ modulo 23. For $k=2$ the corresponding four residues divided by $d_0$ are $0,2,12,14$. Consequently all $2^k$ heights at depth $k\ge2$ are already distinct modulo $23^{k-1}$. Comparing a target deficit one digit at a time decides the bits from the same end as the size test. A final integer equality distinguishes actual heights from other integers with the same residue.

The depth search is finite and its ranges separate for each seed. Set $\alpha=r_0-87d_0/273>0$. The return recurrence gives $\alpha296^k\le r_k\le r_0 296^k$ by summing the geometric progression of possible deductions. Since $s_k\le h_k$,
$$
    24\alpha296^{k-1}\le h_k\le
          (h_0+24r_0/273)296^k\qquad (k\ge1).
$$
For both displayed seeds $24\alpha>h_0+24r_0/273$, so the next depth starts beyond all heights at the previous depth. Iterating just the zero and one extreme states suffices to select the possible interval. Together with the $2^k$ distinct words and the fact that all depth-$k$ heights are bounded above and below by positive constants times $296^k$, this proves the claimed order of growth. A finite union with the sevenfold families has the same exponent. In particular the architecture misses a density-one fraction of primes. The first prime above $2^{35}$, namely $34{,}359{,}738{,}421$, is one explicitly rejected target.

## Two requested values determine the physical edge

Run the integer inverse on both targets. Within a common seed and depth the two recovered tournaments differ at one controlled arc exactly when their words have Hamming distance one. Applying the same bit change on the upper seed multiplies both absolute endpoints and their difference by seven.

| Lower seed | Higher word | Lower word | Higher height | Lower height |
|---:|---|---|---:|---:|
| 37 | 00 | 01 | 288,773 | 288,751 |
| 29 | 1001110 | 1011110 | 470,829,442,891,215,011 | 470,773,752,382,855,213 |
| 37 | 00111000 | 01111000 | 181,192,955,253,085,619,603 | 181,013,440,336,944,335,869 |

In each of the first two rows both heights are prime, and their septuples give a parallel edge. In the last row the higher value is prime and the lower is $7\cdot25{,}859{,}062{,}905{,}277{,}762{,}267$ with prime cofactor. The actual changed arc is $1\to4$ of the second six-site layer on 54 vertices. The septuple seed gives the parallel edge from seven times the higher prime to 49 times the lower cofactor. These examples do not assert an edge from a prime to seven times itself.

Run `python3 -B absolute_check.py N` for the ordinary and septuple addresses of a prescribed integer. Without the argument the [replay](absolute_check.py) counts every seed and one-layer joint state by literal subset dynamic programming, tests every word through twelve layers against the exact inverse, and certifies the displayed large primes by the full factorization of $n-1$ and a witness of multiplicative order $n-1$.
