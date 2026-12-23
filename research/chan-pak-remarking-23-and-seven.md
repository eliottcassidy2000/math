# The same 23 → 25 flip with a different distinguished vertex

**PROVED with small finite certificates.** In the original six-vertex pair, choose chain site **three** as the distinguished vertex. The very same edit now gives
$$
                  23+50x-9P(x)-2(x\bmod2),\qquad
                  25+50x-9P(x)-2(x\bmod2)                       \tag{1}
$$
for **every** binary prefix of value $x$. Only one arm is needed. A second pair of cores gives three ordinary counts simultaneously for every $x$,
$$
      \boxed{p,\quad p+2,\quad 7p,\qquad p=49+120x-29P(x).}       \tag{2}
$$
The first two differ by one edge. The multiplier seven works even over an arbitrary marked left tournament. At the scale of one free four-letter site per ternary step, the exact gain becomes twice the count on that left tournament. We identify the precise equality case.

For (2), all odd residue classes occur on both sides of every sufficiently large requested height with a quantitative window, simultaneously with the other two counts. This last statement uses [binary contact windows, (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli). The distinction between a residue window and an exact hit matters here.

## The four integers to keep

Let $b$ be a distinguished vertex and $X\to C$ two ordinary tournaments. A tag marks a win by $b$. For $C$ retain the four integers
$$
 (h,L,\alpha,k)=(H(C),\#\text{ two-slot splits ending the first slot at a loss},
          \#\text{ full paths starting at a win}, H(C+b)).
$$
A split is an ordered pair of directed paths partitioning the vertices, with either allowed empty unless its endpoint is tested. For the corresponding left block use $h_X,k_X$, the count $c_X$ of splits starting the second slot at a win and the count $e_X$ of full paths ending at a win. With empty path count one, the [ordinal transfer](chan-pak-binary-contact-windows.md#why-the-extra-zero-works) gives
$$
        H(X,C;b)=h(k_X-h_X)+k h_X+L c_X+(h-\alpha)e_X .         \tag{3}
$$
Thus holding the first three integers fixed and changing the fourth by two adds $2h_X$. Scaling all four by seven multiplies the total by seven. Both identities are linear equalities before any projections onto digits.

For a transitive $X$ with win bits spelling $x$, $h_X=1,\ c_X=x,\ e_X=\epsilon_x=x\bmod2$ and $k_X=1+x-P(x)-\epsilon_x$ by the [binary split formula](chan-pak-contact-flip-family.md#moving-both-binary-prefixes-in-ratio-seven). Here $P(0)=0,\ P(2q+j)=P(q)+j(q+\epsilon_q)$. Hence (3) becomes
$$
             k+(h+L)x-hP(x)-\alpha\epsilon_x .                   \tag{4}
$$
This compares ordinary counts at the same address, without finding a lift of the address. Conversely four binary probes recover all four parameters. The rows $(1,x,P(x),\epsilon_x)$ at $x=0,1,2,3$ have determinant of absolute value four. Equality, scaling or constant translation on these probes extends by (3) with the indicated factor $h_X$ on the translation. No number of further binary probes can detect a failure in that extension.

## Turning the original board

Start with the chain on sites 1 to 4 and apices $a\to b_0$, with letters $2u+v$ their win bits. Keep the actual edit of $b_0$ against site 2. If $b=b_0$ the [two-arm classification](chan-pak-1021-transport.md) forces $x=2y$ for unchanged gain. Instead let $b$ be site 3. Attach the prefix to beat the remaining five vertices, ordered for notation as $1,2,4,a,b_0$. The masks of their outneighbors, with bit zero first, are

| board | ordinary rows | wins of site 3 | $(h,L,\alpha,k)$ |
|---|---|---:|---|
| 1021 | 14,28,8,16,5 | 20 | 9,41,2,23 |
| 1121 | 14,12,8,16,7 | 20 | 9,41,2,25 |

The reversed edge has moved inside $C$. This gives (1) and explains why a single exterior contact obstruction with fixed distinguished vertices does not apply. The lower height for $x=1$ is 71. At $x=13$ it is 599, the same twin pair as the original two-arm family at $y=2$. Doubling here gives a linear difference $50x+2\epsilon_x$ because $P(2x)=P(x)$.

## Simultaneous ordinary counts

Here and below row indices start at zero. For each of A and B reverse just the arc $4\to6$ for the second version. The $+2$ in the table is in the fourth component only.

| core | outneighbor masks | tags | $(h,L,\alpha,k)$ |
|---|---|---:|---|
| A | 126,84,56,114,96,66,4 | 118 | 29,91,0,49 or 51 |
| A7 | 510,436,376,498,224,448,386,260,16 | 502 | 203,637,0,343 |
| B | 254,188,152,240,224,196,6,64 | 222 | 77,371,0,215 or 217 |
| B7 | 510,428,120,368,226,448,386,268,20 | 478 | 539,2597,0,1505 |

This proves (2) and a second version $p=215+448x-77P(x)$. In B the upper reading is always divisible by seven. In A the two lower readings can be twin primes. At $x=37,51,74,157$ the lower primes are $3851,5009,8291,15641$ respectively. For positive $x$ without leading zeros all three boards are strong. Every ordinary core vertex can reach an untagged vertex in the table, hence $b$. From $b$ the first prefix site is accessible and reaches every vertex of the two ordinary blocks.

The two further cores
$$
 D=(74,124,121,112,97,1,32),\quad
 D'=(394,508,505,496,353,449,385,16,128)
$$
allow one more contact to move. With $j=0,1$ give them tags $112+8j$ and $496+8j$ respectively. The first profile is
$$
                  (31,184-71j,5+5j,61).
$$
The second profile is exactly seven times this. Both switches are invisible at the empty address, where the heights are $61,427$. On a binary prefix the switches give losses $71x+5\epsilon_x$ and seven times that. Thus the $31$ in this example is a full path count after deleting $b$. There is no inference from the coincidence with the rung $31\to32$.

## Four choices per site and the exact cost

Take $X$ itself to be a chain of $n$ sites and one additional vertex $a$. Each site independently records the two wins by $a,b$, giving all four letters. Set $a\to b$. Use A, its edit and A7 on the right. For every word the three counts are now
$$
                  p,\qquad p+2H(X),\qquad 7p .
$$
With fixed guards $33$ and $00$ enclosing the free letters, the heights are $\Theta(3^n)$ up to the constant shift in width. The first guards start gaps two and three, the last guards end gaps one and two, and a fixed path through $C$ goes in gap three. The upper bound assigns each chain vertex to one of three slots with a bounded number of orders on everything else.

In the unguarded family $H(X)=1$ exactly when the first bit row is $0^*1^*$. Indeed an earlier win followed by a loss gives a directed triangle and each of its three paths extends distinctly by insertion. Otherwise $X$ is transitive. Thus there are exactly $(n+1)2^n$ words giving gain two, and just $n+1$ possible placements of $a$ in the resulting total order. The displayed guards themselves exclude equality. The loss relative to the ternary height is bounded by $O((2/3)^n)$ since $H(X)\le1+2^n$. This error in the **ordinary integer** cannot be dropped.

More generally no other choice of fixed right cores in (3) can give a constant two on all these left tournaments while agreeing with (1) or (2) on all binary chains. The four probes force precisely the same factor $H(X)$. This obstruction concerns the one distinguished vertex at the cut. It does not limit a replacement that crosses the cut with additional contacts.

## Residue windows for all three boards

**PROVED using the cited carry estimate.** There are absolute constants $C,C'$ such that for each $M\ge1$, $D_0\ge (2M)^C$, $T\ge C'D_0$ and odd $r$, there is a solution of (2) with $p\equiv r\bmod 2M$ on each side of $T$, with
$$
             2<|p-T|\ll\sqrt{T D_0}.
$$
In particular the two neighbors $p,p+2$ lie on the same requested side and $7p$ is on that side of $7T$. For fixed $M$ the window is $O_M(\sqrt T)$.

Choose a power of two $U$ with $\sqrt{T/D_0}\le U<2\sqrt{T/D_0}$. Use $x=Ut$, so
$$
             (p-49)/2=60Ut+29B(t),\qquad B(t)=-P(t)/2 .
$$
Let $t_0=(T-49)/(120U)$. Take an aligned dyadic block of length comparable to $D_0$ inside $[t_0+D_0,t_0+2D_0]$ or $[t_0-2D_0,t_0-D_0]$. These are positive for sufficiently large $C'$. Since $0\le P(t)\le t$ and $t_0\le U D_0/120$, the correction $29P(t)$ is smaller than half the least linear displacement $120UD_0$ for $C'$ sufficiently large. This gives the placement and width.

To see that the desired residue occurs, Fourier invert on the chosen block of $m$ free bits. For a nontrivial character reduced to denominator $Q\mid M$, reduce the coefficient of $B$ to denominator $Q'=Q/\gcd(Q,29)$. If $Q'>1$, apply [the mixed-modulus estimate (4)](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli) with zero square term, absorbing the linear term into the free digit phases. This gives $O(2^{-cm})$ uniformly. Otherwise $Q=29$ and $60U$ is a unit modulo 29, giving $O(29/2^m)$ by complete periods. Thus the target proportion is $1/M+O(2^{-c' m})$, positive for the stated choice of $C$. This proves the assertion without treating divisibility by 29 as a missing class.

**What would force the quotient to vanish?** The exact equality $p=T$ with $p\equiv T\bmod 2M$ follows from $|p-T|<2M$. The bound just proved needs a block long enough for Fourier cancellation and supplies no such inequality. In fact the displayed *one-sided* construction deliberately excludes the center. For example $T=61$ is impossible in (2), since $x=0$ gives 49 and $x\ge1$ gives at least $49+91x$. The other cores matter even for small targets. Full coverage, and hence the proposed proof of Chan–Pak, remains **OPEN**.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_remarking_23_and_seven.py`. The [certificate](../04-computation/experiments/chan_pak_remarking_23_and_seven.py) counts paths on every subset by final vertex, splits off the first path to compute $L$, and uses the converse for $\alpha$. It checks the original relabeling, each profile above, all four-letter extensions of A through length two and the prime examples by trial division. Discovery used small tournament representatives and matching four integers. No exhaustiveness claim about the search enters the result.
