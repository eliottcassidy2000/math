# When two clocks make four reads exact for nonperiodicity

**PROVED.** Use one Nim rectangle shape at two origins for counting time. This detects every nonperiodic binary word exactly when the separation of the origins is **not a power of two**. The first successful separation is 3. Even using all three origins $0,1,2$ can fail. The proof identifies the entire space of words missed by any successful pair.

For [Problem 1](https://rule30prize.org/) it suffices, and is necessary, to force **one negative rectangle per pair of integer parameters**. For the actual Rule 30 orbit we can do this within explicit widths for the [three collision bits](RULE30-NIM-18.md), or for the center paired with its visible neighbor. For the center alone this step is **OPEN**. This is a different test from [bounding the signed mean](RULE30-NIM-FIRST.md).

## The test

Take a binary word $f$ on the nonnegative integers and a spacing $d\ge1$. Write $y_i$ for digit $i$ of $y$, least significant first. At offset $s$ test $h(y)=f(y+s)$ by
$$
 h(y)+h(y\oplus u)+h(y\oplus v)+h(y\oplus u\oplus v)=0
 \qquad\text{over }\mathbb F_2,                                      \tag{1}
$$
where

* $u=2^i+2^{i+d}$ and $y_i\ne y_{i+d}$, so this flip exchanges a one and a zero,
* $v$ flips any two other distinct positions.

A failure is a negative rectangle. At width $K$ use $y<2^K$ and positions below $K$. Read through $2^K-1+s$ if needed. All four addresses have XOR zero in the clock **before** adding $s$. Ordinary addition need not preserve this XOR. One may restrict $v$ to edges of any spanning tree of the remaining positions, since those flips generate all even changes there by addition along paths.

**Classification.** Use offsets $0,s$ where $s=2^k b$, $b>1$ odd. Put $q=2^d-1$. Equation (1) holds everywhere for both offsets iff for some binary function $P$ on $\mathbb Z/q$ and bits $A_i$,
$$
 f(y)=P(y\bmod q)+\sum_{i=0}^{k+1} A_i y_i\qquad(y\ge1).              \tag{2}
$$
The bit at zero is free. Thus the kernel has dimension $q+k+3$ including that bit, by coprimality of $q$ and $2^{k+2}$. The factor $2^{k+2}$ in the resulting period cannot in general be reduced, since $y_{k+1}$ passes.

**Finite version.** For a target prefix $1\le y<2^m$, let $H=2^L$ be twice the smallest power of two greater than $s$. Thus $H/4<s<H/2$. Put
$$
 m'=\max(m,L+3),\quad M=\lceil m'/d\rceil,\quad K=L+(6M+8)d+1.
$$
Passing width $K$ implies (2) on that prefix. This sufficient width is deliberately generous.

Sufficiency of (2) follows because a swap preserves the residue, addition of $s$ acts affinely on bits through $k+1$, and every tested address is positive. For necessity we prove the finite statement. The infinite conclusion follows since only finitely many choices of $P,A_i$ are possible.

## First reduction to counts

Write $p(y)$ for the parity of the digit sum. For each fixed row swap the difference of the two values of $h$ depends only on $p(y)$ when the swapped digits differ. Indeed the other bits can be changed in any even set, and reversing the swap leaves the difference unchanged. This extends to any two positions $i,j$ congruent modulo $d$. On each parity class the differences add along a chain of positions spaced by $d$. For three positions with unequal endpoints the middle bit equals one endpoint. Two successive exchanges of unequal digits in the appropriate order exchange the endpoints and restore the middle bit.

Write $g(y)=f(y+s)$. At positions $i,j\ge L$ the two parities give **the same swap difference**, common to $f,g$. To see this use $y=2^i$ and $y=2^i+H/4+2^r$ with $r\ge L$ different from $i,j$. The two $g$ inputs have the same parity. Addition of $s$ commutes with the swap and gives opposite parities, because adding $H/4$ to $s$ moves its highest bit one place up without changing its weight. This makes the $f$ difference independent of parity. Setting all low bits to zero now gives the same difference for $g$ on both parities by varying a spare high bit.

Let $n(y)$ count the ones by position modulo $d$, and write $z=y\bmod H$. In each class take a high reference position and record the difference to it as a digit coefficient. Within each parity, subtracting these linear coefficients makes the word invariant under every swap within a class. Such swaps connect every fiber of $n$. Hence
$$
\begin{aligned}
 f(y)&=F(n(y))+\sum_{i\ge L}a_i y_i+B(z)+p(y)U(z),\\
 g(y)&=G(n(y))+\sum_{i\ge L}a_i y_i+C(z)+p(y)V(z).                   \tag{3}
\end{aligned}
$$
Here $B,C,U,V$ are linear forms on the $L$ low digits. The terms with $p$ allow different coefficients on the two parities. Sums in the finite proof run only to $K-1$.

## A run of carries forces a residue

Denote by $e_i$ the unit vector for class $i\bmod d$, and by $|v|$ total count. Evaluate $g=f(\cdot+s)$ first with every low bit clear and high counts $v$. Then
$$
 G(v)=F(v+n(s))+B(s)+(|v|+p(s))U(s).                               \tag{4}
$$
Next put $R_l=2^l-s$ for $L\le l\le L+d$. Use input $R_l$ plus a background with counts $v$ entirely above position $l$. The output address is $2^l$ plus the same background. By (3) and (4),
$$
 F(v+e_l)=F(v+w_l)+c_l+\lambda |v|,
 \quad w_l=n(R_l)+n(s),\qquad \lambda=U(s)+V(H-s).                  \tag{5}
$$
Here $c_l$ collects the terms independent of $v$. The coefficient of parity is **the same** for every $l$, because $R_l\bmod H=H-s$. Also $w_{l+1}=w_l+e_l$.

Start at $e_L+e_{L+1}$ and replace the two units using (5) in either order. The two final vectors agree. The two possible first moves alter total count by $|w_L|-1$ and $|w_{L+1}|-1$, of opposite parity. Thus $\lambda=0$, even for $d=1$. Applying (5) at $l+1$ and at $l$ now gives
$$
        F(v+e_{l+1})=F(v+2e_l)+c_{l+1}+c_l,\qquad L\le l<L+d .
$$
Add a linear function on the counts modulo two to $F$ with coefficient $c_{l+1}+c_l$ on class $l+1$. Absorb the same coefficients into the digit terms of both words and into $G$. The modified $F$ is invariant under replacing $2e_l$ by $e_{l+1}$, including the wrap from class $d-1$ to zero. Equations (3) and (4) still hold with the new coefficients.

Each such carry decreases total count by one and preserves $\sum_i 2^i v_i\bmod q$. Any nonempty vector ends with zero or one in each class and at least one nonzero entry. These are the unique representatives $1,\ldots,q$. Thus the modified $F$ on nonempty vectors is a function $P$ of that residue.

## Removing the last parity terms

For $y=Ht+z$, $0\le z<H$, write $D(t)=\sum_{i\ge L}a_i y_i$ with the modified coefficients. Put $z'=(z+s)\bmod H$, $e=[z+s\ge H]$. Substituting (4) into (3) cancels $P((y+s)\bmod q)$ identically on both sides of $g(y)=f(y+s)$. We obtain
$$
 D(t+e)+B(z')+(p(t+e)+p(z'))U(z')
       =D(t)+C'(z)+(p(t)+p(z))V'(z),                               \tag{6}
$$
where $C',V'$ are affine forms, allowing the two constants from (4).

* Set $z=H-s$, so $z'=0$. Comparing $t=0,2$ forces $V'(H-s)=0$, since the increment changes only bit zero at both inputs. Thus $D(t+1)+D(t)$ is constant. Testing $t=2^j-1$ shows all coefficients above bit zero of $D$ vanish on the target range.
* For every $z$, compare $t=0,2$ again. This gives $V'(z)=U(z')$. Where $e=1$ also compare $t=0,1$. The parity change on increment differs, forcing $U(z')=0$ there. Hence $U$ vanishes on $[0,s)$.
* Since $s>H/4$, only the top bit could remain in $U$. Its translate by $s$ is not affine. On the lower half of the addresses it has exactly $s$ ones, whereas an affine form has $0,H/4$ or $H/2$. Thus $U=V'=0$.

Finally write $A(y)=D(t)+B(z)$. By (6), $A(y+s)+A(y)$ is affine in the digits. If the highest nonzero bit coefficient of $A$ is at $i\ge k+2$, take the binary difference in digit $i-1$. Lower terms contribute zero, since the change of any digit under addition depends only on lower digits. For the term at $i$, the difference is digit $i-1$ of $s$ plus the carry into that digit from below. This is nonconstant since $2^{i-1}\nmid s$. An affine function would give a constant. This contradiction proves (2).

**Finite bookkeeping.** In (6) use all $y$ with $y+s<2^{m'}$. This permits $t=0,1,2$ and all the needed $2^j-1$ with $j<m'-L$. The last binary difference can be taken on the bottom $H$ inputs since $i\le L$. The counts to reduce for (6) are $n(y+s)$ and $n(y)+n(s)$, at most $2M$ per class. During a reduction let $J$ be the largest number of carries already made out of any one class. Then $2J\le2M+J$, so every count stays at most $4M$. In the two uses of (5) for a carry the background requires at most $4M+1$ per class. The commutation fits this bound too. The additional counts of $R_l$ and $s$ cost at most $M+1$ and $M$ respectively in each class. There are at least $6M+7$ positions of each class strictly above $L+d$ in the chosen width. Thus the backgrounds and the high-only realization in (4) fit. No comparison needs a carry out of the width.

## Sharp obstruction for any collection of clocks

If a set of nonnegative offsets contains two differing by a nonpower of two, apply the theorem to the word starting at the earlier offset. Conversely if no such pair occurs, the set lies in a translate of $\{0,2^k,2^{k+1}\}$ for some $k\ge0$. Indeed two distinct powers of two differ by a power of two only if consecutive.

Even this whole triple fails. Write $x=y_k,z=y_{k+1},w=y_{k+2}$ and $p=p(y)$. Use
$$
 f(y)=pz+w,\qquad
 f(y+2^k)=p(x+z)+z+w,\qquad
 f(y+2^{k+1})=(p+1)(1+z)+w+z .
$$
The last two identities follow by carrying. On each parity class all three are affine in the bits and pass every rectangle in (1). The progression $y=2^{k+3}n+2^{k+1}$ reads $1+p(n)$, nonperiodic by the [digit-parity argument](RULE30-NIM-TABLE.md). Translate the construction to the first offset if necessary. This proves sharpness for clock sets, with the same counterexample working for all $d$.

## Application to Rule 30

Fix the successful pair **0 and 3**. For a binary word $c$ use parameters $a\ge0,d\ge1$. On each progression apply (1) to
$$
                 f_r(y)=c(r+2^a y),\qquad 0\le r<2^a .
$$
Then $c$ is **not eventually periodic iff for every $a,d$ at least one progression gives a negative rectangle at some width**. Indeed success of all zero tests for just one pair of parameters gives a period $4q2^a$ from date $2^a$. Conversely, for a tail period $2^A b$ with $b$ odd, take $a\ge A$ large enough to pass the onset and $d$ with $b\mid 2^d-1$. All swaps preserve the tail phase. Every tested high address is positive, so the initial term in (2) is irrelevant.

For the actual single seed, use coordinatewise XOR with the same tests. For each $a,d$ at least one coordinate fails within the following widths.

| Observation | Use this $m$ in the width formula |
|---|---:|
| [Center and visible east bit](RULE30-NIM-SEAMS.md) | $d+3$ |
| [Two inner products and the XOR of two outer products](RULE30-NIM-18.md) | $d+10$ |

Indeed if all tests vanished, the prefix of length $2^{a+m}$ would have onset $T=2^a$ and period $p=4q2^a$. In the first case the decoder requires length at most $2T+2p$. In the second the marked strip requires at most $16\max(T,2)+140p$. Both are strictly too short.

For a proposed center period, every forced negative sign in the first row would have to come from the visible bit at sufficiently late aligned parameters. The second row forces signs on actual nonlinear products. Neither result currently transfers a negative sign to the center alone. Nor does one negative sign estimate the [four-read mean](RULE30-NIM-HESSIAN.md) needed for balance.

## Finite witnesses at minimum width

**FINITE-EXACT.** On the first $2^{24}$ center bits, every one of the 273 parameter pairs
$$
 0\le a\le20,\qquad 1\le d\le23-a
$$
has a negative rectangle at width $\max(4,d+1)$, the minimum needed for any test with four distinct positions and the required swap. We tried offsets 0 then 3, with residues $0\le r<\min(16,2^a)$ in increasing order. The sparse search uses either one or two ones in the starting address, with no background outside the two masks. First hits by $(s,r)$ were 264 at $(0,0)$, five at $(0,1)$, one at $(0,4)$ and three at $(3,0)$. These are first hits in that search order. No asymptotic estimate follows.

As a separate check on the classification, impose every width-10 equation (using a star for the spanning tree) for $1\le d\le5$ and offsets $0,s$ with $1\le s\le15$. Project the kernel onto the first 512 dates, eliminating high dates first. For every separation other than a power of two the dimension is already $q+k+3$. All the powers of two give strictly more. For offsets $0,1,2$ the dimension is $q+4$ throughout.

Run [the checker](rule30_nim_clocks.py) on the file generated in [the pivot experiment](RULE30-NIM-PIVOTS.md#reproduction) with the same shell variables.

~~~sh
python3 -B "$p/rule30_nim_clocks.py" "$d/bits"
~~~
