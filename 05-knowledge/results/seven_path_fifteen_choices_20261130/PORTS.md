# A gain of two confined to open paths, with any odd number of closing tilings

**PROVED.** At every odd order $n=2p+1\ge7$ there are two rigid tournaments differing at a single arc. They share their unique directed Hamilton cycle, hence the same $n$ ordered Hamilton paths close on each side. The total path counts are
$$
                 E_p-2^{p-2}-1,\quad E_p-2^{p-2}+1,
        \qquad E_p=2^{p-1}(2^p-1).
$$
All the gain is carried by open paths. At order seven the totals are 25 and 27 and there are seven closing presentations on each side. At order 21 the same construction has 21 closing presentations on each side. These are sectors within ordinary isomorphism classes. Requiring the path to close prescribes the seventh arc when $n=7$.

## The two widths

Let a tournament on $m$ ordinary vertices have a marked exit label $r$ and a marked entry label $s$, possibly equal. Add low and high vertices $L,U$: $L$ beats only $r$, $U$ loses only to $s$, and $U\to L$. Replace $L,U$ by transitive blocks of positive widths $u,v$ with their old external contacts. On any spanning path all but the final run of $L$ must exit through the same ordinary vertex $r$. Likewise all but the initial run of $U$ must have come from $s$. Thus each block is visited once or twice. A single visit has a unique filling. Two visits to a transitive block have $2^u-2$ fillings, one per ordered partition into two nonempty sets. Consequently the full path count is
$$
 H=h+aX+bY+cXY,\qquad X=2^u-2,\quad Y=2^v-2,
$$
where $h,a,b,c$ are nonnegative integer counts of compressed paths with run counts $(1,1),(2,1),(1,2),(2,2)$ for $L,U$. Widths $(1,1),(2,1),(1,2),(2,2)$ determine all four. In a cycle each block has just one run because every run needs its external exit or entrance. Therefore **the Hamilton cycles at all widths are precisely the expansions of the original cycles**. This is a restricted use of the [two-run homogeneous-port calculus](../chanpak_e61_compact_volchkov_20261122/OFFSET-NEXT.md).

For the claimed pair take the transitive core $0,1,2,3$ in ascending order, $r=0,s=1$, and reverse $0\to2$. The coefficients on the two sides are
$$
        (15,11,5,4),\qquad(15,9,6,4).
$$
They can be read by listing spanning paths at the four small widths. The unique cycle at width one is $0,1,U,2,3,L,0$ on both sides. The gain is $Y-2X$. It is $+2$ exactly when $v=u+1$ and $-2$ exactly when $u=v=2$. Indeed the negative case gives $2^v=4(2^{u-1}-1)$ for $u\ge2$. Taking $u=p-2$ and $v=p-1$ gives the stated counts. The exceptional equal-width flip has counts 63 and 61 on eight vertices, again with the same cycle.

Both sides are rigid at every width. Before the flip the consecutive pair $\{2,3\}$ is one transitive block. After the flip $\{2,U\}$ is one transitive block. Contract this block in each six-vertex source. The respective five-vertex quotient row masks, with the indicated vertex deleted from the original order $(0,1,2,3,L,U)$, are $(6,28,8,1,13)$ after deleting $3$ and $(10,28,25,16,1)$ after deleting $U$. Both have score multiset $(1,1,2,3,3)$: a vertex of unique score and two ordered pairs of tied scores force rigidity. Each quotient is prime, as can be checked on its ten pairs, ten triples and five four-sets by finding an outside vertex distinguishing two members. In an inflation of a prime tournament of order $\ge3$ the blocks are intrinsically the maximal proper modules. Indeed any module meeting multiple blocks must project to a quotient module; a module projecting onto every block cannot omit a vertex in a partially met block since that vertex has both an incoming and an outgoing neighbour among the other quotient blocks. The quotient and the transitive blocks are rigid, giving the claim. [Finite certificate](port-witnesses.py)

## What can be done starting from the 55 paths with 21 closing cuts?

**PROVED with a finite coefficient census.** The seven-vertex sources with $h=55$ and three cycles yield just the following width polynomials in this grammar, up to exchanging the two widths:
$$
          55+41X+25Y+18XY,\qquad 55+25X+23Y+10XY.
$$
All keep three cycles, so the number of closed ordered paths is $3(5+u+v)$. At width $(1,1)$ this gives precisely 21 closed and 34 open. At every larger width the number of open paths exceeds twice the number of closed paths: writing $k=u+v-2\ge1$, the total is at least $55+46k$ while three times the closed count is $63+9k$. Thus the consecutive Fibonacci split occurs only at the original width.

Among **all** these sources, widths and single flips inside the five ordinary vertices, there is exactly one pair of heights differing by two, namely **137 and 139**. It occurs at $(2,1)$ or $(1,2)$. For an explicit witness use $r=0,s=1$ and order the core $0,\ldots,4$ forward except for $3\to1$. Reverse $0\to4$ after doubling $L$. The coefficient vectors are $(55,41,25,18)$ and $(67,36,30,16)$. The three original cycles starting at zero have internal orderings
$$
 (0,1,U,2,3,4,L),\quad(0,2,3,1,U,4,L),\quad(0,3,1,U,2,4,L).
$$
All three survive the flip. Expanding the block gives the same 24 closing paths and therefore 113 and 115 open paths. Both eight-vertex tournaments are rigid because their respective path counts, 137 and 139, are prime and exceed eight, and the automorphism group acts freely on their ordered paths.

For completeness at unbounded widths, put $V=2^v$, $W=2^u$. The gain condition at each base pair becomes $cWV+aW+bV+d=0$. For $c\ne0$, factor
$$
     (cW+b)(cV+a)=ab-cd .
$$
A nonzero right side has finitely many divisors, and zero gives coordinate lines that can be tested for positive dyadic widths. For $c=0$ and $d\ne0$, if $a,b$ are nonzero at least one width is at most $v_2(d)$. For $c=d=0$ a nonconstant equation either has no solution or gives a diagonal ray. The constant and single-variable cases are direct. Checking these cases leaves exactly the two width pairs shown. [All-width calculation](port-search.py)

## The exact square-root error in this family

**PROVED with finite coefficients.** Take any $1\le m\le6$, any ordinary core of order $m$, and any single arc reversal inside it, with the same marked labels and the same positive widths on both sides. Over all such gain-two flips the closest midpoint to $E_{61}$ is exactly
$$
                              E_{61}-2^{59}.
$$
Moreover the closest midpoint is exactly $E_p-2^{p-2}$ for every sufficiently large integer $p$. The four-site core above attains it for every $p\ge3$. This extends the [single-block square-root obstruction](../nine_wedge_cube_e61_20261129/ONE-PORT.md) to this family with two independently variable blocks. The unrestricted target remains open.

For $p=61$ search widths through $2p$ using nonnegativity in $X,Y$. An active width exceeding this bound makes at least one endpoint exceed $2E_p+2$, already farther than the exhibited flip. If inactive at both ends at that setting it can be set to one. Holding $u$ fixed makes the gain linear in $Y$, determining $v$ or leaving it free. In the free case the midpoint is linear and nondecreasing in $Y$, so the two dyadic widths surrounding the target suffice. All cores and marks are covered by fixing $r=0$, $s=0$ or $1$ and scanning the labelled core masks.

Here is the large-exponent argument. Write the lower-side candidate polynomial, with either orientation chosen as reference, as
$$
 H=cWV+AW+BV+D,\qquad A=a-2c,\quad B=b-2c,\quad D=h-2a-2b+4c.
$$
In the entire census the absolute values of these four coefficients are at most 175. Consider any infinite sequence of competing midpoints within $2^{p-2}$ of $E_p$, fixing both coefficient vectors along a subsequence. The signed difference is some fixed $\pm2$ there.

If one width is bounded, fix it on a subsequence. An affine function of a single power of two can be this close for large $p$ only if its leading term is exactly $2^{2p-1}$, by dyadic discreteness. Its constant correction then misses by $2^{p-1}+O(1)$. When $c=0$ the coefficients of $W,V$ are nonnegative. For bounded width difference the same one-power argument applies. For unbounded width difference the larger nonzero term must equal $2^{2p-1}$ since the other is of smaller order. The nonnegative second term leaves an error at least $2^{p-1}+O(1)$. This also treats a missing term.

It remains to let both widths tend to infinity with $c>0$. Since $H/(cWV)\to1$, discreteness forces $cWV=2^{2p-1}$ eventually and $c$ to be a power of two. Write $u=p+i,\ v=p+j$, so $i+j=-1-\log_2 c$. If one offset diverges positively then the other tends to negative infinity. In $(H-E_p)/2^p$ the larger linear term either diverges or has zero coefficient, in which case the ratio tends to $1/2$, exceeding $1/4$. Thus pass to constant offsets. The other endpoint must have the same mixed coefficient, the same linear combination on that ray, and a constant differing by exactly two. Competitiveness implies
$$
                  |A2^i+B2^j+1/2|\le1/4.
$$
For $t=2^i\ge1$ the resulting $1/4\le |At+B/(2ct)|\le3/4$ gives $t\le350$: if $A\ne0$ use $t\le3/4+175/(2c)$, and otherwise use the lower bound. Apply the same argument with $i,j$ exchanged. Hence $-16\le i,j\le8$. Checking this finite range for every edge gives only the normalized slope $-1/4$ and midpoint constant zero. Every competing infinite sequence therefore has a subsequence on precisely the exhibited midpoint; an infinite sequence of other competing midpoints is impossible. This establishes the eventual optimum.

Reproduce from this directory with the commands below. Mask bits for ordinary edges run lexicographically from the least significant bit, with one indicating the backward direction. The cap of six refers to the ordinary vertices before adding the two ports.

~~~sh
c++ -std=c++17 -O3 ports.cpp -o /tmp/seven-ports
python3 -B port-search.py /tmp/seven-ports --max-core 6 --exponent 61
python3 -B port-search.py /tmp/seven-ports --max-core 6 --classify
python3 -B port-witnesses.py
~~~
