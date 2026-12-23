# Two golden words and a movable four

**PROVED, using the cited Fibonacci digit estimate.** Put $\phi=(1+\sqrt5)/2$.
Fix $t\ge1$ and $0<\epsilon<1/4$. On each side of every sufficiently large
$X$, within $X^{3/4+\epsilon}$, there are
$$
       \gg_{t,\epsilon}
       \frac{X^{(\epsilon/2)\log_2\phi}}{(\log X)(\log\log X)}
$$
distinct integers $N$ with no prime factor through $X^\eta$ for some
$\eta>0$. Each has $t+1$ distinct ordered pairs of **primitive** ports at
both $N$ and $7N$, at exact error zero. Transfer $t$ copies of the
[strong four](chan-pak-movable-four.md) of profile $(5,32)$ across the cut.
All hosts are strong. Both underlying inputs use only binary words with
no adjacent ones. The ordinary cores have $G=1$. We do not assert that
the extended inputs have content one.

The [unrestricted window bound](chan-pak-transferred-windows.md) has smaller
windows. Here the point is a restricted language, a sharp obstruction with
one choice of fixed blocks, and its repair with two. Even the unrestricted
union of these **two** word families misses almost all primes.

## 1. A real obstruction in the transfer tensor

For positive even legal words $U,V$ write
$$
  (h,u)=(1+f(U),1+U),\quad (H,v)=(1+f(V),1+V),\quad
  f(0)=0,\quad f(2w+i)=f(w)+(1-i)(w+(w\bmod2)).
$$
These are the two [binary apex ports](chan-pak-zero-fiber.md#reproduction).
The complemented digits in low-first order start with one and end in zero,
so the cores are strong. Use the [paired appendages](chan-pak-paired-central-sieve.md#1-intact-blocks-that-multiply-the-two-summands-by-seven)
with products $(A,D)=(2629,662336)$ in the first lane and $(7A,7D)$
in the second. Add $t$ movable fours and $j$ copies of the six-vertex
strong board of outgoing masks $(6,60,56,49,33,1)$ and profile $(23,296)$.
The last copies can stay left. The two answers are $N,7N$ with
$$
  N=a_j hH+b_j uv,\quad a_j=A5^t23^j,\quad b_j=2D\,32^t296^j.
$$
These are the diagonal entries of a two-coordinate bilinear form.
Both terms survive every transfer individually. The first left coordinate
records the number of fours assigned left. The strong-host argument
of the paired construction still applies. We take $j\in\{0,2\}$.

Write $2^n\le U<2^{n+1}$ and $2^m\le V<2^{m+1}$.
The high factors $U/2^n,V/2^m$ lie in $D_0=1+C/2$, with $C$ the binary
fractions without consecutive ones. In particular they lie in $[1,4/3]$.
By $0\le f(U)\le U$ and the same inequality on the other side, whenever
both widths grow,
$$
 b_j\le N/2^{n+m}\le (16/9+o(1))(a_j+b_j)<2b_j .
$$
Hence **one fixed choice** of $j$ leaves a macroscopic gap every octave.
The same is true for a single lane without paired appendages, $A=D=1$,
since $a_j/b_j\le5/64$. Allowing bounded widths on one side introduces
sparse exceptions to the gap argument, so the gap is stated for growing
widths. In either case, with both charts allowed the total number of
words with $N\le X$ is $O_t((\log X)X^{\log_2\phi})$, by summing
$O(\phi^{n+m})$ over the possible widths. This alone rules out full
prime coverage here.

## 2. Off-diagonal products cover an interval

The product $D_0 D_0$ contains $[1,14/9]$ and misses $(14/9,25/16)$.
Indeed each cylinder $[a,a+w]$ has children with hulls
$[a,a+w/2]$ and $[a+3w/4,a+w]$, starting at $a=1,w=1/3$.
The top split gives the asserted hole by comparing the mixed and
two-right products. This is a different orientation from the
[complemented chart](chan-pak-zeckendorf-two-charts.md#a-sharp-interval-criterion-for-two-golden-ends).

Here is why products of the two **different** children fill their whole
product hull. Start with those disjoint intervals. Repeatedly split the
wider interval, breaking ties in favor of the one farther left. A split
of $[a,a+w]$ against $[b,b+z]$ leaves no product gap if
$$
             z/b\ge w/(4a+2w).
$$
The widths have ratio one or two initially. In either case the condition
holds since the endpoints lie in $[1,4/3]$. After a split the ratio is
again one or two, except for choosing the right child at a tie. The wider
interval then lies to the right of the narrower one and has four times
its width, so the same condition still holds. Splitting this wider one
restores ratio one or two. Thus every target can be retained forever,
with both widths tending to zero. For all-left ancestors $[1,1+w]$,
$w=2^{-i}/3$, this fills
$$
       [1+3w/4,(1+w/2)(1+w)] .
$$
Successive intervals overlap, and $1$ is attained.

Put $r=a_0/b_0\le 5/64$ and note the stronger paired bound
$r\le 5A/(64D)<1/1000$. Shifting the total width by 16 bits makes the
ratio of the two starts
$$
  R=\frac{(37/32)^2+r(23/256)^2}{1+r},\qquad 9/7<R<14/9.
$$
Thus $[1,14/9]$ and $R[1,14/9]$ cover $[1,2]$.
One chart fails and two suffice in the limiting real problem.

## 3. Keep the high product while moving zeroes

Use the preceding cover at a real center $Y\asymp X$. Choose $j=0$ or $2$,
an integer $l=\log_2 X+O_t(1)$, and $d_1,d_2\in D_0$ giving
$Y=(a_j+b_j)2^l d_1d_2$. Write $B=\log_2 X$, and let
$w=\lceil(1/4-3\epsilon/4)B\rceil$.
Choose $n+m=l$ with $n=(1/2-\epsilon)B+O(1)$ and $m=(1/2+\epsilon)B+O_t(1)$.
For each word fix its leading digit and $w$ fractional digits from the
corresponding $d_i$, then append 010, then $L=\lfloor\epsilon B/2\rfloor-O_t(1)$
free legal digits and enough final zeros to reach lengths $n+1,m+1$.
The 010 ensures at least two ones. Finally transfer $s$ terminal zeros
from $V$ to $U$, for $0\le s\le\lfloor\epsilon B/8\rfloor$.

The terminal zero counts $k_U,k_V$ satisfy
$k_U\ge w-O_t(1)$ and $k_V\ge(1/4+\epsilon)B-O_t(1)$.
The difference $d(W)=W-f(W)$ is positive for these words and unchanged
by appending terminal zeros. Indeed on even arguments
$d(2z)=d(z)-(z\bmod2)$, and on odd arguments $d(2z+1)=z+1+d(z)$.
A final zero in the free field is unnecessary. After the
first appended zero all further zeros leave
$d$ unchanged. In particular $0<d(W)\le 2^{n_W+2-k_W}$ when $n_W$ is
the final leading-bit position. Thus both normalized coordinates of
each port differ from $d_i$ by $O_t(2^{-w})$ and
$N=Y+O_t(X^{3/4+3\epsilon/4})$. Placing $Y=X\pm X^{3/4+\epsilon}/2$
gives the asserted sides. Bounded errors in the digit counts can be
absorbed by shortening $L$ by a fixed number of sites.

For each fixed $s,V$, if $\gcd(a_jH,b_jv)=1$ then $N$ determines $U$
among these words. In fact $v\gg_t X^{1/2+7\epsilon/8}$ whereas
$h\ll X^{1/2-7\epsilon/8}$, so reduction modulo $b_jv$ determines
$h$ and subtraction determines $u$. We next ensure the requisite gcds.

## 4. The direction of the arithmetic sieve

Choose the free fields uniformly and independently. All probability
bounds below are uniform in $s$ unless averaged explicitly. Write
$P$ for the product of the distinct odd primes in $7a_j b_j$.
Prescribe $u,v,h,H$ to be units modulo $P$ with $N$ also a unit there.
One can take $u=v=H=1$ and choose $h$ locally to avoid a single value
when $a_j$ is a unit. Otherwise $b_j$ is a unit.

We use [the Fibonacci word sieve, (1) and section 2](chan-pak-twelve-count-sieve.md#1-keeping-the-address-distribution-in-the-main-term).
For either word $W$ and any odd $q\le2^{\delta L}$, the mass at any
joint residues $(W,f(W))=(x,y)$ with $4\mid f(W)$ is
$$
     \Pr(W=x\bmod q)/(2q)+O(2^{-\gamma L}).
$$
Use $4\mid f(W)$ as an additional test throughout. At fixed $P$ all
the prescribed address classes have mass bounded below as in the linked
section 2, by using a constant number of separated digits. Thus any
prescribed fixed tests above have positive mass. If at every address
one excludes exactly $r_p$ cost residues modulo each varying prime
$p\nmid 2P$, the intersection probability of the bad events at $p\mid d$
for squarefree $d$ conditional on the fixed tests is
$\prod_{p\mid d}(r_p/p)+O_P(d^2 2^{-\gamma L})$, directly by summation.
Consequently the same fundamental lemma as there gives two-sided bounds
by constant multiples of the local survival product for $r_p\le2$,
up to $Z=X^\eta$ for sufficiently small fixed $\eta>0$.
The errors sum to an exponentially small bound up to a small fixed power
of $X$. We also use the upper bound with some primes omitted.

Let $T=(\log X)^{10}$. Restrict each vertex by the fixed tests and by
requiring its Hamilton count to be a unit through $T$. Call these
vertices eligible. Each side has eligible fraction $\gg1/\log T$.
Among eligible vertices, discard all imprimitive ports.
The total deleted fraction on either side, averaged over $s$, is
$O_{t,\epsilon}(1/\log X)$, as follows.

* For $T<p\le Z$, one has $\Pr(p\mid W+1)\ll p^{-\log_2\phi}$.
  Fix all but the last $\lfloor\log_2 p\rfloor$ free digits. Their
  possible integer values are distinct modulo $p$ even after the
  terminal multiplication. Either boundary bit permits
  $\gg\phi^{\lfloor\log_2 p\rfloor}$ choices. The joint estimate
  therefore bounds the simultaneous zero probability by
  $O(p^{-1-\log_2\phi}+2^{-\gamma L})$. Sum over $p$ and shrink
  $\eta$ if needed.
* For $p>Z$ fix the word before its terminal zeros. A common prime
  must divide the **same nonzero integer** $d(W)$ for every shift.
  There are only $O_\eta(1)$ candidate primes. For each, $p\mid W+1$
  restricts the terminal zero count to one class modulo
  $\operatorname{ord}_p(2)\ge\log_2(p+1)$, costing a bounded number
  of shifts. This proves the average bound. Fixing the shift before
  this step would not be justified.

Choose one common shift with both deletions bounded by the indicated
order. For each surviving right vertex count eligible left neighbors
for which $N$ has no prime factor through $Z$. Outside $2P$ and up to
$T$, exclude $p\mid h$ and $p\mid N$, padding to two forbidden costs
at each address if needed. Between $T$ and $Z$, exclude one cost
where $p\nmid H$. When $p\mid H$, primitivity gives $p\nmid v$,
so delete all $p\mid u$ separately. This last deletion costs
$O((\log X)T^{-\log_2\phi})$ by the address estimate and the number of
prime factors of $H$. Thus the available left fraction is
$\gg1/((\log T)(\log X))$.
For any eligible left vertex, including a deleted one, the corresponding
upper bound on the right fraction requiring just rough $N$ and the fixed
tests is $O(1/\log X)$. Indeed omit primes dividing $h$ from the
one-cost sieve, which loses a bounded factor since they exceed $T$ and
are $O(\log X)$ in number. Hence deleting the bad left vertices costs
$O(1/(\log X)^2)$ of the entire rectangle. This is negligible versus
$\gg1/((\log T)^2\log X)$ surviving before that deletion.
In fact the bad-left cost is negligible even compared with the lower
bound per surviving right vertex. Thus at least one right vertex retains
$\gg \phi^L/((\log T)(\log X))$ distinct left neighbors.

All surviving core pairs have the required gcd: $a_j,b_j$ are coprime,
$v,H$ primitive and both are units on $P$. The same checks on the left,
together with coprimality inside each paired appendage, prove primitivity
for every allocation of the fours. The preceding recovery modulo $b_jv$
proves distinctness of the output integers. The cores have $G=1$ since
their first counts avoid every prime through their order. The sieve
does not test the ordinary second slot counts at the first multipliers
of the appendages. The asserted content conclusion concerns the cores
only. This proves the theorem.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_golden_four.py`.
The checker uses actual apex inputs, verifies the two profile masks and
phase inequalities, and tests the tail and gap arithmetic on finite words.
