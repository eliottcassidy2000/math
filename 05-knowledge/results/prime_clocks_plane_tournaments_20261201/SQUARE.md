# Prime-square clocks: the cost of replacing a missing child

**PROVED.** Let $p\ge5$ be prime, $m=(p-1)/2$, and use the strict threshold $1/(2p)$ at denominator $p^2$. Starting from all $p$ children of a single signed speed modulo $p$, delete one child. The smallest number of speeds from other parents that restore coverage is
$$
 T(m)=1+\min\{|Q|:\ Q\text{ is a set of primes and each integer }m/2<n\le m
                    \text{ has a divisor in }Q\}.
$$
In particular $T(m)\sim m/(2\log m)$. If the added speeds must all come from a specified second parent, a different exact cost applies. The least such cost over second parents is $1+\lceil m/2\rceil$ for all sufficiently large primes. Thus unrestricted repairs and repairs within two parents have different growth rates.

**FINITE-EXACT.** For every prime $7\le p\le71$, no $p+1$ unit speeds cover the square clock without containing a full parent. At $p=5$ there is a six-speed exception. The unbounded prime-square question is open here. [Earlier seven-speed theorem and 5-adic hostile](../symmetry_growth_fibers_20261201/LRC.md) · [All septimal depths](../symmetry_growth_fibers_20261201/EIGHT-SPEEDS.md)

## Traces on a missing mask

Speeds and primitive times are units modulo $N=p^2$, identified up to sign. A **parent** is a signed unit class modulo $p$. Its $p$ lifts are its children. Multiplying all speeds by a common unit and permuting times by the inverse preserves coverage. Normalize the missing child to $1$. Its bad set is then $A=\{1,\ldots,m\}$ in positive signed representatives. Its siblings have disjoint masks and cover the rest of the clock. This follows because the $p$ children of a parent fill all $p$ points over every time parent, exactly once.

A speed $r$ meets $A$ precisely when $r=\pm a/b\bmod p^2$ for coprime $1\le a,b\le m$. This ordered pair is unique. Two candidate fractions would have $ab'\equiv\pm a'b\bmod p^2$. The positive products are at most $m^2$ and their sum is less than $p^2$, forcing equality of the reduced fractions. The trace of $r$ on $A$ is exactly
$$
       \{b,2b,\ldots,\lfloor m/\max(a,b)\rfloor b\}.
$$
Indeed at a hit $t\in A$ the congruence $at\equiv\pm b s\bmod p^2$ with $1\le s\le m$ must be the ordinary equality $at=bs$ by the same product bound. The only trace belonging to the parent of $1$ is $A$ itself, because $a\equiv\pm b\bmod p$ forces $a=b$. Quotienting by the parent loses this rational multiplier. At a square clock many other children have empty trace.

**Proof of the replacement formula.** To cover $1$ at least one outsider must have $b=1$, hence $a\ge2$. Every such trace is contained in the initial half $\{1,\ldots,\lfloor m/2\rfloor\}$, attained by $r=2$. Each outsider with $b>1$ covers only multiples of any prime $q\mid b$. The speed $r=1/q$ covers all multiples of $q$ in $A$. Thus replacing the outsiders by $2$ and primes' reciprocals can only enlarge their union, and the displayed hitting condition is both necessary and sufficient. All these speeds lie outside the given parent and are distinct modulo sign. Their number is at most $m<p$, so the construction has no full parent.

Every prime in $(m/2,m]$ is compulsory. Taking these primes together with every prime through $\sqrt m$ also covers the composites in the upper half. Consequently
$$
  1+\pi(m)-\pi(m/2)\le T(m)\le 1+\pi(m)-\pi(m/2)+\pi(\sqrt m).
$$
The asymptotic follows from the prime number theorem. The lower bound can be strict: at $m=5$, the upper half contains $3,4,5$ and forces $3,2,5$. In fact $T(5)=4$ while $T(6)=3$; the missing child costs less at modulus $13^2$ than at $11^2$. [Hadamard's prime number theorem](https://numdam.org/articles/10.24033/bsmf.545/)

For $p\ge7$ two outsider masks cannot cover $A$. In the formula a single prime would have to divide every upper-half integer, which includes two consecutive numbers. More generally every occupied parent of an exceptional $p+1$ cover must omit at least $T(m)-1$ children: pick any missing child and count the outsiders available to cover it. Equivalently there are at most $p+1-T(m)$ children per parent. At $p=5$, $T(2)=2$ and this obstruction is sharp.

## Two specified parents

Normalize the first parent to $1$ and let $g\ne1$ be the second signed class modulo $p$. Let $R_g$ be the subset of the $p$ children above $g$ whose masks meet $A$. These are the reduced ratios of the previous section having parent $g$. Write $h_g=|R_g|$. Every point of $A$ belongs to one child of $g$, so $1\le h_g\le m<p$.

**PROVED.** The fewest speeds forming a cover supported on these two incomplete parents is $p-1+h_g$. For the lower bound write each parent's children in the additive coordinate $\mathbb F_p$ of the kernel $1+pt\bmod p^2$. With one origin chosen over $g$, an omitted child from the first parent and one from the second have intersecting masks exactly when their coordinate difference belongs to the translated list $R_g$ in this kernel. If $D_1,D_2$ are their nonempty omitted sets, covering is equivalent to disjointness of $D_2-D_1$ and that list. Every clock point belongs to exactly one child from each parent. Thus Cauchy–Davenport gives $|D_1|+|D_2|-1\le p-h_g$, yielding the claimed lower bound. For equality, omit the single child $1$ from the first parent and select precisely $R_g$ from the second.

For completeness, the sumset inequality used here is $|U+V|\ge\min(p,|U|+|V|-1)$. When $|U|+|V|>p$, $U$ meets $z-V$ for every $z$. Otherwise if $U+V$ fits in $S$ of size $|U|+|V|-2$, the polynomial $\prod_{s\in S}(X+Y-s)$ vanishes on $U\times V$. The coefficient of $X^{|U|-1}Y^{|V|-1}$ must be zero by univariate Lagrange interpolation in each variable at this total degree. Instead it equals $\binom{|S|}{|U|-1}\ne0\bmod p$.

In particular $h_g\ge T(m)\ge3$ at $p\ge7$. This excludes every square-clock $p+1$ exception on at most two parents, including configurations where many children in one parent and many in the other were omitted. The finer parent-moment obstruction for larger supports uses simultaneous winding information. [Carry moments](SQUARE-MOMENTS.md)

## Which second parent is cheapest?

**PROVED, as $p\to\infty$.** For all sufficiently large odd primes,
$$
 \min_{g\ne1} h_g=1+\lceil m/2\rceil .
$$
Only the signed parents $2$ and $1/2$ attain this value. The assertion about minimizers is eventual: for instance $p=13$ has an additional minimizer, $g=5$.

Take an ordinary residue representing $g$. In the lattice $\Lambda=\{(x,y): y\equiv gx\bmod p\}$ each $1\le x\le m$ has exactly one partner $|y|\le m$. Directions of these points correspond to $R_g$: choose signs to make the ratio congruent to $g$, and use the uniqueness of the reduced ratio modulo $p^2$. Every direction has one primitive representative in the half-square. Thus $h_g/m$ is the fraction of the $2m$ nonzero signed lattice points in $[-m,m]^2$ that are primitive in ordinary integer coordinates.

Take a shortest nonzero sup-norm vector $u$ of height $d\le\sqrt p$ (apply the circular-gap argument to $0,g,\ldots,\lfloor\sqrt p\rfloor g\bmod p$). A common divisor of its coordinates would be prime to $p$ and could be divided out, so $u$ is primitive. Write $h$ for the smaller absolute coordinate, $1\le h<d$, since $g\ne\pm1$. Extend $u$ to a lattice basis $u,v$ of determinant $p$. On the line $jv+\ell u$ the square cuts out an interval in $\ell$ of length
$$
 L_j=\frac{2m}{d}\max\left(0,\min\left(1,\frac{(d+h)/2-|j|p/(2m)}{h}\right)\right).
$$
To see the formula use $\det(u,w)=jp$ and intersect the two restrictions on the coordinates of $w$ with the line. Its central length is $2m/d$ and its ends shorten linearly when $|j|p>m(d-h)$. A tangent contributes at most one endpoint as covered by the following error bound. Only $|j|\le d$ need be considered.

For $j\ne0$ a lattice point in the square on that line is primitive exactly when $\gcd(j,\ell)=1$. Indeed the basis determinant is invertible modulo every prime other than $p$, and a nonzero point of this square cannot have both coordinates divisible by $p$. Inclusion–exclusion over divisors of $j$ counts the primitive integers in the interval as $L_j\varphi(|j|)/|j|+O(\tau(|j|))$, where $\tau$ counts positive divisors. The central line gives exactly two primitive points. In the limit set
$$
 w_j=\max(0,\min(1,((d+h)/2-j)/h)),\qquad
 V(d,h)=\frac{2}{d}\sum_{j\ge1}w_j\,\frac{\varphi(j)}j .
$$
Then $h_g/m=V(d,h)+o(1)$ uniformly in $g$. Summing the interval errors gives $O(d(1+\log d)/m)$ since $\sum_{j\le d}\tau(j)\le d(1+\log d)$. Replacing $p/(2m)$ by $1$ changes each normalized length by at most $j/(2mh)$ and their contribution to the fraction by $O(d/(mh))$. Both errors tend to zero since $d\le\sqrt p$.

The weights decrease with $j$ and $\sum_{j\ge1}w_j=(d-1)/2$. Indeed their symmetric extensions are the lengths of intersections of $[-d/2,d/2]$ with $[j-h/2,j+h/2]$, divided by $h$. Their sum over all integer translates is $d$ by integration, since an interval of integer length $d$ contains $d$ shifted integers almost everywhere, and $w_0=1$. Moreover $w_1\ge3/4$ if $d\ge3$, with the least possible value at $d=3,h=2$.

Here is an elementary uniform lower estimate. Put $E(n)=\sum_{j\le n}(\varphi(j)/j-1/2)$. The product formula gives $\varphi(j)/j\ge1-\sum_{q\mid j,\ q\ {\rm prime}}1/q$. Summing yields $E(n)\ge n(1/2-\sum_q q^{-2})\ge n/50$. For the last bound, add $q=2,3,5,7$ and bound the odd tail using $1/121+1/22$ by integration; the total is below $0.48$. Thus $E(n)\ge1/2$ for $n\ge25$, and the same inequality for $1\le n<25$ follows directly from the product formula (checked in the replay). Summation by parts now gives
$$
 V(d,h)\ge \frac2d\left(\frac{d-1}{4}+\frac12w_1\right)
          \ge\frac12+\frac1{4d}\quad(d\ge3).
$$
The other bound $E(n)\ge n/50$ likewise gives $V(d,h)\ge(1/2+1/50)(1-1/d)$. Together these bounds keep $V(d,h)$ uniformly above $1/2$ for all $d\ge3$, by using the first through $d=50$ and the second thereafter. The uniform error therefore excludes all these parent ratios for sufficiently large $p$.

Finally $d=2$ is exactly $g=\pm2,\pm1/2$. For $g=2$ the signed rational slopes are $2$ up to $x=\lfloor m/2\rfloor$ and $2-p/x$ thereafter, all the latter slopes distinct. It gives $1+\lceil m/2\rceil$ directions. Inverting the parent ratio interchanges coordinates and preserves the direction count. This closes the minimization.

### Typical parents and the full limiting spectrum

**PROVED.** For a uniformly chosen nonidentity signed parent $g$, the fraction $h_g/m$ tends in probability to $1/\zeta(2)=6/\pi^2$ as the prime grows. Its entire set of possible limits, allowing $g$ to vary with the prime, is
$$
 \{1/\zeta(2)\}\ \cup\
 \{V(d,h):d\ge2,\ 1\le h<d,\ \gcd(d,h)=1\}.
$$
For instance $V(2,1)=1/2$, $V(3,1)=2/3$ and $V(3,2)=7/12$. Thus even when the number of available children tends to infinity, fixed rational parent ratios retain distinct limiting costs.

Indeed $\sum_{j\le n}\varphi(j)/j=n/\zeta(2)+O(\log(n+1))$ by expanding $\varphi(j)/j=\sum_{t\mid j}\mu(t)/t$ and estimating the tail of $\sum_t \mu(t)/t^2$. Summation by parts against the decreasing $w_j$ gives $V(d,h)=1/\zeta(2)+O(\log(d+1)/d)$ uniformly in $h$. Only $O(D^2)$ parents per prime can have shortest height $d\le D$, since each such direction has an integer representative inside the square of height $D$. This proves concentration. For any fixed coprime $(d,h)$, the parent given by the corresponding rational slope has that shortest height eventually: a competing vector of height at most $d$ has determinant with the fixed one of absolute value at most $2d^2$, divisible by $p$, so at large $p$ it must be parallel. Conversely, along any sequence admitting a limit, take a subsequence of constant short direction or one of increasing shortest height. These are the two cases above.

There is an exact independent check on the mean. Summing $h_g$ over **all** signed parents, including $h_1=1$, counts the distinct positive reduced fractions $a/b$ with $a,b\le m$ once each. The sum is therefore $2\sum_{b\le m}\varphi(b)-1$ with $\varphi(1)=1$.

## Exact search over all parent supports

**FINITE-EXACT.** Every exception would consist of distinct signed unit speeds, since removing a repeated mask would give a covering $p$-tuple and hence a full parent. There are $m$ time parents. Over each of them a $p+1$ cover must have exactly one double and all other hits single. Form the graph on the $p+1=2m+2$ chosen speeds joining any two masks that meet. It has at most $m$ edges and consequently at least two isolated vertices. Normalize one isolated speed to $1$. Every other selected mask must avoid its entire mask.

The search branches on the admissible speeds that hit a least-supported uncovered time. Removing earlier choices from later branches assigns every possible completion to one branch. As soon as a time parent has its one double, every further hit there must be fresh. Keeping that constraint for the rest of the search discards all completions that would have two doubles in the same time parent. Choosing the last child of a speed parent is excluded. At a leaf with $p+1$ speeds the program checks every time.

| $p$ | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 41 | 43 | 47 | 53 | 59 | 61 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Search nodes | 6 | 12 | 46 | 127 | 386 | 400 | 1,121 | 8,394 | 6,866 | 31,228 | 134,805 | 102,256 | 211,670 | 657,454 | 5,384,337 | 5,207,840 |

For primes above 64, the C++ replay uses a 128-bit digit mask (Clang or GCC) with the same branching rules. Each row below is a separate run.

| Prime | Search nodes | Exceptional covers found | SHA-256 of standard output |
|---:|---:|---:|---|
| 67 | 27,593,336 | 0 | `e5447f30f6fbdc2bb65ce997916832657add2bf0b96167aefc4841b2676d984a` |
| 71 | 53,518,239 | 0 | `1e473e1ba41c36310dbda8601d564a19d5662dd2fc6e891bf6e3bc9af3d97e79` |

Only $p=5$ has a witness, $\{1,3,4,6,7,8\}$ modulo $25$. An independent implementation using global collision counts and ordinary speed normalization reproduces nonexistence at $p=17,19,23$ in 20,752, 35,423 and 281,101 nodes. [Independent algorithm](../symmetry_growth_fibers_20261201/lrc_replay.py)

From this directory, run the following commands. The Python replay compares every signed-unit trace to its rational formula, independently optimizes both the prime hitting set and the actual outsider cover, builds the two-parent minimum covers and checks each primitive time through $p=61$.

```sh
c++ -std=c++17 -O3 -march=native square_replay.cpp -o /tmp/square_clock
/tmp/square_clock all
/tmp/square_clock 67
/tmp/square_clock 71
python3 -B square_replay.py
```

The SHA-256 digests of standard output are `88766ee1c928530e6f512bd2010ef6e229c6029ca28f787146f1c747eb90a3af` for the C++ `all` run through 61 and `a465d5b5597d111a96f0e6c213e22fa28f8910ffe465c21006c809752a36ee40` for the Python run.

The node counts concern only the square clock, unit speeds and the specified threshold. For larger primes the [five-parent exclusion](FIVE-SUPPORT.md) requires at least six parents, and the replacement formula requires at least $T(m)-1$ missing children in every occupied parent. [Exhaustive search](square_replay.cpp) · [Trace and construction checks](square_replay.py)
