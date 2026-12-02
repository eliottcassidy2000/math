# Recovering square-clock children from the counts at their parents

**PROVED.** At a prime square, the multiplicities of a covering $(p+1)$-tuple determine the complete histogram of its Fermat-quotient digits up to a common translation. There is an exact linear inverse. If some digit occurs just once among the integers $1,\ldots,(p-1)/2$, the parent counts determine **every selected child**, up to that same translation. This stronger conclusion also holds whenever $(p-1)/2$ is prime. The singleton condition holds at all 301 primes $5\le p\le2000$ by exact computation.

**FINITE-EXACT.** At every prime $73\le p\le509$ a putative exceptional cover has a signed parent with at most one child. At every prime $73\le p\le113$ a six-parent exception must break every nonidentity rotation of its parent multiplicity profile. The unrestricted question above 71 remains open. [Earlier square and deeper-clock results](../prime_clocks_plane_tournaments_20261201/README.md)

## Fixing the digit origin

Let $p\ge5$ be an odd prime, $m=(p-1)/2$, and $H=(\mathbb Z/p)^\times/\{\pm1\}$ the signed parent group of order $m$. Mark a signed unit modulo $p^2$ by its parent $g$ and its digit
$$Q(x)=(x^{p-1}-1)/p\pmod p.$$
The digit adds under multiplication. The $p$ children above each parent have distinct digits because $Q(1+pt)=-t$. Write $a(g)\in\{1,\dots,m\}$ for the signed representative and $f(g)=Q(a(g))$. A speed with coordinates $(g,s)$ hits exactly the time digit $f(gy)-s$ over time parent $y$ at the prescribed strict threshold $1/(2p)$. This follows by multiplying the time and speed to get the unique signed small representative $a(gy)$. [Square-clock digit observable](../prime_clocks_plane_tournaments_20261201/FIVE-GRAM.md)

Let $n_g$ be the speed multiplicities by parent, summing to $p+1$. Multiplying the whole tuple by the unique child of the identity of the appropriate digit makes $\sum_{(g,s)} s=0$ in $\mathbb F_p$, since translating all $p+1$ digits by $t$ adds $t$ to this sum. Use that normalization. Coverage forces a full field of time digits plus a unique repeated digit $e_y$ in each fiber. Its value is the sum of the digits of all hits, hence
$$e_y=\sum_g n_g f(gy)\pmod p.$$
The digit of every double time is now known **before choosing any children**. This is the first-moment identity for the repeated digit, with the residual clock rotation fixed globally. [Inherited moment equations](../prime_clocks_plane_tournaments_20261201/SQUARE-MOMENTS.md)

Let $A_j=\#\{g:f(g)=j\}$, $C_j=\#\{(g,s):-s=j\}$ and $D_j=\#\{y:e_y=j\}$. Summing complete fibers gives an exact integer circular convolution on $\mathbb F_p$,
$$A*C=m\mathbf1+D.$$
For a fixed speed, multiplication by its parent permutes the time parents, accounting for the translated copy of $A$. The polynomial $A(X)=\sum_j A_jX^j$ has no zero at any $p$-th root of unity. At $1$ its value is $m$. At primitive roots a zero would make its $p$ coefficients equal, since the minimal polynomial has every coefficient one, whereas their sum is $0<m<p$. Thus the equation uniquely recovers a rational vector $C$. An exceptional cover has distinct signed speeds, so $C$ must have integer entries in $[0,r]$, where $r$ parents are occupied, and sum to $p+1$. Distinctness follows from the equality case for $p$ covering speeds after removing a repeated speed. [Equality case and missing-child traces](../prime_clocks_plane_tournaments_20261201/SQUARE.md)

This histogram test is necessary at every prime. Passing alone can leave an impossible profile. For example it accepts every dense profile described below at $p=13$, where the inherited all-support theorem excludes exceptions.

## When the full inverse exists

Work on $G=H\times\mathbb F_p$, with multiplication in $H$ and addition in the second coordinate. Let $B$ be the indicator of $\{(h,f(h)):h\in H\}$. Let $U(g^{-1},-s)$ be the number of chosen speeds at $(g,s)$. The physical hit array on time coordinates is $B*U$. Under the normalization above, its prescribed value is
$$B*U(y,j)=1+1_{j=e_y}.$$
The parent sums of $U$ supply precisely its Fourier coefficients with trivial digit character. Every remaining coefficient is uniquely determined provided $B$ has no zero at a character with nontrivial digit component.

For a parent character $\chi$, primitive $p$-th root $\zeta$ and $t\ne0\pmod p$, the coefficient in question is
$$\sum_{j=0}^{p-1} b_j\zeta^{tj},\qquad b_j=\sum_{h:f(h)=j}\chi(h).$$
The cyclotomic degree formula and $\gcd(p,m)=1$ give $[\mathbb Q(\zeta_m,\zeta):\mathbb Q(\zeta_m)]=p-1$. Thus vanishing requires all $b_j$ equal. Some $j$ is absent since $m<p$, so all must vanish. A single populated level of size one contradicts this for every $\chi$ simultaneously.

There is also an unconditional case. If $m$ is prime, every nontrivial $\chi$ takes each $m$-th root exactly once. A nonempty subset of those distinct roots sums to zero only when it is the whole set, by the degree-$m-1$ cyclotomic polynomial. Vanishing would therefore make $f$ constant. Since $f(1)=0$, the signed interval $1,\ldots,m$ would be the entire kernel of $Q$, a subgroup of order $m$. It contains $2$ and $m$, while their signed product modulo $p^2$ is $2m>m$. The trivial parent character has a nonempty level with positive sum. This proves full invertibility on all the required components when $m$ is prime.

Under either condition, solve the displayed convolution together with the specified parent sums, over the rationals. A profile of distinct signed speeds is realizable **if and only if** this solution has all entries in $\{0,1\}$. Indeed the parent-constant Fourier equations of the convolution already hold because the input supplies $p+1$ at every time parent. The other Fourier equations have unique solutions, and a binary solution defines a literal covering speed set. Its sum of speed digits must be zero by the first-moment equality. For an exceptional cover, also require every $n_g<p$. This separates existence from reconstruction and applies to any number of occupied parents. For the behavior of the Fermat-quotient observable on consecutive integers more generally, see [Shparlinski, *Fermat quotients: exponential sums, value set and primitive roots*](https://arxiv.org/abs/1104.3909).

## Two unrestricted multiplicity tests in previously open ranges

**All parents used at least twice.** The uniform baseline two consumes $2m=p-1$ speeds. Thus exactly two extra speeds remain. Up to common parent multiplication and exchanging these extras, their parents are $1,g$, with $g$ identified with $g^{-1}$. The constant contribution $2\sum_hf(h)$ to $e_y$ only translates the histogram. The excess histogram is therefore read directly from $f(y)+f(gy)$. There are $1+\lfloor m/2\rfloor$ profiles per prime. Over the 77 primes $73\le p\le509$ all **5,515** profiles fail integer histogram recovery. No child assignment is searched.

**Six occupied parents with rotationally symmetric counts.** A nonidentity rotation preserving a multiplicity profile has order dividing both $m$ and its total $p+1$, hence has order two and requires $p\equiv1\pmod4$. Use exponent coordinates on cyclic $H$. The six occupied parents form three pairs separated by $L=m/2$. Assign equal counts $x,y,z$ within the three pairs, with $x+y+z=(p+1)/2$ and all positive. Up to common rotation of the three supports modulo $L$, enumerate these positive assignments. Translating the support permutes the time parents and preserves the histogram test. Restoring labeled support multiplicities gives exactly $\binom L3\binom{(p-1)/2}2$ profiles. No symmetry in the individual chosen child sets is assumed.

| Prime | Rotational support classes | Labeled multiplicity profiles | Profiles passing |
|---:|---:|---:|---:|
| 73 | 46 | 514,080 | 0 |
| 89 | 70 | 1,456,840 | 0 |
| 97 | 85 | 2,283,072 | 0 |
| 101 | 92 | 2,817,500 | 0 |
| 109 | 109 | 4,185,675 | 0 |
| 113 | 117 | 5,045,040 | 0 |

The replay inverts the digit convolution at an auxiliary prime $q>p+1$ with a primitive $p$-th root, explicitly verifying $A*A^{-1}=\delta_0\pmod q$. Since every legitimate digit count is in $[0,r]$, one residue above $r$ excludes the profile. Candidates surviving every such test are checked for their total and the original integer convolution. An independent literal test at $p=5$ enumerates all six-speed subsets, solves the complete rational system, and recovers the normalized exceptional set $\{1,3,4,6,7,8\}$ with counts $(3,3)$ along with the four other possible labeled occupancy vectors.

Run `python3 -B pplus_check.py` in this directory. The tests establish their stated finite scopes and the inverse theorems above. The general existence of a singleton Fermat-quotient level on the signed interval, and full reconstruction at every prime without it, remain unresolved here.
