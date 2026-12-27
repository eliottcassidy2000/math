# Primitive gains of one missing pair on a circle and a diamond

**PROVED here.** The two gains at a missing tournament pair fill exactly the nonnegative integer pairs of equal parity except $(0,0)$. Every positive pair allowed by this rule occurs with a common unique directed Hamiltonian cycle in the two orientations. On primitive gains, the one-eighth wedges of a circle and a diamond separate the two odd prime-power classes by parity. This gives a formula for the number of primes between consecutive squares. **OPEN here.** Uniform positivity of that formula and the inverse problem for a prescribed absolute path count.

## The literal square of matrix entries

Delete both directions between $u,v$ in a tournament. Set those two adjacency entries to $i,j$, in the order $u\to v,v\to u$, and let $H_{ij}$ count directed Hamiltonian paths. Then
$$
 (H_{00},H_{10},H_{01},H_{11})=(h,h+a,h+b,h+a+b).
$$
Indeed, no path uses both directions, so $a,b$ count the paths using each respective entry. This explains both inequalities and the [one-defect balance identity](../matrix_tiling_trijection_five_states_20261205/README.md). Two distinct arc reversals have a [different mixed difference](../metagraph_fold_and_tunable_mixed_switch_20261203/README.md).

**Necessity.** [Rédei's theorem](https://arxiv.org/pdf/2307.05569#page=50) gives both middle counts odd, hence $a\equiv b\bmod2$. To see $a+b>0$, choose a Hamiltonian path on the remaining vertices. Just before the first site beaten by either marked vertex, insert the two marks consecutively, ending with a mark that beats that site. Its predecessor, if present, beats both marks. If no such site exists append the two marks. One orientation always works.

**Construction.** Take a transitive spine of $m+1$ vertices and an apex $u$. Mark one spine site $v$. Record a 1 if the apex beats an unmarked site and write the spine as $P\,v\,S$. Let $y$ be the binary value of $P$ and $x$ that of the reversed, complemented $S$. Empty words have value zero. Then
$$
 a=x+1-(y\bmod2),\qquad b=y+1-(x\bmod2).
$$
For $u\to v$ every prefix site precedes $u$. Choose a subset of suffix sites to move before $u$, keeping both parts in order. If nonempty its last site $i$ in the suffix must beat $u$, giving $2^{i-1}$ choices. If empty, the last prefix site must beat $u$ or be absent. Reverse the path and all arcs for the other count. This separates the two gains behind the [one-site flip formula](../chanpak_mixed_defects_20261115/SINGLE_SITE.md).

For positive gains, both binary addresses have at most $1+\lfloor\log_2\max(a,b)\rfloor$ digits each. For odd $a,b$ take $(x,y)=(a,b)$ or $(a-1,b-1)$. For even $a,b$ take $(a-1,b)$ or $(a,b-1)$. Keep only nonnegative addresses. These exhaust the possibilities by the two parity bits. For positive gains one choice has $x,y>0$. Use both binary addresses without leading zeroes. The apex beats the first site and loses to the last, so both orientations contain the cycle from the apex along the spine and back. It is unique since deleting the apex leaves a transitive spine.

**Matrix orbits.** Keep the marks ordered and require the remainder after deleting $u$ to be transitive. Group by simultaneous permutations of the $m$ unmarked rows and corresponding columns. Only the identity fixes a matrix because the spine order is intrinsic. Burnside thus cancels the $m!$ labelings. With $\ell(z)$ the bit length and $\ell(0)=0$, the exact number of classes with specified gains is
$$
 \sum_{(x,y)\text{ as above}}\max(0,m+1-\ell(x)-\ell(y)).
$$
Each summand counts the available splits into prefix and suffix, including padding. Geometric rotations below act on the **gain coordinates**. A rotation of a drawn adjacency matrix need not preserve its graph.

**Absolute baseline.** To recover what the gains omit, set
$$
 L(0)=0,\quad L(2z)=L(z)+z,\qquad
 L(2z+1)=L(z)+1-(z\bmod2).
$$
Then $h=2xy+L(x)+L(y)$. For a split of the spine into sites before and after the apex, suppose the last site before it is later in the spine than the first site after it. The latter must carry 1 and the former 0, with each intervening site independently assignable. Crossings from prefix to suffix therefore contribute $2xy$. Within the prefix, count each earlier 1 and later 0 with weight $2^{\text{distance}-1}$, plus one at the start of each run of ones for the ordinary cuts. Appending 0 adds the old binary value, and appending 1 adds the run-start bit. This gives $L(y)$, and reversal with complementation gives $L(x)$ in the suffix. All cuts touching the mark next to the apex are excluded in $H_{00}$.

## What 1 and 8 construct

The inverse affine coordinates of $7,21$ under $z\mapsto2z+5$ are $1,8$. Their parities prohibit using them as the gains. As **addresses** $x=1,y=8$ they give the seven-vertex spine-plus-apex word $1000\,v\,0$ and
$$
                      (25,27,33,35).
$$
The middle heights occur also in the [27,31,33,37 two-reversal square](../chanpak_absolute_entropy_27_31_33/TRIPLE.md). Here they come from the two directions of one pair. For $r=2^k$, $k\ge1$, addresses $(1,r)$ give
$$
 (3r+1,\ 3r+3,\ 4r+1,\ 4r+3),\qquad (a,b)=(2,r).
$$
This follows from $L(2^k)=2^k$. Halving the gains gives $(1,r/2)$, a primitive point of squared norm $1+4^{k-1}$.


## Two eighth-wedges and their matching

For $q\ge2$ let $D(q)$ count primitive gains $0<a<b$ with $a+b=2q$, and $C(q)$ those with $a^2+b^2=2q$. Primitive means $\gcd(a,b)=1$, hence both gains are odd. Count distinct pairs once, without multiplicity from the choice of board. Each pair has the canonical positive-address construction $x=a,y=b$ without padding. Consequently one may equivalently count those canonical marked boards up to simultaneous relabeling. Independent sign changes and coordinate swap give eight sites per orbit, since the axes and diagonals are absent. No fractional wall weights are needed on these two sets.

* The diamond has $D(q)=\varphi(2q)/2$ by choosing $1\le a<q$ coprime to $2q$. The [incoming even-order calculation](../../../research/torus-square-exchange.md) identifies $U_{2q}=T(2q)/2^q$ for the number $T$ of unlabelled tournaments, and proves $D(q)\equiv U_{2q}\pmod 2$. Its primitive pairs are exactly the unequal odd cycle lengths in the surviving two-cycle terms of the normalized Burnside sum.
* The circle uses the integral version of the [eighth turn](../gauss_disk_two_metagraphs_20261208/README.md). Send $(a,b)$ to $(s,d)=((a+b)/2,(b-a)/2)$. Then $s>d>0$, $s^2+d^2=q$ and $\gcd(s,d)=1$. Conversely a primitive point at odd norm gives $(s-d,s+d)$, coprime because the entries are odd. Thus $C(q)=0$ for even $q$, and for odd $q$ it counts the primitive Gauss-circle orbits at squared radius $q$. The rotation includes a scale change by $1/\sqrt2$.

**A Burnside calculation with the actual wall.** For odd $q>1$, use the centered $q\times q$ binary matrix with ones where $ij\equiv\pm1\bmod q$. Independent signs identify these cells with the unit sign classes $[i]=\{\pm i\}$ since the column class must be $[i^{-1}]$. There are $D(q)$ classes, equivalently the diamond labels reduced modulo $q$ with the unique odd lift modulo $2q$. Transposition acts by inversion. Its fixed classes have $i^2=+1$ or $-1$ modulo $q$. Write $J(q)$ for the number of positive-root classes.

The negative-root classes are exactly the $C(q)$ circle points. Map a primitive point to $[s/d]$ modulo $q$. Both coordinates are units because their common divisor is one and $s^2+d^2=q$. The ratio squares to $-1$, and swapping coordinates preserves its sign class. Two points giving the same class, after a sign choice, have determinant divisible by $q$. Its absolute value is at most $q$, so they are collinear or perpendicular, in the same orbit.

For surjectivity fix a root $i^2=-1$. Among pairs $0\le s,d\le\lfloor\sqrt q\rfloor$, two give the same $s-id\bmod q$ by pigeonhole. Their nonzero difference $(S,D)$ has norm divisible by $q$ and at most $2q$. Equality forces $q=m^2$, $|S|=|D|=m$, whence $i\equiv\pm1\bmod m$, impossible since $m>1$ is odd. The norm is $q$. A common divisor $g>1$ of $S,D$ would make
$$
 S^2+D^2=(S-iD)(S+iD)+(1+i^2)D^2
$$
divisible by $qg$, also impossible. Take the wedge representative of the difference.

Consequently the [signed multiplication table](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md) has exactly
$$
                \frac{D(q)+C(q)+J(q)}{2}
$$
orbits under square symmetries. The correction counts the two types of fixed wall cells. Moreover $J(q)=2^{\omega(q)-1}$, by choosing $+1$ or $-1$ independently modulo each odd prime power and dividing by the global sign. Here $\omega$ counts distinct prime factors. Thus $D(q)+C(q)$ is odd exactly when $q$ is an odd prime power. Individually $D(q)$ is odd for $q=p^a$ with $p\equiv3\bmod4$ by the totient formula, and $C(q)$ is odd for $q=p^a$ with $p\equiv1\bmod4$. For even $q$ the only odd diamond count is at $q=2$.

This also resolves the prime test on the dyadic gain family above. For $k\ge2$, $q=1+4^{k-1}$ is odd, and all its prime divisors are $1\bmod4$ since $-1$ is a square at each. The given primitive point supplies a negative root. The negative roots form a translate of the positive roots, so $C(q)=2^{\omega(q)-1}$. The value $q$ cannot be a higher prime power. An even exponent would give a square strictly between consecutive squares. For odd exponent $e>1$, $p^e-1$ has the odd factor $1+p+\cdots+p^{e-1}>1$. Hence **exactly one primitive orbit is equivalent to primality on this family**. At $k=3$ this is $q=17$. The test does not bound how many prime values occur.

## What remains between squares

Let $w(q)=(D(q)+C(q))\bmod2$ with values in $\{0,1\}$. For every $n\ge1$,
$$
 \pi((n+1)^2-1)-\pi(n^2)
 =\sum_{n^2<q<(n+1)^2}w(q)
 -\#\{q\text{ in the interval}:w(q)=1,\ q=z^e,\ z,e\ge2\}.
$$
The correction counts distinct values. Only odd exponents $e\ge3$ need testing, at most one base per exponent because $z^{e/2}$ has successive gaps greater than one. Thus the correction costs $O(\log n)$ candidates for $n\ge2$. Already $27$ shows why the correction matters. Positivity needs control of the **individual shell parities**. The total area or even the exact aggregate of primitive lattice-site counts does not perform this per-shell reduction.

**FINITE-EXACT.** On the [first 25 primes](../first25_prime_bank_chanpak_harmonics_mersenne2047_20261208.md) through 97, the diamond marks 14 including 2, and the circle marks 11. Through 100 the five extra marks are $9,25,27,49,81$. Run `python3 check_wedge.py` for [the output](check_wedge.out). The [checker](check_wedge.py) independently counts paths for 321 marked words through seven vertices, checks all four matrix entries, tries the gain inverse through 100 per coordinate, enumerates the signed-product wedge for odd $3\le q\le99$, and checks the primality identity pointwise through 65,535.
