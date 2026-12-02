# Which speed sets block a prime-power clock?

**PROVED.** At threshold $1/(2p)$, exactly $p$ unit speeds block every primitive time of denominator $p^k$ precisely when they exhaust the signed lifts of a single speed class modulo $p^{k-1}$. This holds for every odd prime $p$ and every $k\ge 2$. Consequently the same $p$ unit speeds can block at most one such depth. The proof classifies all tiling complements of a transversal in a finite abelian group with cyclic Sylow $p$-subgroup.

**Subsequent closure in this packet.** The [eight-speed theorem](EIGHT-SPEEDS.md) extends the septimal equality classification through one extra unit speed at every depth. §§6–7 record the reductions that led to the overlap proof.

At $p=7$ the threshold is the one in LRC(14). A good clock numerator gives an actual rational witness. Failure on one denominator is compatible with success on the next. The repository's general LRC(14) obligation remains **OPEN**.

## Inheritance and question

[THM-4335, owner permutations and component addresses](../../../01-canon/theorems/THM-4335-lrc14-owner-permutation-component-address-and-minority-renewal.md) recognizes failure by an owner permutation on each core-safe sheet. [THM-773, prime-seven sheet monodromy](../../../01-canon/theorems/THM-773-prime-seven-sheet-monodromy-and-tournament-fibre.md) recognizes that permutation at one phase by finite-field moments. Its strict convention at a half-integer matters. [THM-2058, primitive deck and longitudinal fibers](../../../01-canon/theorems/THM-2058-primitive-phase-packets-and-deck-fan-intervals.md) separates reduced phase orders. [THM-2050, period-14 top germs and global loneliness](../../../01-canon/theorems/THM-2050-period14-top-germs-do-not-determine-global-loneliness.md) supplies the warning that local data can miss a global escape. Here the question is which *same* speed labels can realize simultaneous failure at **every** primitive numerator of a fixed prime-power denominator. The extra coordinate is the signed speed modulo that denominator, including its last base-$p$ digit.

## 1. Complements of a transversal

Let $G=K\times P$ be a finite abelian group, with $p\nmid |K|$, $P=C_{p^e}$, $e\ge1$. Let $H\le P$ be the subgroup of order $p$, identified with $0\times H\le G$. A section $A\subset G$ contains one representative of each coset modulo $H$. Put
$$
 D=\{u\in K:A+(u,0)=A\}.
$$
Write $A\oplus B=G$ when every group element has a unique expression $a+b$.

**Theorem.** The $p$-element complements $B$ are exactly the following sets. Choose one coset $y+H\subset P$ and one coset $u+D\subset K$. For each $z\in y+H$, choose an arbitrary $u_z\in u+D$, and put $B=\{(u_z,z):z\in y+H\}$. The number of distinct unlabelled complements is
$$
             |G/H|\,|D|^{p-1}.
$$

**Proof.** We first recall the dilation argument in a form that works for any finite abelian group. If $A\oplus B=G$ and $p=|B|$, then for every positive $m$ coprime to $p$ the multiset $mB$ also tiles with $A$. For a prime $\ell\ne p$, convolve the identity $1_A*1_B=1_G$ with $1_B$ another $\ell-1$ times. All resulting coefficients equal $p^{\ell-1}\equiv1\pmod\ell$. In the group algebra modulo $\ell$, the $\ell$-th power of the sum over $B$ is the sum over $\ell B$, with multiplicity. Hence every coefficient of $1_A*1_{\ell B}$ is at least one. Their total is exactly $|G|$. Iterating over the prime factors of $m$ proves the assertion and injectivity on $B$. For the cyclic case this is Tijdeman's dilation lemma. [Dilation invariance for integer tilings](https://academic.oup.com/imrn/article/2025/8/rnaf090/8110886)

Fix distinct $b,b'\in B$ and write $b-b'=(u,v)$. Dilation excludes $m(u,v)$ from $A-A$ for every $m$ coprime to $p$, including zero as a forbidden difference. If $v=0$, take $m=|K|$, giving a contradiction.

Suppose $v$ has order $p^s\ge p^2$. Take representatives in $A$ of $(0,0)+H$ and $(0,v)+H$. Their difference, in the indicated order from the first to the second, is $(0,v+h)$ with $h\in H\subset p\langle v\rangle$. Thus $v+h=rv$ for some $r\equiv1\pmod p$. The Chinese remainder theorem supplies a positive $m\equiv0\pmod{|K|}$, $m\equiv r\pmod{p^s}$. This gives the forbidden difference. Therefore $v\in H\setminus\{0\}$.

For any $a\in A$, let $a'\in A$ be the unique representative of $a+(u,0)+H$. Its difference from $a$ is $(u,h)$. If $h\ne0$, choose $m\equiv1\pmod{|K|}$ with $mv=h$. This is again a forbidden difference. Hence $a'=a+(u,0)$ for every $a$, so $u\in D$. All $p$ elements of $B$ consequently have distinct last digits in one $H$-coset and prime-to-$p$ coordinates in one $D$-coset. Conversely their translates of $A$ coincide individually with the translates by $(u,z)$, which partition $G$. There are $|P|/p$ vertical cosets, $|K|/|D|$ horizontal cosets, and $|D|^p$ assignments. This proves the formula.

### Equal-size groups with different complement counts

Cyclicity is used exactly where $H\subset p\langle v\rangle$. Its effect grows with the prime. In $C_{p^2}$ take the section $\{0,1,\ldots,p-1\}$ modulo the order-$p$ subgroup. It is aperiodic, since a period would make it a coset of that subgroup, and §1 gives exactly $p$ complements. In $\mathbb F_p^2$, also of size $p^2$, there is an aperiodic section of the same cardinality with exactly $p(p-1)/2$ complements.

For the second section use the graph of $f(x)=x\chi(x)$, where $\chi$ is the quadratic character and $\chi(0)=0$. This graph contains the origin and points of each of slopes $+1,-1$, so it is not a line and cannot have a nonzero translation period. A finite slope $m$ is missing among its secant directions if $f(x)-mx$ is a permutation. For $m=\pm1$ the map repeats zero. Otherwise the images of the nonzero squares and nonsquares fill opposite quadratic-character classes exactly when $\chi(m^2-1)=1$. The equation $z^2=m^2-1$ has $p-1$ solutions $(m,z)$, since $(m-z)(m+z)=1$. Removing the two with $z=0$ and dividing by two leaves $(p-3)/2$ missing finite slopes. The vertical direction supplies one more.

Each coset of a line in a missing direction complements the graph. To see these exhaust the possibilities, dilation by every nonzero scalar forces the directions determined by a complement to avoid all those of the graph. A nonlinear $p$-point set determines at least $(p+3)/2$ directions, exceeding the $(p-1)/2$ available here. Every complement is therefore one of the $p$ lines in each missing direction. The direction bound is a **CITED** theorem of Rédei and Megyesi. [Somlai, Theorem 1.1](https://link.springer.com/article/10.1007/s00013-024-01979-x)

## 2. The centered speed mask has trivial period

Write $N=p^k$, $k\ge2$, $L=(p^{k-1}-1)/2$, and $G_k=(\mathbb Z/N)^\times/\{\pm1\}$. Each class has a unique representative in $[1,(N-1)/2]$. Define
$$
                  A_k=\{a:1\le a\le L,\ p\nmid a\}\subset G_k.
$$
A primitive time $t/N$ is strictly bad for a unit speed $w$ precisely if its signed class lies in $w^{-1}A_k$. The reduction map $G_k\to G_{k-1}$ has kernel of order $p$, and the short representatives $A_k$ meet each fiber once. The standard cyclicity of the unit group at an odd prime power gives the group of §1.

In fact $A_k$ has trivial multiplicative stabilizer. Any putative stabilizer sends $1$ to some representative $b\le L$. If $b\ge2$, take the least $x>L/b$ with $p\nmid x$. For $L\ge4$, $x\le\lfloor L/2\rfloor+2\le L$. For $L=2,3$ one may use $x=2$, and $L=1$ permits no $b\ge2$. Then
$$
              L<bx\le L+2b\le3L<N/2 .
$$
Thus $x\in A_k$ while $bx\notin A_k$, a contradiction. The small cases use $p\ge3$.

**Clock theorem.** Let $w_1,\dots,w_p$ be positive integers prime to $p$. Every $t\in(\mathbb Z/p^k)^\times$ has some $i$ with $\|tw_i/p^k\|<1/(2p)$ if and only if the signed classes of the $w_i$ are all the $p$ elements of a single reduction fiber in $G_k\to G_{k-1}$.

Indeed each bad mask has size $|G_k|/p$. Full coverage forces a direct tiling, including distinct signed speed classes. The preceding theorem with $D=1$ forces the inverse speed classes to be one coset of the kernel. Inversion transports this to the stated speed fiber. Such a coset conversely tiles with $A_k$. If there is a blocked depth, all $p$ classes agree at every earlier level, and they are distinct at the blocked level and stay distinct afterwards. This proves uniqueness of the blocked depth among $k\ge2$.

## 3. Speeds at several valuations

For a fixed primitive $p^k$-clock and threshold $1/(2p)$, any speed of valuation at least $k$ blocks every time. Assume there is no such speed. A speed of valuation $k-1$ is always safe because its reduced denominator is $p$. Call a speed **active** if its valuation $v\le k-2$. Its mask is pulled back from denominator $p^{k-v}$, so it occupies exactly $1/p$ of all primitive times. Fewer than $p$ active speeds always leave a witness.

With exactly $p$ active speeds, failure at every primitive time requires that all active valuations equal some $v$, and that after division by $p^v$ their signed classes exhaust a reduction fiber at modulus $p^{k-v}$. These conditions also suffice. To see the necessity of equal valuations, divide all speeds and the modulus by the smallest active valuation's prime power. Primitive numerators surject onto the reduced primitive clock. The bad mask of any unit speed now takes exactly one point in each last-digit fiber. A more divisible active speed blocks every point in at least one such fiber. Their masks intersect, violating the disjointness required for coverage at equality.

For 13 speeds with $p=7$, this classifies the primitive-clock obstruction whenever at most seven speeds are active. For instance $S=\{1,6,8,13,15,20,22,7,14,21,28,35,42\}$ has no safe primitive numerator at 49. Its first seven speeds exhaust the signed lifts of $1\bmod7$ and its remaining six are passive there. At 343 exactly 24 primitive numerators work, beginning with 38. A continuous witness does not require success on a prescribed shell.

## 4. One extra speed

**FINITE-EXACT.** At 49 there are 21 signed unit classes. Enumerating all $s$-subsets gives the following counts of covers.

| Speeds $s$ | Contains a full reduction fiber | Covers with no full fiber |
|---:|---:|---:|
| 7 | 3 | 0 |
| 8 | 42 | 0 |
| 9 | 273 | 175 |

An exceptional nine-set is $\{1,2,3,4,5,10,11,18,24\}$. Accordingly the rigid seven-speed obstruction persists through **one** extra speed at 49, and nine speeds are the first failure there. Over all eight-element signed-unit sets at denominators $7^3$, $7^4$, and $7^5$, every cover also contains a full seven-element fiber.

The one-extra search uses a stronger constraint than total size. Each selected mask hits every last-digit fiber once. With $p+1$ masks, each covered fiber must have one double hit and $p-1$ single hits. A partial choice with a triple hit is therefore impossible. Scaling one chosen speed to 1 preserves the covering problem. The search branches on every remaining candidate hitting a least-supported uncovered numerator, with a disjoint first-choice split among those candidates. It rejects complete parent fibers and prunes when the number of available incidences falls short of the number of missing clocks. The seven-speed theorem already excludes solutions with fewer than eight and no full fiber. A repeated signed class at eight can be deleted to obtain the seven-class case.

**PROVED after the finite probe.** For $p=7$ and all $k\ge2$, eight unit speeds blocking the primitive $7^k$-clock include a blocking seven-subset. [Completed proof](EIGHT-SPEEDS.md) It fails as a universal odd-prime statement: the six-set $\{1,2,3,6,7,8\}$ covers the primitive $5^2$-clock without containing a full parent fiber. At $3^3$ an analogous four-set is $\{1,4,5,7\}$. The failure of exact tiling after adding a speed is measured by the location of the one double hit in each fiber. The completed proof controls their total pair incidence and the largest possible parent occupancy.

## 5. Pairwise disjointness recovers the entire parent partition

**PROVED.** For every odd prime $p$ and $N=p^k>4p^2$, consider the bad masks $w^{-1}A_k$ indexed by the signed unit speeds $w\in G_k$. Two distinct masks are disjoint if and only if their speeds have the same signed reduction modulo $p^{k-1}$. Thus the graph joining disjoint masks consists of $|G_{k-1}|$ complete graphs of order $p$. Its connected components recover all reduction fibers from the pairwise observable alone.

Consequently **any** collection of unit speeds supported over at most two parent classes blocks the whole primitive clock if and only if it contains a full parent fiber. Indeed, if both are incomplete, choose a missing child from each. Their masks intersect by the theorem. Every point of the intersection escapes every selected child, since the masks within one parent partition the clock. With only one partial parent its missing child's entire mask escapes. For the eight-speed question at $p=7$, any counterexample must therefore involve at least three distinct parents.

**Proof.** Put $N=p^k$ and $M=p^{k-1}$. Within a parent, disjointness follows from the transversal property. For the converse multiply by one speed and reduce to the pair $1,r$ with $r\not\equiv\pm1\pmod M$. We seek an integer point of
$$
\Lambda=\{(x,y)\in\mathbb Z^2:y\equiv rx\pmod N\}
$$
with $|x|,|y|<M/2$ and $p\nmid x$. This is exactly a primitive numerator bad for both speeds. The lattice has determinant $N$. Write $b$ for the minimum nonzero sup norm. Taking $n=\lfloor\sqrt N\rfloor$, two of the $n+1$ residues $rj$ for $0\le j\le n$ have circular gap at most $N/(n+1)<\sqrt N$. Their difference gives $b\le\sqrt N<M/2$, by the size hypothesis.

Let $u$ attain $b$. It extends to a lattice basis $u,v$ by minimality and Bézout. If $u$ has a coordinate prime to $p$, then both coordinates are prime to $p$ and we are done. Suppose both are divisible by $p$. If $b\ge3p$, use the coordinate of $u$ of absolute value $b$ and add a multiple of $u$ to $v$ to make the corresponding coordinate of $v$ at most $b/2$ in absolute value. The determinant bounds its other coordinate by $N/b+b/2$. This function is decreasing for $b\le\sqrt N$, and
$$
 N/b+b/2\le N/(3p)+3p/2\le M/2
$$
because $N\ge b^2\ge9p^2$. The coordinates of $v$ are integers and $M$ is odd, so both are strictly inside the square. At least one coordinate of $v$ must be prime to $p$, since the lattice contains $(1,r)$.

It remains that $b<3p$. Both coordinates of $u$ are nonzero, since a nonzero axis vector has norm at least $N$. Write $u=p(a,c)$, so $|a|,|c|\in\{1,2\}$ and $ra\equiv c\pmod M$. Excluding $r\equiv\pm1$, the only possibilities up to sign and inversion are $r\equiv2\pmod M$. These operations preserve the question by reflecting or exchanging coordinates. Write $r=2+tM$ modulo $N$. If $t\equiv0\pmod p$, use $(1,2)$. Otherwise the interval $(M/4,M/2)$ has length $M/4>p$. Choose $x$ there with $t x\equiv-1\pmod p$. Then $rx\equiv2x-M\pmod N$, and $-M/2<2x-M<0$. This supplies the required common point.

**Sharp depth boundaries.** For $p\ge5$, the result begins at depth three. At depth two put $a=(p-1)/2$. The ratios in $A_2/A_2$ number at most $1+a(a-1)$, while $|G_2|=pa$. Removing the $p-1$ disjoint ratios in the parent of 1 still leaves at least $a^2-1$ disjoint ratios from other parents. For example at 49 the speeds $1,4$ have different signed parents, yet multiplying $\{1,2,3\}$ by 4 gives $\{4,8,12\}$, so their bad masks are disjoint. For $p=3$ the depth-two clock has only one parent, different-parent disjointness occurs at 27 for speeds $1,5$, and the theorem applies from 81 onward. The pairwise observable in the stated range determines parent equivalence. Incidence of three or more masks remains a further coordinate for the eight-speed question.

## 6. Bounded relations and limits of eight-speed covers

**PROVED, finite-depth restriction.** Let eight labelled unit speeds $w=(w_1,\ldots,w_8)$ cover the primitive $N=7^k$ clock, $k\ge2$, at threshold $1/14$. Put $M=N/7$. For every triple $I$ of indices and each $j=1,\ldots,6$, there exists an integer row $c$, supported on $I$, with
$$
       \|c\|_\infty\le84,\qquad c\cdot w\equiv jM\pmod N .
$$
Choosing one such row for $j=1$ on each of the 56 triples gives a matrix of rational rank at least six. All rows annihilate the speeds modulo $M$, and every row records a nonzero digit modulo $N$.

**Proof.** In a covered fiber each of eight masks hits one of seven children. A child with three hits would leave another child uncovered. In particular no primitive numerator puts any fixed triple simultaneously into its three strict bad intervals.

Use normalized Haar measure on $\mathbb R/\mathbb Z$. Let $h$ be 84 times the indicator of the centered interval of length $1/84$ and $f$ its twelve-fold convolution. Then $f\ge0$ vanishes outside $\|x\|<1/14$, including at the endpoints, and $\widehat f(0)=1$. Its coefficients are
$$
 \widehat f(n)=\left(\frac{\sin(\pi n/84)}{\pi n/84}\right)^{12}\ge0 .
$$
They sum to $f(0)\le84$ since $h$ has integral one and supremum 84. For the three labels in $I$ abbreviate $z=(w_i)_{i\in I}$, and put $W(c)=\prod_{\ell=1}^3\widehat f(c_\ell)$. The product $F(x)=\prod_\ell f(x_\ell)$ has absolutely convergent Fourier series. Define
$$
 S_j=\sum_{c\cdot z\equiv jM\bmod N}W(c),\qquad j\in\mathbb Z/7 .
$$
Averaging $F(tz/N)$ over $t\equiv r\bmod7$ gives exactly $\sum_j e^{2\pi i jr/7}S_j$, by summing a geometric series. For $r=1,\ldots,6$ this average vanishes by the three-hit obstruction. Inversion forces all $S_j$ to equal $S_0\ge W(0)=1$. Meanwhile
$$
 \sum_{\|c\|_\infty>84}W(c)
 \le 3\cdot84^2\cdot2(84/\pi)^{12}\sum_{n>84}n^{-12}
 \le \frac{6\cdot84^3}{11\pi^{12}}<1 .
$$
The last strict inequality already follows from $\pi>3$. Each congruence class therefore has positive mass inside the stated cube. For the rank claim, quotient $\mathbb Q^8$ by the row span. Every triple of the eight coordinate images is dependent because its chosen relation is nonzero. The quotient has dimension at most two.

The collection of all eligible bounded matrices is finite. In any sequence of blocking sets at increasing depths, a subsequence has constant matrix. The corresponding limit in $\mathbb Z_7^8$ therefore belongs to its rational nullspace after extension of scalars to $\mathbb Q_7$. This gives a finite union of linear spaces of dimension at most two. A further restriction on limits uses pair intersections.

### All coordinates of a persistent exceptional family are rationally proportional

Call a $(p+1)$-speed unit cover **exceptional** if it contains no full signed parent fiber. For every odd prime $p$, let $N_n=p^{k_n}$ with $k_n\to\infty$, and let $w^{(n)}$ be labelled exceptional covers. For any coordinatewise $p$-adic accumulation point $u\in(\mathbb Z_p^\times)^{p+1}$, all $u_i/u_1$ belong to $\mathbb Q$. This is a necessary condition on an infinite family. It leaves the existence of any exceptional family at $p=7$ open.

**Pair estimate.** At fixed $p$, different signed parents have a positive lower bound on the *fraction of primitive times* bad for both speeds, uniform once $k$ is sufficiently large. Suppose otherwise and choose a sequence of such pairs with fractions tending to zero. Lift the pairs to integers and pass to convergent $p$-adic coordinates $(u,v)$. For a rationally independent limit pair the primitive-time pairs of real phases tend to uniform measure on the two-torus. In fact at a nonzero frequency $(a,b)$, $au+bv\ne0$ has finite $p$-adic valuation, so the primitive exponential mean eventually vanishes. This follows by subtracting the multiples-of-$p$ sum from the full geometric sum. The bad square has boundary of Haar measure zero and area $1/p^2$.

If the pair is rationally dependent, choose coprime integers $a,b$ such that $au+bv=0$. They are both nonzero and prime to $p$. For the corresponding speeds $u_n,v_n$ let $p^{m_n}$ be the exact denominator of $(a u_n+b v_n)/N_n$ modulo one. If $m_n\to\infty$ along a subsequence, every nonconstant Fourier mean again eventually vanishes. On multiples of $(a,b)$ this follows because their denominators tend to infinity, and other fixed frequencies have finite limiting valuation. Otherwise pass to a subsequence with $m_n=m$ constant and the same residue $s/p^m$ modulo one. At $m=0$ take $s=0$.

For $m>0$, conditional on a fixed unit residue $t\equiv r\bmod p^m$, the phase pair converges to normalized Haar measure on the circle
$$
             ax+by=sr/p^m\pmod1 .
$$
Indeed, the Fourier mean for a multiple $\ell(a,b)$ is exactly $e^{2\pi i\ell sr/p^m}$, and every other Fourier mean eventually vanishes by the geometric sum on the residue class. Coprimality of $a,b$ makes that circle connected. At $m=0$ the primitive-character calculation gives the same conclusion on the central circle. These Fourier calculations imply weak convergence by trigonometric polynomial approximation.

The open bad square maps under $(x,y)\mapsto ax+by$ to the projection of the interval with center zero and radius $(|a|+|b|)/(2p)$. At $m=0$ the central circle intersects it in a nonempty open arc. At $m>0$ choose a unit $r$ with $sr\equiv1\bmod p^m$. A positive arc exists when
$$
             \frac{|a|+|b|}{2p}>\frac1{p^m}.
$$
For $m\ge2$ the inequality holds. For $m=1$ it can fail only when $|a|=|b|=1$, which places $u_n,v_n$ in the same signed parent throughout that subsequence. This was excluded. Every case gives a positive lower limit along the selected subsequence, contradicting fractions tending to zero. The proof gives an existence bound uniform in the speeds and sufficiently large depth, without specifying the constant.

**Counting the pairs.** Give equal weight to the primitive numerators. The fractions of pair intersections for all unordered pairs in a cover sum to $1/p$ because each last-digit fiber has one double hit. The same count on signed classes or on all unit numerators gives identical fractions. Each pair rationally independent in a limit consumes $1/p^2$ asymptotically, as proved above. Hence at most $p$ pairs can lie in different rational proportionality classes. A partition of $p+1$ elements whose largest part has size at most $p-1$ has at least $2(p-1)>p$ cross pairs: the minimum occurs at sizes $p-1,2$. If the limit is not a single class, it therefore has classes of sizes $p,1$. Those $p$ cross pairs consume the entire $1/p$ budget. Every pair among the other $p$ speeds must have intersection fraction tending to zero. By the pair estimate they eventually share the same signed parent. They eventually occupy distinct children as well, since identical signed speed classes have overlap fraction $1/p$. Thus those $p$ speeds form a full fiber, contrary to exceptionality.

The bounded relations apply to every cover at an individual septimal depth. The rational proportionality conclusion applies to limits of exceptional covers and does not bound the height of the rational ratios or synchronize the last digits of a general row.

## 7. Infinite exceptional families have fixed one-dimensional descriptions

**PROVED, all odd primes.** Fix $p$. Suppose exceptional $(p+1)$-speed unit covers occur at unbounded depths. After taking a subsequence and multiplying all speeds at each depth by a single unit, there are fixed $h\ge1$, fixed integers $A_i$ prime to $p$, and fixed $c_i\bmod p^h$ such that the speeds have the form
$$
               w_i=A_i+p^{k-h}c_i\pmod {p^k}.
$$
Moreover some finite bound on $h$ and $\max_i|A_i|$, depending only on $p$, suffices to represent **every** exceptional row in this way with possibly different parameters. The proof gives no numerical value for this bound.

**Proof.** For each of the countably many integral pair relations $(a,b)$, pass diagonally to a subsequence on which the denominator of $(a w_i+b w_j)/p^k$ modulo one either stabilizes or tends to infinity. One can first take a coordinatewise $p$-adic limit. Declare two indices equivalent if some relation with fixed nonzero coprime integers $a,b$ has bounded denominator. Such coefficients are necessarily $p$-units since the speeds are units and reduction at arbitrarily large depths gives $a u_i+b u_j=0$. This relation on indices is transitive by eliminating the common coordinate. Taking primitive coefficients after elimination can increase the bound by a fixed power of $p$, which remains bounded. Reflexivity and symmetry are immediate.

For inequivalent indices *every* nonzero pair frequency has denominator tending to infinity, including single-coordinate frequencies. Indeed division by the fixed common factor of the coefficients has bounded effect on the denominator. The primitive-character calculation of §6 therefore gives the uniform measure on the two-torus and pair fraction tending to $1/p^2$. The pair-budget argument applies to these classes too. A split into classes of sizes $p,1$ would force a full parent fiber by the uniform pair estimate. Hence all indices are equivalent.

For each $i$ choose an integral relation $a_i w_i+b_i w_1\equiv0\bmod p^{k-h}$ using one common fixed $h\ge1$. For $i=1$ use $a_1=1,b_1=-1$. Take $D$ a positive common multiple of the $|a_i|$ prime to $p$. Multiplication by $D/w_1$ modulo $p^k$ preserves every coverage and parent predicate. The normalized speeds reduce modulo $p^{k-h}$ to $A_i=-D b_i/a_i$. Their remaining digits belong to $\mathbb Z/p^h$ and stabilize after taking a subsequence. For the uniform existence bound, if the minimum possible $\max(h,|A_1|,\ldots,|A_{p+1}|)$ were unbounded, choose rows with this minimum tending to infinity. Every bounded collection of depths contains only finitely many rows. The subsequence construction now gives a fixed representation for infinitely many of the chosen rows, a contradiction.

**Circle criterion and the set of depths.** For any fixed data of this form the following closed inequalities characterize coverage along unbounded depths. For every unit $u\bmod p^h$ and every real $y\bmod1$ there must be at least one index $i$ with
$$
                  \|A_i y+c_i u/p^h\|\le 1/(2p).
$$
For necessity use the primitive numerators $t\equiv u\bmod p^h$. Their phases $t/p^k$ become dense, and the finite union of closed bad sets contains every limit point. Conversely evaluate the inequalities at $y=t/p^k$. All physical phases have odd denominator, so equality with $1/(2p)$ is impossible. Thus the same speeds cover every primitive clock at every $k>h$.

Exceptionality also stabilizes. For a fixed pair and sign $\epsilon$, equality of parents or children for arbitrarily large $k$ first requires $A_i=\epsilon A_j$, by reduction modulo $p^{k-h}$. Given that equality, the remaining condition is exactly $c_i\equiv\epsilon c_j$ modulo $p^{h-1}$ for parents or modulo $p^h$ for children. All same-parent and same-child relations, and thus the presence of a full fiber, are eventually constant. As a result the set of depths admitting an exceptional $(p+1)$-cover is **finite or cofinite**. A single template that occurs exceptionally at unbounded depths supplies an example at every sufficiently large depth.

Each fixed candidate has a finite exact decision test: on each of the finitely many unit residues $u$, the interval endpoints in $y$ are rational, so evaluate the inequalities at endpoints and intervening midpoints. The [subsequent overlap proof](EIGHT-SPEEDS.md) excludes exceptional septimal templates and isolated exceptional depths.

**Reproduction.** Run `python3 05-knowledge/results/symmetry_growth_fibers_20261201/lrc_replay.py` from the repository root. Add `--deep` for the $7^5$ case, which visits 17,079 search nodes. The script also tests the complement-count formula on every one of the 81 sections of $C_4\times C_3\to C_4$, covering all three possible period orders.
