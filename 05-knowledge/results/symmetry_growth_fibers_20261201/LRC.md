# Which speed sets block a prime-power clock?

**PROVED.** At threshold $1/(2p)$, exactly $p$ unit speeds block every primitive time of denominator $p^k$ precisely when they exhaust the signed lifts of a single speed class modulo $p^{k-1}$. This holds for every odd prime $p$ and every $k\ge 2$. Consequently the same $p$ unit speeds can block at most one such depth. The proof classifies all tiling complements of a transversal in a finite abelian group with cyclic Sylow $p$-subgroup.

At $p=7$ the threshold is the one in LRC(14). A good clock numerator gives an actual rational witness. Failure on one denominator is compatible with success on the next. The repository's general LRC(14) obligation remains **OPEN**.

## Inheritance and question

[THM-4335, owner permutations and component addresses](../../../01-canon/theorems/THM-4335-lrc14-owner-permutation-component-address-and-minority-renewal.md) recognizes failure by an owner permutation on each core-safe sheet. [THM-773, prime-seven sheet monodromy](../../../01-canon/theorems/THM-773-prime-seven-sheet-monodromy-and-tournament-fibre.md) recognizes that permutation at one phase by finite-field moments. Its strict convention at a half-integer matters. [THM-2058, primitive deck and longitudinal fibers](../../../01-canon/theorems/THM-2058-primitive-phase-packets-and-deck-fan-intervals.md) supplies the warning that a complete local packet can miss a global escape. Here the question is which *same* speed labels can realize simultaneous failure at **every** primitive numerator of a fixed prime-power denominator. The extra coordinate is the signed speed modulo that denominator, including its last base-$p$ digit.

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

**OPEN hypothesis.** For $p=7$ and all $k\ge2$, eight unit speeds blocking the primitive $7^k$-clock include a blocking seven-subset. It fails as a universal odd-prime statement: the six-set $\{1,2,3,6,7,8\}$ covers the primitive $5^2$-clock without containing a full parent fiber. At $3^3$ an analogous four-set is $\{1,4,5,7\}$. The failure of exact tiling after adding a speed is measured by the location of the one double hit in each fiber. Determining whether these locations form one existing mask would settle the $p=7$ hypothesis.

**Reproduction.** Run `python3 05-knowledge/results/symmetry_growth_fibers_20261201/lrc_replay.py` from the repository root. Add `--deep` for the $7^5$ case, which visits 17,079 search nodes. The script also tests the complement-count formula on every one of the 81 sections of $C_4\times C_3\to C_4$, covering all three possible period orders.
