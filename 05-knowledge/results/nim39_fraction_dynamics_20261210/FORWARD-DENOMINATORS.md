# A full profile of finite Collatz edits recovers the prime-to-three denominator

Let $Q$ be the accelerated Collatz parity map on $\mathbb Z_2$ and take $F(x)=Q(ax+b)$ for *arbitrary* odd $a\in\mathbb Z_2^\times$ and $b\in\mathbb Z_2$. A finite edit means that the two complete binary words differ at finitely many positions. Earlier inverse-section results distinguish the numerator, slopes and successive intercept bits of the rational optimizer $(x-2)/9$. Forward edits detect a different invariant. [Inverse section selection](RATIONAL-CARRY.md) · [Integral affine absorption](AFFINE-MERGE-TIME.md)

**PROVED using the cited almost-sure absorption theorem.** For almost every input $X$, the set of all ordinary integer shifts $n$ for which $F(X+n)$ is a finite edit of $F(X)$ is precisely
$$
               \{n\in\mathbb Z:an\in\mathbb Z[1/3]\}.
$$
For irrational $a$ this set is $\{0\}$. For rational $a$ in lowest terms with denominator $3^k t$, $\gcd(t,6)=1$, the set is $t\mathbb Z$. The conclusion holds simultaneously for all integer shifts at almost every $X$ for each fixed section. In particular it applies to arbitrary intercepts, including irrational ones.

**Proof.** For Haar $Y$ compare $Q(Y)$ with $Q(Y+e)$ for fixed $e\in\mathbb Z_2$. Equal tails mean $T^r(Y)=T^r(Y+e)$ at some common depth $r$, since the parity map is injective. On any two fixed length-$r$ itineraries $T^r(Y)=(3^gY+c)/2^r$, with $c$ integral and $g$ the number of odd steps. An equality with unequal slopes picks at most one $Y$. With equal slopes it forces $3^g e$ integral. The countably many singleton exceptions are null. This proves necessity.

For sufficiency write $e=m/3^k$. Almost every shifted address has at least $k$ odd iterates by some finite depth, since its parity symbols are Haar bits. On a fixed qualifying joint cylinder write $Y=y_0+2^r Z$. The two remaining starts have the form $3^gZ+t$ and $3^{g'}Z+t'$ with $t,t'$ **integers**: the $3^{g'}$ factor clears the shifted denominator, and integrality at two cancels any denominator $2^r$. Their relative affine relation has slope $3^{g'-g}$ and an offset whose denominator divides $3^{\max(0,g-g')}$. Conditional on the cylinder the first remaining start is Haar. The cited affine absorption theorem gives almost-sure equal-time merging. Finally $aX+b$ is Haar, so apply the result with $e=an$ and intersect over integers $n$. [THM-4581, Haar coalescence of affinely related orbits](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

**Every row, including two-flip prime clocks.** For a nonzero finite XOR mask $u$, let $J$ be its set-bit positions. Its row mass is the probability of a finite output edit. In the rational case it is exactly
$$
 \kappa(u)=2^{-|J|}\#\big\{(\varepsilon_j)\in\{\pm1\}^J:
                  \textstyle\sum_{j\in J}\varepsilon_j2^j=0\bmod t\big\}.
$$
Indeed $(X\oplus u)-X$ is precisely that signed sum for independent fair raw bits. In the irrational case every nonzero row mass vanishes. This is loss of finite complete edits, even though every finite-width section remains a permutation.

Single flips die when $t>1$. For two flips separated by $l$ bits the surviving mass is $1/2$ exactly at $2^l=\pm1\bmod t$ and zero elsewhere. The sign cases are disjoint for $t>1$. For $t=19,37,61,181$ the first gaps are $9,18,30,90$, each with negative sign; for $t=19\cdot37$ it is 36, with positive sign. The opposed signs at the two individual first returns explain the doubled joint gap. This recovers the same folded field degrees used for reflection-symmetric circular automata, now from which pairs of literal raw Collatz bits can be edited together. At $a=1/9$ every finite row has full mass; selecting its exact intercept needs the inverse measurements.

For $N=2^h$, $r=N\bmod t$, the mean of these row masses over all $N$ low masks including zero is exactly
$$
                 \frac1t+\frac{r(t-r)}{N^2t}.
$$
Average over the independent $h$-bit pair $(x,y=x\oplus u)$. Surviving pairs have $x=y\bmod t$ and the residue bins contain $\lfloor N/t\rfloor$ or one more point. Summing their squares gives the formula. For irrational slope the mean is $1/N$, coming from the identity row only. Thus the limiting row profile recovers the entire prime-to-three denominator even for a section whose translation and individual numerator are unknown. The exponent of three is invisible to this statistic.

## The rational maximizing section edits only a finite part of a typical native history

**PROVED using the qualitative and quantitative affine absorption theorems.** For two odd affine codings $F(x)=Q(ax+b)$ and $F'(x)=Q(a'x+b')$, fix an integer $n$. The output words $F(X)$ and $F'(X+n)$ differ in finitely many bits with probability either zero or one. It is one precisely when
$$
               a'/a=3^j\ (j\in\mathbb Z),\qquad
               a'n+b'-3^j b\in\mathbb Z[1/3].
$$
For fixed sections the allowed integer shifts form the empty set or a coset of the subgroup in the preceding theorem for slope $a'$. Indeed after passing to the Haar variable $Y=aX+b$ the other start is $(a'/a)Y+e$. Equality at a common finite time forces the affine slopes to agree unless $Y$ is one of countably many exceptional points. This gives both displayed necessities. Conversely the full triadic-offset absorption theorem applies. This is the equal-time part of the repository's affine orbit relation. In terms of the parity code, the orbits of $Y\mapsto3^jY+e$ with triadic $e$ are precisely the finite binary-edit classes on a common conull set. The affine group is $\mathbb Z[1/3]\rtimes\mathbb Z=\mathrm{BS}(1,3)$. A fixed affine map outside that group gives an infinite output edit almost surely. [THM-4581, statements 3′ and 6(b)](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

For the section $Q((x-2)/9)$ that wins the unrestricted finite energy at widths 9–13, put $j=-2,e=-2/9$. At almost every common raw input, its complete output and $Q(x)$ differ at a **finite even number of bits**. Exactly two more of those bits are ones in the rational output. If $H$ is the number of discrepant bits and $L$ is one plus the location of the last discrepancy, then
$$
                \Pr(H>m)\asymp m^{-1/2},
                \qquad \Pr(L>m)\asymp m^{-1/2}.
$$
In particular both are finite almost surely and have infinite mean. The distinction between this pointwise coupling and a finite four-input energy comparison is visible in the same maximizing section. [Complete finite census](SECTION-SEARCH.md) · [Quantitative affine merge time](AFFINE-MERGE-TIME.md)

For the proof the remaining affine slope exponent after $k$ steps is $j+g'_k-g_k$, where $g'_k,g_k$ count the two odd steps along their respective histories. It is zero when the orbits meet. Unequal slopes producing equality at a single point over some fixed cylinders have total probability zero. Thus $g'-g=2$ at merging, and the two words agree thereafter. Their parity bits immediately before their first meeting must differ because $T$ is injective on each parity class. Hence $L$ is the absorption time whose upper and lower tails were proved for this canonical starting offset. In particular $H\le L$ gives the upper tail of $H$. Before the exponent first reaches zero, every mismatched bit is one jump of its absolute value, and every such jump corresponds to a mismatched bit. The embedded jump chain is the ordinary symmetric walk from two up to its first visit to zero. Its first-passage tail is of order $m^{-1/2}$ by the reflection principle. The full edit count dominates that many jumps, giving the lower bound for $H$.

## An adding machine that moves a fixed net number of ones to arbitrarily high bits

**PROVED.** Set $D(x)=(x-2)/9$ and $W=QDQ^{-1}$ on binary parity words. On every width $h\ge1$, $W$ has precisely two cycles of length $2^{h-1}$, one at each first bit. On the inverse limit each is a binary adding machine. On a common full-measure set, every positive iterate $W^n$ changes finitely many bits, introducing exactly $2n$ more ones than it removes. Write $H_n$ for the total number of bits changed. For all $n,m\ge1$,
$$
                 \Pr(H_n\le m)\le 2\exp(-2n^2/m).
$$
Consequently $\liminf_{n\to\infty} H_n\log n/n^2\ge2$ almost surely. Along $n=2^k$ one has the stronger $\liminf_{k\to\infty} H_{2^k}\log k/4^k\ge2$ almost surely. The returns $W^{2^k}$ nevertheless fix the first $k+1$ bits at **every** input and change the following bit. Here logarithms are natural.

Indeed $4D(x)+1=(4x+1)/9$, so
$$
              v_2(D^n(x)-x)=v_2(9^n-1)-2=1+v_2(n).
$$
The valuation identity follows by factoring out successive differences of squares, starting at $9-1=8$ and using $9^{2^j}+1=2\bmod 8$. Odd powers preserve this first valuation. The parity map preserves dyadic distance, giving the same exact return law for $W$. At width $h$ this gives full cycles on the two parity classes. Choosing a base word on each class identifies its successive finite rotations compatibly with addition of one on $\mathbb Z_2$.

For each $n$, the associated affine relation has slope $3^{-2n}$ and offset $-(9^n-1)/(4\cdot9^n)$ meeting the canonical denominator condition. At merging the signed excess in the parity words is therefore $2n$. Before first reaching slope zero, the number of disagreed bits is a symmetric-walk first-passage time from $2n$ as above. The reflection principle and the exponential bound on a length-$m$ Rademacher sum give $\Pr(H_n\le m)\le 2e^{-(2n)^2/(2m)}$. For any $c<2$ put $m=\lfloor cn^2/\log n\rfloor$ or, on the powers of two, $m=\lfloor c4^k/\log k\rfloor$. Summability and Borel–Cantelli prove the two assertions. They use one input word throughout; independence between different iterates is unnecessary.

The deterministic net excess already explains why the single-step number of edits cannot be integrable. For every finite width the expected change in the number of ones is zero, by invariance of Haar measure under $W$. Almost surely this difference converges to two. An integrable number of changed bits would permit dominated convergence and give zero instead. The first-passage calculation above quantifies the failure of that bound. This construction supplies an infinite, invertible machine on the same parity words whose finite reductions and finite-edit costs can both be computed.
