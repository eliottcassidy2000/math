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
