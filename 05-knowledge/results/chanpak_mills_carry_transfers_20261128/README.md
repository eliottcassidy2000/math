# A two-control Mills selector, Collatz words, and the 55/57 Pollock pair

2026-11-28. Extends the [mod-eight cubic tree](../chanpak_collatz_pythagorean_mills_20261128/), the [marked six-sheet flank law](../nemenyi_six_sheet_stress_obstruction_20261128/), and the [exact Pollock overlaps](https://github.com/eliottcassidy2000/math/commit/7d1df36ee074bec28b4536219f0c82687ab1791a). The main new resource is two independent controls: any prescribed **dyadic residue of the absolute count**, and any prescribed **odd-modulus residue of the binary address**, while retaining the very same physical +2 flip and a quantitative target window. The second control is not a claim of arbitrary odd-modulus coverage for the count itself.

## 1. Make the binary carry additive

In the consecutive-address chart the two counts are $L(j),L(j)+2$, where
$$
 L(j)=1280j^2+68j-65+29(f(j-1)+f(j)+j+[j\text{ odd}]),\qquad
 f(2u+d)=f(u)+(1-d)(u+[u\text{ odd}]).
$$
Set $G(u)=f(u)-u+[u\text{ odd}]$, which is even, since $f(u)$ is even by induction. For $b\ge2$, $K\ge b+1$, and $0\le d<2^{K-b}$, the exact modular law is
$$
 G(2^K u+d)\equiv G(u)+G(d)\pmod{2^b}.
$$
Indeed, after unwinding the last $K$ recurrence steps the coefficient on $u$ in $f(2^K u+d)-f(u)$ is the sum of $2^{K-1-i}$ over the zero bits $i$ of the suffix (indexing up from the least significant bit). The full sum is $2^K-1$ and the weights removed by nonzero bits are multiples of $2^b$. The top bit is zero and supplies the additional correction $[u\text{ odd}]$; in the other positions the shift of the upper quotient is even and does not change that correction. The other terms sum to $f(d)$. This explains why tracking $G$, rather than the naked residue of $f$, removes the prefix coupling.

For $s\ge2$, $G(1)=0$ and $G(1+2^s)=-2^{s-1}$, using $f(1+2^s)=f(2^{s-1})=2^{s-1}$. Also, if the final suffix is $c=1$ or $2$, then
$$
 L(2^K u+c)\equiv L(c)+58G(u)\pmod{2^b}
$$
for the block sizes used below. The two suffixes start in opposite odd classes modulo 4 ($L(1)=1341$, $L(2)=5307$). For each $s=2,\ldots,b-1$ append a block with digit 1 or $1+2^s$. Its optional contribution to the last displayed residue is $-29\cdot2^s$. Since 29 is odd, these freely prescribed binary digits can solve for any target in the selected mod-4 class. This takes only quadratically many suffix bits in $b$, not exponentially many.

## 2. Address steering does not spend the dyadic control

Fix an odd modulus $m$ and put $\ell=\lceil\log_2 m\rceil$ (zero for $m=1$). Choose $K\ge2b+\ell+1$ to be the least multiple of $\operatorname{ord}_m(2)$ meeting that bound (use order 1 for $m=1$). Take $\ell$ additional blocks, indexed by $i=0,\ldots,\ell-1$, with digit 1 or $1+2^{b+i}$. Their optional $G$ contributions vanish after multiplication by 58 mod $2^b$. Meanwhile $2^K\equiv1\pmod m$, so these choices add $2^b z$ to the final address mod $m$, for any $0\le z<2^\ell$. Since $2^b$ is a unit and $2^\ell\ge m$, this independently sets any address residue.

Write $Q=2^{K(b-1+\ell)}$ for the full suffix space, including the final $c$ block. Consequently **every** address block $[Qt,Q(t+1))$ contains an address with prescribed odd count $L\bmod 2^b$ and independently prescribed $j\bmod m$. For an integer $N\ge10^6 Q^2$, let $j_0$ be the least $j$ with $1280j^2-65>N$, and use $t=\lceil j_0/Q\rceil$. If $z=\sqrt{(N+65)/1280}$, then $j_0\le j<j_0+2Q-1$, hence $j\le z+2Q$. From the lower bound on $f$ and the bound $f(2j-1)+f(2j)\le4j-1$,
$$
 N<L<L+2<N+200Q\sqrt N.
$$
For the last inequality the upper excess is at most $(5120Q+184)z+5120Q^2+368Q+2$; with $N\ge10^6Q^2$ and $Q\ge1$ this is below $200Q\sqrt N$. Different prescribed address residues select different $j$; the whole $L(j),L(j)+2$ intervals for distinct $j$ are disjoint by the quadratic gap and the linear correction bound.

At parent $h\ge10^6Q^2$, apply this at $N=h^3$. The resulting sibling floor intervals lie strictly within the cubic shell by $3h^2+3h+1>200Qh^{3/2}+1$. Such a seed is reached from 1341 by finitely many uses of the earlier unprogrammed tree. For fixed $m$, $K=2b+O_m(1)$ and $\log_2 Q=2b^2+O_m(b)$. After increasing the seed, the allowed $b$ can grow at least as $\lfloor\eta\sqrt{\log_2 h}\rfloor$ for any fixed $\eta<1/2$. Arbitrary finite specifications are also possible at sufficiently large heights.

## 3. Transfers, and where exact arithmetic still matters

**Collatz and finite-time obstructions.** A length-$b$ parity word for the shortcut map uniquely specifies a residue modulo $2^b$ ([Terras, 1976](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers)). Directly, the two lifts of a length-$k$ residue have $k$-th iterates differing by $3^w$ mod 2, where $w$ counts the odd steps in the shared word. Therefore every odd-start word, not just the initial residue mod 8, occurs at a selected child. This gives arbitrarily long prescribed delay before the first even shortcut input: take the all-ones word. The two sibling words are related by adding 2 to the underlying residue; they cannot be prescribed independently. The infinite Mills trajectory consists of different integers, not one positive integer with an arbitrary infinite Collatz trajectory.

**Mills primality and primitive Pythagorean norms.** Choose $m=29$. The coefficient of the carry correction drops out, giving
$$
 L\equiv4j^2+10j-7\pmod{29}.
$$
The roots $j=2,10$ force $29\mid L$, while $j=5,7$ force $29\mid L+2$. Independently, $j=16,25$ force $L\equiv-12\pmod{29}$, so $29$ divides the hypotenuse $(L^2+1)/2$ of the primitive triangle with odd leg $L$. Addresses $4,8$ make that statement true for $L+2$. Thus one can prescribe each chosen child's Collatz word and also choose whether its height or its primitive-triangle hypotenuse has the specified odd divisor. For each level and each of those requirements there are two distinct valid children, one from each root; their floor intervals are disjoint. Nesting gives uncountably many corresponding cubic floor constants. One may instead avoid all four count-root classes to keep both counts coprime to 29. This separates the Mills shell, fixed-prime divisibility and true primality; the latter is not furnished by keeping finitely many residues away from zero.

**Pollock, with an independent +2 mechanism.** Write $F(n)=\binom{n+2}{3}$. The two-slot move $(4,5)\to(1,6)$ contributes $55\to57$, and the three other tetrahedral slots can be held literally fixed. This gives a Pollock-side analogue of a marked +2 flip using exactly five *positive* tetrahedral numbers in both sums. For every fixed $M=2^b$ and any prescribed residue there is such a pair just above every sufficiently large $N$, in a window of size
$$
 O\bigl(M N^{8/27}+M^3\bigr).
$$
To see this, pick the largest tetrahedral number at most $N-56$ and then the largest at most the leftover from $N-55$. Both chosen terms are positive and the new remainder $U$ is $O(N^{4/9})$ since two successive greedy residuals obey $O(X^{2/3})$. For the third common slot, choose $F(c)>U$ in the residue needed for the lower sum. All residues of $F(c)$ mod $M$ exist: $F(4k+1)$ parametrizes the odd residues and $F(4k+3)$ the even ones. In each formula, shifting $k$ by $2^r$ changes the value by $2^{r+1}$ mod $2^{r+2}$, by expanding the products and dividing by the odd factor 3. This gives an index congruence of modulus $2M$ for the desired residue. The least such $c$ beyond the tetrahedral root is at most $2M$ indices away; the cubic difference is $O(M(U+1)^{2/3}+M^3)$. Adding the constant companion 57 instead of 55 preserves the three common slots.

Thus for any fixed depth $b$ and any large cubic shell, a tournament pair and a Pollock pair can be placed in it with the same dyadic phase at both ends. The size bound also works for the growing $b$ above. The numbers need not be equal: the point is to give an independent exact generating mechanism on the Pollock side, for overlap searches such as the November 27 results, without mistaking phase agreement for an integer overlap. The numbers 55 and 57 here are an explicit two-summand identity, not a restriction on a hypothetical degree-57 Moore graph.

**The exact Chan–Pak bottleneck.** Already this lone chart is onto the odd residues at every dyadic precision, while it produces only $O(\sqrt X)$ actual counts up to $X$. Thus the independent local controls and even the strong placement window are not an exact inverse. A next useful test is to add a genuinely free flank or interface that changes the absolute height by one normalized unit while preserving the marked flip, rather than add more congruence checks to the same sparse chart. None of the transfers proves Chan–Pak, Pollock, Collatz, or an infinitude of primes in a prescribed family.

Run **node replay.js** for exact selector controls, the divisor checks, a twelve-bit shared shell, and the Pollock index lift.
