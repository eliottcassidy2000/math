# Which end of a Pythagorean edit is divisible by seven?

## The quadratic character at seven decides the endpoint

**PROVED.** Take positive integers $a,b,c$ with $a^2+b^2=c^2$. Reflect the three indices
$$
(6a-1,6b-1,6c+1)\longrightarrow(6a+1,6b+1,6c-1).
$$
Write $F(j)=\binom{j+1}{3}$ and $O(j)=4F(j)+j$. Put $U=a+b+c$ and $V=a^3+b^3+c^3$. The common tetrahedral total is $36V+2U$. The two octahedral totals are $M-1,M+1$, where
$$
M=144V+14U.
$$
Indeed $F(6d\pm1)=36d^3\pm18d^2+2d$. The square terms cancel on each side, and the sums of the indices are $6U-1,6U+1$. This gives the starting height of the [prior three-row edit, §2](../collatz_six_wheel_pollock_unit_edits_20261203/README.md).

Let $\chi(d)=(d/7)$, with $\chi(0)=0$. Euler's criterion gives
$$
 M\equiv4\bigl(\chi(a)+\chi(b)+\chi(c)\bigr)\pmod7 .
$$
The sum of three characters lies between $-3$ and $3$. The lower endpoint is divisible by seven exactly when the characters are a permutation of $(0,1,1)$. The upper endpoint is divisible by seven exactly when they are a permutation of $(0,-1,-1)$.

For a primitive triple this has a geometric reading. Seven cannot divide the hypotenuse because $-1$ is a nonsquare modulo seven. If seven divides one leg, the hypotenuse is congruent to plus or minus the other leg. Only the plus sign gives equal characters. Thus a septuple endpoint occurs precisely when seven divides one leg and the hypotenuse coincides with the other leg modulo seven. The common residue picks the endpoint. Dilating all three sides by $k$ coprime to seven keeps that endpoint if $k$ is a square modulo seven and exchanges it if $k$ is a nonsquare. If seven divides $k$, both endpoints are units modulo seven.

## A precise role for the odd leg fifteen

**PROVED.** On the primitive unit-gap branch put $b=(a^2-1)/2, c=b+1$, for odd $a\ge3$. Substitution gives
$$
 M(a)=36a^6+144a^3+122a^2+14a.
$$
In order of $a=0,1,\ldots,6\pmod7$, the residues of $M$ are $0,1,3,3,4,2,0$. The upper endpoint is always a unit. The lower is divisible by seven exactly at $a\equiv1\pmod7$, equivalently $a=15,29,43,\ldots$ in the stated odd range. The residue root is simple because $M'(1)\equiv3\pmod7$. There is exactly one lift modulo each power of seven. Modulo 49 it is $43$, so the first leg 15 has exact valuation one in the lower endpoint.

The [Moore spectral integrality calculation](../chanpak_packets_octahedral_20261203/STEPS.md) admits just three odd legs $a\ge3$ on this branch, namely $3,5,15$. Therefore **15 is the unique spectrally admissible odd leg with a septuple octahedral endpoint**. The graph degree given by its spectral label is 57. This equivalence concerns spectral integrality and figurate divisibility. Transferring it to the set of missing Hamiltonian path counts would require a theorem attaching those two predicates to an arbitrary missing count.

At $a=15$ the actual three rows are
$$
 (89,671,679)\longrightarrow(91,673,677).
$$
The common tetrahedral total is $102,643,680$. The octahedral step is $410,576,159\to410,576,161$. The lower endpoint factors as $7\cdot3499\cdot16763$. The two multiples of seven among the six *indices* are 91 and 679.

**PROVED.** On the same branch a septuple endpoint and six prime indices are incompatible. At a septuple step $a\equiv1\pmod7$, so $6a+1\equiv0\pmod7$ and this index exceeds seven. More generally the six indices are $6a\pm1,\ 3a^2\pm2,\ 3a^2\pm4$. All exceed seven. Reducing them modulo five and seven shows six primes require $a\equiv0\pmod5$ and $a\equiv0,3,4\pmod7$. These necessary conditions occur together with primality at the prior example $a=25$.

## Prime indices, prime heights and the effect of changing shape

**FINITE-EXACT.** The only odd legs $3\le a\le30,000$ on the unit-gap branch with six prime indices are $25$ and $5145=15\cdot7^3$. At the latter the twin pairs are $(30869,30871), (79413071,79413073), (79413077,79413079)$. This is a new unit-gap triangle. Multiplying all sides of the triangle at 15 gives a different family. Its first all-prime dilation is $k=1564$. Requiring an odd dilation gives $k=12001$. At $k=1564\equiv3\pmod7$ the character rule puts the septuple at the **upper** endpoint. The three prime pairs are $(140759,140761),(1051007,1051009),(1060391,1060393)$.

Primitivity also permits the two features together away from the unit-gap branch. The least primitive hypotenuse with six prime indices **and** a septuple endpoint is $1717$. Its triple $(1325,1092,1717)$ gives
$$
 (7949,6551,10303)\longrightarrow(7951,6553,10301),\qquad
 1,251,394,996,019\longrightarrow1,251,394,996,021 .
$$
The side residues are $(2,0,2)$, giving the septuple lower endpoint. Minimality uses all Euclidean parameters $m>n>0$ of opposite parity with $\gcd(m,n)=1$ and $m^2+n^2\le1717$. The [prior minimum 313](../collatz_six_wheel_pollock_unit_edits_20261203/README.md) imposed the six primalities alone.

**FINITE-EXACT.** On the unit-gap branch the first lower endpoint of the form $7P$ with $P$ prime occurs at odd leg **183**. The other endpoint is also prime.
$$
 7\cdot193157370188633=1352101591320431
 \quad\longrightarrow\quad 1352101591320433 .
$$
Only the odd legs $15,29,\ldots,169$ need be excluded by exact primality testing after the congruence theorem. Here $7P+2$ is a prime different from $P$. The computation certifies figurate heights. Tournament realization at these particular heights is a separate question.

Requiring the same step to start at $7P$ with **all three of $P,P+2,7P+2$ prime** first works at the odd leg $203939$, with
$$
 P=370003790654823395184246677826977 .
$$
This checks all allowed odd starting legs through $203939$. Its three-row octahedral edit supplies $7P$ and $7P+2$. Primality of the additional pair $P,P+2$ is a simultaneous arithmetic property of these heights.

**PROVED / OPEN.** There is no fixed-prime obstruction to infinitely many further steps of this last type. Parametrize the permitted odd legs by $a=1+14v$. The three polynomials $P=(M(a)-1)/7$, $P+2=(M(a)+13)/7$, and $7P+2=M(a)+1$ have integer coefficients and are individually irreducible over the rationals. Indeed $M(x)-1$, $M(x)+13$, and $M(x)+1$ are irreducible modulo 29, 11, and 5 respectively, in each case retaining degree six. An invertible affine substitution over the rationals preserves irreducibility.

For any prime $q$ outside $2,7,13$, choose $a$ divisible by $q$. Then the three residues are $-1/7,13/7,1$, all units. All three values are odd. At $q=7,13$ choose $a$ congruent to 1 modulo $14q$. This gives the residues of $45,47,317$, all units at both primes. Thus every finite set of primes can be avoided simultaneously by the Chinese remainder theorem. These three distinct polynomials meet the local conditions for the simultaneous prime-values conjecture. Infinitude of such triples of primes remains open.

## A five-, six-, and seven-row distinction at 65537 and its septuple

**FINITE-EXACT.** Prescribe either octahedral starting height $h=65537$ or $h=458759=7\cdot65537$. At each height, require $\sum O$ to rise by two and $\sum F$ to stay fixed. A row of index zero is vacant. The minimum budget depends on which parts of the edit must agree across the two heights.

| Requirement at both heights | Minimum rows | Edit at 65537 | Edit at 458759 |
|---|---:|---|---|
| Any edit at each height | 5 | $(18,25,36)\to(19,28,34)$, fix $7,31$ | $(55,71)\to(64,64)$, fix $21,37,47$ |
| Same changed multisets | 6 | $(5,11)\to(9,9)$, fix $11,15,32,39$ | Same edit, fix $1,46,60,72$ |
| Three changed rows from a reflected positive right triangle | 7 | $(17,23,31)\to(19,25,29)$, fix $30,21,21,18$ | Same edit, fix $70,66,22,2$ |

The six-row move and the five-row move at the septuple have one common algebraic source. For any $s\ge2$ take $u=s^2$. Move $(u-1-s,u-1+s)$ to $(u,u)$. Indeed
$$
 2F(u)-F(u-1-s)-F(u-1+s)=(u-1)(u-s^2).
$$
The tetrahedral total stays fixed and the sum of the indices increases by two. Here $s=3$ and $s=8$ give the two entries in the table.

For the lower bounds, enumerate sorted nonnegative row indices at $h$ and $h+2$. Pair two tuples exactly when their index sums increase by two, equivalent to equal tetrahedral sum since $O(j)=4F(j)+j$. No pairs survive with four rows at either height. At five rows cancel the common multiset in each pair. This gives 26 distinct changes at the prime and 401 at the septuple, with empty intersection. With at most six rows, a reflected triangle leaves room for three spectators. Only $(3,4,5)$ fits under the first height and only $(3,4,5),(6,8,10)$ fit under the second. Their residual amounts are respectively $34266$ and $427488,209592$. None is a sum of three octahedral numbers including zero. The table gives upper witnesses for all three minima.

There is a finite-field obstruction even before the row-budget test. At $p=233$, $M(a)-1$ has one root, $146$. At $p=65537$, $M(a)-1$ has no roots and $M(a)+1$ has just the root $64265$. At $a=-17$ the midpoint is $45856$ modulo 65537. Consequently an unpadded unit-gap triangle cannot have any multiple of 65537 as its lower endpoint. The spectators in the last table change the starting residue. These results concern the octahedral sum at fixed tetrahedral height. The [earlier four-flip tournament construction](../five_site_fermat_lifts_20261203/ROWS.md) changes a five-mark tetrahedral sum by one while updating the ordinary Hamiltonian count by two.

## A fixed move for every sufficiently large prime and its septuple

**PROVED.** Fix the two-row move $(5,11)\to(9,9)$ above. Its initial octahedral sum is 976. Let $m_O(n)$ be the minimum number of positive octahedral numbers summing to $n$, with $m_O(0)=0$. For each $h\ge976$, the exact row requirement for this fixed move is $2+m_O(h-976)$. Indeed the unchanged rows must sum to precisely $h-976$, and every representation of that residual supplies the spectators. For two starts $h,7h$, using the same changed pair, the minimum common budget is consequently
$$
 2+\max\{m_O(h-976),m_O(7h-976)\}.
$$
In particular this works for every prime $p\ge977$. The repository's proved eight-summand bound gives ten rows at both starts. Brady's effective seven-summand theorem gives nine at both starts whenever $p>976+e^{10^7}$. Universal nine-row coverage for this fixed move at **all integer starts** $h\ge976$ is equivalent in both directions to Pollock's seven-octahedral-number conjecture, by translation of the residual. [All-integer eight-term proof](../pollock_dual_solids_eight_bridge_20261203/README.md) · [Brady's seven-term theorem](https://arxiv.org/abs/1509.04316)

Within the established range $0\le h-976\le10^9$, precisely the translates by 976 of the 168 six-term and 12 seven-term exceptions require eight and nine rows respectively for this fixed move. The latter list gives prime starts $1031,1049,1201$ (residuals $55,73,225$). [Finite octahedral exceptions and their scope](../chanpak_packets_octahedral_20261203/STEPS.md)

Run `python3 -B 05-knowledge/results/odd_leg_fifteen_chanpak_20261203/check_rows.py` for the [exact row-budget search](check_rows.py).

Run `gp -q 05-knowledge/results/odd_leg_fifteen_chanpak_20261203/check_figurate.gp` from the repository root. The [PARI/GP checker](check_figurate.gp) uses exact primality tests, polynomial arithmetic over finite fields, Euclid's parametrization and the bounded integer searches specified above.
