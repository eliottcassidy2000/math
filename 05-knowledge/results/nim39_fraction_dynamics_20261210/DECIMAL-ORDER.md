# How much order can a product of decimal units retain?

**PROVED.** Eight decimal places suffice for the entire **ordered** word of twelve four-way placements, even if each factor must reduce to the [original label](DECIMAL-SHEETS.md) $1,3,19,37$ modulo 40. Seven are impossible by the number of units, $4\cdot10^6<4^{12}$. The eight-place construction uses named slots and lets the factor at slot 10 depend on slot 9, and that at 12 on 11. All other slots use independent labels. Nine places suffice with every factor independent.

This is an auxiliary encoding. The fixed product of the original labels remembers only the histogram even at infinite precision. All constructions here retain the original product modulo 40 at **every prefix**. Thus they retain both sheet reports and the missing-letter test by division of final digits, including at the two steps with memory. No order data are attributed to a geometric norm.

## The exact capacity at every length

Let $q$ be one of the 16 units modulo 40. Read $X,Y,Z$ by the three characters in [the table](DECIMAL-SHEETS.md#why-these-numbers). Write $b=X+Y+Z$ and $q=3^{X+2H}\bmod10$, with bits computed modulo two. Set $r=X+2(H\oplus Y)\in\{0,1,2,3\}$. Equivalently $b=b_3$ is the parity of the third color, and $r$ is the number of low-one letters modulo four. These variables $(r,Y,b)$ are equivalent to $q$ by CRT.

**PROVED.** For every $n\ge1$ the size of the fiber at $q$ is
$$
 N_n(q)=2^{n-2}\left(
 \sum_{0\le j\le n,\ j\equiv r\bmod4}\binom nj
 +\mathbf1_{r=0}(-1)^b+\mathbf1_{r\equiv n\bmod4}(-1)^{b+Y}\right).
$$
For each nonconstant vector of low bits $x$, the conditions on the high bits are two independent equations $\sum y_i=Y$ and $\sum x_i y_i=b$. For $x$ identically zero the second left side vanishes. For $x$ identically one it equals the first. The two correction terms replace the generic counts by the exact counts at those vectors. For each $r$ the maximum occurs at $Y=b=0$.

For precision $k\ge3$, allow a factor to depend on the current prefix. Encoding all $n$ letters is possible exactly when
$$
                  \max_q N_n(q)\ \le\ 10^k/40.
$$
Necessity counts units above a fixed $q$. For sufficiency pad a prefix with unchanged letters on the right to length $n$. Rank the padded word lexicographically within its residue, starting at zero, and assign the unit $q+40\,\mathrm{rank}$ using $1\le q<40$. The empty prefix gets one. Multiply by the new assigned unit divided by the old one modulo $10^k$. The factors telescope, an unchanged letter has factor one, and every factor has the prescribed residue. Equality in the bound allows the last available unit. At lengths 12 and 13 the maxima are $1,081,344$ and $4,259,840$ respectively, straddling $10^8/40=2,500,000$.

## A construction at the limit with only adjacent memory

For $k\ge3$ encode a unit $p\bmod10^k$ by
$$
 q=p\bmod40,\qquad p=(-1)^{V(q)}5^z\bmod 2^k,\qquad
 p=3^\ell\bmod 5^k,\quad j=\ell\bmod5^{k-1}.
$$
Here $V(q)=(q-1)/2\bmod2$, $z$ is taken modulo $2^{k-2}$ and must have parity $Z(q)$ from the table. There are no other constraints. Indeed $5$ has order $2^{k-2}$ by repeated squaring starting at $5-1=4$, and $3$ has order $4\cdot5^{k-1}$ by $3^4-1=80$ and binomial lifting. The first power enumerates the residues one modulo four. The second exponent is fixed modulo four by $q\bmod5$, and fixing $j$ completes it by CRT. Thus $(q,z,j)$ specifies one unit. Products multiply $q$ and add $z,j$ in their respective groups.

Take $k=8$. For the first eight slots, indexed $i=0,\ldots,7$, use the original $q$ for letter $d=0,1,2,3$, take $z=Z(q)$ in $\{0,1\}$ and $j=4^i d$. The last four slots have $j=0$. The sum of the first eight entries is at most $65535<78125=5^7$, so $j$ decodes all eight letters immediately. Divide off their factors.

Group the last four letters into two ordered pairs. Within either pair the original product $s\bmod40$ has exactly two preimages. Let $h=0,1$ indicate lexicographic position among them, with zero first. Use the following two rows.

| $s$ | 1 | 3 | 9 | 17 | 19 | 23 | 31 | 37 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $A(s)$ | 0 | 7 | 2 | 6 | 1 | 12 | 2 | 13 |
| $B(s)$ | 0 | 15 | 12 | 2 | 5 | 14 | 0 | 3 |

Assign the two pairs $(s,A(s)+16h_A,0)$ and $(t,B(t)+32h_B,0)$. Both rows have the required parity. **FINITE-EXACT.** The 64 values
$$
             (st\bmod40,\ A(s)+B(t)\bmod16)
$$
are distinct, certified by the two nested loops in [decimal_order.py](decimal_order.py). Hence recover $s,t$, subtract the two base entries from the observed $z$ modulo 64, and divide the least nonnegative result by 16 to get $h_A+2h_B$. This recovers both ordered pairs. To implement any pair product $U(a,b)$ as two steps, emit $U(a,0)$ and then $U(a,b)/U(a,0)$. Each step has exactly the required original residue. Only the first letter of the current pair needs to be remembered.

## Independent option

At $k=9$ take the first nine digits in $j$ as above, since $4^9<5^8$. For the last three slots keep $j=0$, take the original $q$ at each slot and use these $z$ rows in letter order
$$
             (0,21,29,73),\qquad(0,25,115,3),\qquad(0,125,81,53).
$$
**FINITE-EXACT.** The 64 triples have different $(q,z)$ products modulo 40 and 128 respectively. Whether eight places suffice with fully independent factors is **OPEN** here.

Run **python3 -B decimal_order.py** in this directory. Besides checking the count formula through length 64, it constructs actual decimal units and decodes all 65,536 heads and 256 tails separately at eight places, then all 262,144 heads and 64 tails at nine. The direct separation via $j$ proves that these tests cover every concatenation.

## Why eight independent two-way ambiguities cannot work

**PROVED.** At eight places, suppose eight named slots have independent factors, and at each the four letters split into two pairs with equal $j$ inside each pair. This includes reserving four base-four digits and eight binary digits in $j$ and trying to resolve the remaining eight binary choices from $q,z$. Such a scheme always fails if the other factors are independent too.

Fix the other slots. Forget $q\bmod40$ down to $u\bmod20$ while keeping $z$. This loses nothing since the two lifts differ by four modulo eight and have opposite $Z$. The remaining group is
$$
                   G=(\mathbb Z/20)^\times\times\mathbb Z/64.
$$
Use any of the three nonzero binary characters $\chi=X,V,X+V$ of the unit factor. In a slot write its two pairs as $(0,d)$ and $(a,b)$, where 0 denotes unchanged. The changes in $u$ have the same character on both pairs, since the product of all four labels has trivial quadratic characters. The changes in $z$ have opposite parities. Choose the pair whose change in $z$ has parity $\chi(\Delta u)$, where $\Delta u$ is a quotient. This can be done independently at all eight slots.

All $2^8$ resulting products have the same $j$ and occupy one coset of the 256-element subgroup $z\bmod2=\chi(u)$. Injectivity would fill that coset. Its projection to $z$ is uniform since $\chi$ is onto. If the eight differences are $v_i$ in the $z$ coordinate, uniformity gives
$$
          \prod_i(1+\zeta^{v_i})=0
$$
for each primitive root of unity of order $2^m$, $m=2,\ldots,6$, by summing over the subset choices. Thus for each $m$ some $v_i$ has valuation exactly $m-1$. This requires five distinct **even** differences. But for each slot the character pair $(X,V)$ on its letter $d$ is one of the three nonzero vectors. Exactly one of the three choices of $\chi$ therefore selects an even difference there. Running the argument for all three characters would require 15 slots among eight. This excludes the specified partitions. It leaves room for other encodings of $j$ and for factors with memory.
