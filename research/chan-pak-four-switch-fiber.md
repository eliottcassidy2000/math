# Moving the ordinary count inside a fixed carry value

**PROVED.** The [four-count interval](chan-pak-six-carry-interval.md) has internal freedom. For all but $O(X^{1-\delta})$ integers $1\le x\le X$, one can fix its exact projected value $x$, both row weights and both full Nim sums, and **still prescribe the ordinary count in one corner modulo $7^a23^b61^c\le X^\delta$**. The same words give the exact factor-seven companions. Here $\delta>0$ is an absolute constant. The weights and Nim sums may depend on $x,X$ but can be chosen before the residue or modulus. The exceptional bound applies in particular to the number of exceptional primes in that interval.

A second version keeps **both** rows Zeckendorf-legal for a constructed sequence of projected values, with exponentially many distinct ordinary counts at each width. These statements concern a projection and an ordinary count on the same input. Exact placement of the ordinary count itself at a named $p$ remains **OPEN**.

## 1. Which count is moving?

Use the [corrected splice](chan-pak-spliced-independent-apices.md), with $w_i=2u_i+v_i$ and
$$D(w)=2F(v)-F(u),\qquad F(x)=\sum_{j=1}^n 2^{j-1}3^{n-j}x_j.$$
For $P=30,Q=11$ the exact identity $c_3(Pw)-c_3(Qw)=2D(w)$ uses two genuinely colliding prefixes at width two. For this application use two order-nine terminals with the following triples:
$$
 K(E_0)=(1917,32376,278919),\quad
 K(E_1)=(1917,32376,279159).
$$
The [checker](../04-computation/experiments/chan_pak_four_switch_fiber.py) gives the outgoing masks and exact subset recursion. The order-eight terminals from the interval note have first coordinate divisible by 23. The new pair avoids that loss.

Write $A=K(B)$ for the order-275 terminal. Take $H_i(z)$ on word $z$ with terminal $E_i\to B$. Then
$$
 H_1(Pw)-H_0(Pw)-H_1(Qw)+H_0(Qw)=480A_3 D(w). \tag{1}
$$
This follows by slot multiplicativity. Replacing $B$ by $C$ multiplies all four counts by seven. The result applies to any one chosen corner, for example $H_0(Pw)$, separately. Their joint distribution cannot be independent because of (1). Both prefixes force strong connectivity, and each height is $O(3^n)$. We take $n=\lceil\log_3(X+1)\rceil$. The digital statistics apply to $w$ with sites numbered from one.

## 2. Make the digital constraints identities

The elementary change $01\to12$ on consecutive letters keeps $D$ fixed. The changes of the two bit rows are $(0,1)$ and $(1,-1)$, respectively. In a group starting at $s$ use four such pairs starting at $s,s+4,s+8,s+12$. Set their four orientations to $0110$ or $1001$, where 0 means the original pair. A switch exchanges these settings. The row differences of the four pairs have signs $+,-,-,+$.

In each 128 consecutive sites starting at a multiple of 128 plus one, allow four independent switches whose starts relative to that multiple are
$$ S=\{1,18,65,82\}. $$
Each switch keeps the row weights. It changes the first row at $s+1,s+5,s+9,s+13$ and the second at these and $s,s+4,s+8,s+12$. In both four-element progressions the upper bits after shifting right by two are four aligned consecutive integers, whose XOR is zero. Thus each switch separately preserves both Nim sums. The remaining sites are fixed. Setting them all to zero makes the full $w$ legal in both rows.

We use two experiments on $N$ consecutive 128-site blocks. Each active block uses four independent fair switches. Either all blocks are active, or each block is active independently with a fixed probability $\rho>0$. Inactive sites and any exterior may be arbitrary, even functions of the active set, fixed before the switches are sampled. Write $\mathbb E_\xi$ for the average over switches at fixed active set $\mathcal A$.

**Character estimate.** Let $H$ be any one of the four counts above. For some $c,\eta>0$ depending only on $\rho$, all $1<q=7^a23^b61^d\le2^{\eta N}$ and all units $h\bmod q$,
$$
 \mathbb E_{\mathcal A}\left|\mathbb E_\xi e(hH/q+R)\right|\le 2^{-cN},
 \qquad e(y)=\exp(2\pi i y), \tag{2}
$$
for any phase polynomial $R$ of degree at most three in the switches. The proof only uses the quartic coefficients. The upper bound can consequently be taken uniformly in every allowed choice of exterior and lower-degree phase, even inside the outer expectation.

## 3. The four-contact calculation

For four distinct elementary pairs beginning at $i<j<k<l$, separated by at least four positions, the coefficient of their four indicator variables in $c_1$ is
$$
 2^{j-i+l-k}\left(-\frac34-\frac5{24}3^{k-j}\right). \tag{3}
$$
Only $XYIJ$ in the run formula contributes. The first comparisons $I,J$ open gaps, while the last comparisons $X,Y$ close gaps. Require $I$ before $Y$ so the middle gap is valid. At the four selected sites these letters occur in open-close-open-close or open-open-close-close order. The numbers of choices at intervening sites are $(2,1,2)$ or $(2,3,2)$ respectively, with one choice outside. The four positions therefore enter geometrically with bases
$$ (1/2,2,1/2,2),\qquad (1/2,2/3,3/2,2). $$
Moving a selected site to the second position of its pair multiplies its contribution by its base $r$. Summing the two changes gives $r$ for a first-row contact and $1-r$ for a second-row contact. Sum the products over both apex orders and all permutations of $I,J,X,Y$ satisfying the preceding tests. The respective totals are $-3,-5/2$ as reproduced in the checker. Removing the selected sites from the free intervals gives factors $1/4$ and $1/12$, proving (3).

For four grouped switches the result is
$$
 2^{j-i+l-k}\left(\alpha+\beta3^{k-j}\right),\qquad
 \alpha=-\tfrac34 P_0(1/2)^2P_0(2)^2,\quad
 \beta=-\tfrac5{24}\prod_{r\in\mathcal R}P_0(r), \tag{4}
$$
where $P_0(r)=(1-r^4)(1-r^8)$ encodes the four signs and $\mathcal R=(2,1/2,3/2,2/3)$. All four sign factors and both constants are units at 7, 23 and 61. The matrix $(r^s)_{s\in S,r\in\mathcal R}$ has determinant $5,16,26$ respectively modulo those primes. The offsets matter because a single progression of stride 128 merges frequencies modulo seven. The ordinary count multiplies (4) by the unit $1917A_1$.

## 4. Separating the quartic term at growing conductors

This is a one-variable-per-switch variant of the [four-contact argument](chan-pak-two-apex-four-contact-lift.md). All arithmetic in the coefficients of (4) below is modulo $q$. Absorb $1917A_1 h$ into $\alpha,\beta$. An additive order means $q/\gcd(q,r)$ for a residue $r$.

Partition the blocks into consecutive groups of length $O(\log(2q))$ with the following internal fields, each consisting of a consecutive stretch of 128-site blocks:
$$
 T\ K\ T\ J\ T\ K\ T\ I\ T\ K\ T\ J\ T\ K\ T .
$$
There are $\gg N/\log(2q)$ groups on decreasing $\eta$. In fields $I,J,K$ vary just the first switch at each active block, fixing the other three. In tests $T$ vary all four. Difference successively in all the $I$, all the $J$ and all the $K$ variables by Cauchy–Schwarz against independent copies. This bounds the eighth power of the absolute conditional mean by the mean absolute value of the linear average over the tests. Indeed at each step square after averaging over the other variables, then expand the square with two copies of the chosen variables. Only terms involving one of each input type and one test variable can influence that last absolute value. Any lower-degree phase contributes a constant there.

Write $\Delta_i$ for the difference of the two input bits at a site, zero if inactive. A test site at $z$ in a given stretch has coefficient $\sum_{r\in\mathcal R}B_r r^z$ by sorting it relative to all triples in (4). This formula is uniform across that stretch. In particular the amplitude $B_2$ comes **only from triples entirely to its left**, because only the final position in (4) has base two. For consecutive tests surrounding a $K$ field the jump in $B_2$ is
$$ \sum_{k\in K}\Delta_k\left(\alpha\,2^{-k}A+\beta(3/2)^k B\right), \tag{5} $$
where, with both sites to the left of the field, one in type $I$ and one in type $J$ in either order,
$$ A=\sum_{i<j}\Delta_i\Delta_j 2^{j-i},\qquad
 B=\sum_{i<j}\Delta_i\Delta_j 2^{-i}(2/3)^j. $$
Indeed the last input of a new left triple lies in the intervening $K$ field. The jump in $B$ between the two $K$ fields surrounding a $J$ field is
$$ \left(\sum_{i<J,\ i\in I}\Delta_i2^{-i}\right)
   \left(\sum_{j\in J}\Delta_j(2/3)^j\right). \tag{6} $$
Finally the difference between the two first factors for the two $J$ fields in a group uses only the intervening $I$ field. Thus every comparison cancels the corresponding exterior contribution.

### Quantitative bounds for the three jumps

For large $q$ choose the lengths of the $I,J,K$ fields successively as sufficiently small positive multiples of $\log q$, decreasing as needed. At each step the following estimates are uniform in the outside data already fixed.

* A single geometric coordinate with ratio $2^{-128}$ or $(2/3)^{128}$ on $m$ blocks has maximum atom $q^{-\Omega(1)}$ modulo any divisor $M\ge q^\sigma$ of $q$, for fixed $\sigma>0$ and $m$ a small enough positive multiple of $\log q$. To see this condition on all activity indicators in the field and the second copies of active bits. Clearing the denominators after removing the common initial unit gives differences of absolute value $\exp(O(m))<M$. The rational root theorem precludes a nontrivial zero polynomial with extreme nonzero coefficients $\pm1$ at either ratio. The expected maximum atom is at most $(1-\rho/2)^m$.
* The same bound holds modulo $q$ for a sum with coefficients $U2^{-k}+V(3/2)^k$ if $V$ has order at least $q^\sigma$. After removing initial units, view the two geometric sums on a field as rational coordinates. Clear the common denominator, a power of two of size $\exp(O(m))$. Three points in one fiber have difference determinant annihilating $V$ modulo $q$. Its absolute size is less than $q^\sigma$, so it vanishes. The fiber lies on a real line. Its bit coefficients have the form $a2^{-128j}+b(3/2)^{128j}$, with $a,b$ not both zero. On one half-length interval up to a bounded loss one term dominates the other by at least four. Ordered in the direction of growth the absolute coefficients there increase by more than a factor two. Thus after fixing the rest at most one assignment of its active bits works. To allow the line to depend on the active set, bound by the worse of a fixed first and last third. Averaging costs at most $2(1-\rho/2)^{\lfloor m/3\rfloor-O(1)}$.
* There are $O(q^{2\tau})$ residues of order at most $q^\tau$, by counting reduced fractions. A sum with maximum atom $q^{-\kappa}$ therefore has order exceeding a small fixed power of $q$ except with probability $q^{-\Omega(1)}$. For a difference of order $>q^\tau$, one of the two terms has order $>q^{\tau/2}$ since orders are submultiplicative under addition.

Apply the first bound to each local $I$ difference. Choose one $J$ with first factor of large order when this succeeds. Given the $I$ data, the chosen $J$ fields are independent across groups. Apply the same bound at the order of the first factor to (6), selecting an adjacent $K$ with $B$ of large order. Given all $I,J$ data, the chosen $K$ fields are independent across groups. The two-coordinate bound applies to (5).

### Test energy

At one active 128-site test block the four fair bits give an absolute linear average bounded by $\exp(-c_0\sum_{s\in S}\|b_s/q\|^2)$, with $b_s$ the four coefficients and $\|\,\|$ distance to an integer. This follows from the cosine bound for a fair bit. Multiplication by a fixed integer row of the adjugate of the matrix in section 3 therefore bounds the average by
$$ \exp(-c_1\|\det(M)\,2^{128j} B_2/q\|^2), $$
where $j$ numbers the block and $M=(r^s)$. This uses the triangle inequality and Cauchy–Schwarz. Crucially the hypothetical coefficients for an active test depend only on the three input differences. They are independent of **all test activity** even if the lower-degree terms depend on that activity. Average over those independent indicators first. Since $1-\rho+\rho\exp(-c_1 x^2)\le\exp(-c_2 x^2)$ for $|x|\le1/2$, this leaves the same bound at every block with $c_2>0$.

On $L=\lceil\log_2 q\rceil+2$ consecutive blocks, at most $q^{o_{\epsilon\to0}(1)}$ amplitudes up to a constant have a sum of squared distances below $\epsilon L$. In fact put $R=2^{128}$, let $y_j$ be centered representatives of the successive amplitudes, and write $y_{j+1}-Ry_j=t_jq$. Each nonzero $t_j$ requires one of the two distances at least $1/(R+1)$. Hence at most $2(R+1)^2\epsilon L$ carries are nonzero and $|t_j|\le R$. Each carry list determines the initial representative since $R^{L-1}>q$. Counting such lists gives the claim by the binomial bound as $\epsilon$ tends to zero. The initial shift and the determinant are units, so the estimate holds for $B_2$ itself.

Choose $\epsilon$ small enough relative to the atom exponent in (5). For both adjacent tests to have small energy, (5) must hit the difference set of two lists of this size. Its conditional probability is $q^{-\Omega(1)}$. Otherwise at least one adjacent test has cost $q^{-\Omega(1)}$. For clarity, after averaging the test activity, bound each selected group's factor by the indicator of its local jump lying in that small difference set plus the energy bound. These indicators use disjoint $K$ fields conditional on $I,J$. Average them first, then use the local failures at $J$ given $I$, then those at $I$. A local failure at any stage costs $q^{-\Omega(1)}$ in probability. This proves a product bound $q^{-\Omega(N/\log q)}$. Taking the eighth root, using Jensen for the activity average, proves (2).

For the remaining bounded conductors take $p\mid q$. In (6) a single active difference at $I$ and then at $J$ makes each local jump nonzero modulo $p$ with positive probability. In (5) it is essential to allow more than one position. For bounded conductors **use all four switches** of a single block at $K$. The two bases $1/2,3/2$ form independent columns of $M\bmod p$. With $B$ nonzero, at least one coefficient is nonzero mod $p$. A difference isolated there has fixed positive probability. At least one adjacent test has a nonzero coefficient modulo $p$ by the same determinant. The test costs a fixed factor below one after averaging its activity. Repeat with disjoint constant-size groups as before.

## 5. How often does the freedom occur?

Take $x$ uniform in $0,\ldots,3^n-1$. Use the integer interval algorithm from [section 2](chan-pak-six-carry-interval.md) of the carry note. On the last $m=128\lfloor n/256\rfloor$ sites the digits from $\{0,1,2\}$ determined by $x\bmod3^m$ are independent uniform digits. Indeed reading from the right takes an invertible weighted residue each time, then divides by three. To justify the sign choice, ignore the exceptional $x<3^n(2/3)^{n-m+1}\cdot4$. Their proportion is exponentially small. Even the largest trailing contribution at all $m$ sites is bounded by $2^{n-m+1}3^m$, so the algorithm stays nonnegative there. One may thus analyze the unconditional uniform residues and add the exceptional probability at the end.

Declare an aligned 128-site block active if all 16 specified elementary pairs read $01$ in the letter alphabet, i.e. digits $(0,2)$. The offset of the trailing region need not be a multiple of 128. Use the longest union of globally aligned complete blocks in it, losing at most two blocks. These events are independent with probability $3^{-32}$. Replace the four pairs in each group of an active block by either complementary orientation pattern. This does not change $D=x$. The weights and Nim sums may change from the original canonical word but are now fixed across the entire switch family. No claim of Zeckendorf legality is made for the unrestricted digits outside these switches.

For every nontrivial character up to the stated conductor bound use (2) and Markov's inequality. Decreasing the exponent, a union bound over at most $2^{2\eta' N}$ characters gives exponentially small exceptional probability and simultaneous bounds $2^{-cN/2}$ for all characters, for some $\eta'>0$. Reduce imprimitive characters to their conductors. Fourier inversion then gives positive probability for every residue at each allowed modulus. Restricting the integer range to $1\le x\le X$ costs at most a constant factor since $3^n\le3(X+1)$. As $N\gg\log X$, choosing one sufficiently small $\delta>0$ proves the opening statement. For the all-active legal construction use $\rho=1$ and set every unused bit to zero. A modulus $7^a$ of exponential size gives exponentially many distinct heights at the same projected value and digital data.

**Limit.** Even setting the ordinary residue equal to $x\bmod q$ does not place the ordinary count at $x$. Indeed here the prefix $30$ or $11$ and large terminal can make the physical scale much higher. The exact target is in the signed difference. A useful next test is to force the remaining integer quotient after reducing the number of auxiliary counts, rather than to add more prescribed digits at a fixed fraction of the width.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_four_switch_fiber.py` for the terminal certificates, permutation sums, three modular determinants, mixed differences on separated switches and (1). The exponential estimates are analytic. The constant $3^{-32}$ and the energy loss make the almost-all result asymptotic.

## 6. Two distinct 301-digit primes with all three local tests equal

**FINITE-EXACT.** Use the same four-pair operation at starts $16,32,\ldots,288$ in a length-303 zero word $w$. Choose $0110$ at a 0 and $1001$ at a 1 of each of the following two 18-bit words:
$$
 000011100010100000,\qquad 000111001010101101 .
$$
Prepend $30$, giving 305 sites. For this test append $B$ directly, without the order-nine terminal. Both tournaments have order 582. Both contact rows are legal, their weights are $(37,73)$ and their full Nim sums are $(1,1)$. The two values of $D(w)$ agree exactly. Their ordinary counts are **different primes** and each is
$$
 p\equiv2017\pmod{9821},\qquad (p\bmod7,p\bmod23,p\bmod61)=(1,16,4).
$$
Replacing $B$ by $C$ gives the two corresponding septuples exactly. Thus even primality, legality, the complete signed reading, both weights, both full Nim sums and these three residues together do not determine one scalar. This is an explicit pair, not a prime-distribution inference from (2).

Discovery split the 18 switches into two sets of nine and paired left and right transfer vectors at a cut. The [checker](../04-computation/experiments/chan_pak_four_switch_fiber.py) instead evaluates the two complete words from scratch and prints the primes after PARI/GP certificate validation. Run the same command as above.
