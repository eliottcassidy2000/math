# Exponential odd moduli inside one fixed height window

**PROVED.** Use either the [area pair](chan-pak-eight-vertex-area.md) or the [diagonal pair](chan-pak-terminal-scale-dichotomy.md#the-second-construction), with its fixed eight vertices and initial zero. Use arbitrary fixed exterior letters on both sides of a free contiguous middle $w$ of $k$ sites. Denote by $H$ the lower-board reading (the board labelled minus) and by $B(w)$ the corresponding signed area $\mathcal A(w)$ or diagonal sum $J(w)$, with zero boundary convention.

There are absolute $\delta,c>0$ such that for all sufficiently large $k$, every odd $q\le 2^{\delta k}$, every $z\bmod q$ and either pair,
$$
 \#\{w:B(w)=0,\ H\equiv z\bmod q\}
   =\frac{\#\{w:B(w)=0\}}q(1+O(2^{-ck})).                       \tag{1}
$$
The estimate is uniform in the length and contents of the fixed exterior. In particular a logarithmic number of free sites suffices, with no auxiliary residue suffix even at primes dividing the ordinary prefix height. The same estimate holds for $B(w)=s$ for every fixed integer $s$ with threshold depending on $s$. A height difference of two requires the compatible exterior guards below.

## Starting at a requested answer

Choose $N=2r+k+2$, $r\ge1$, and a real target $C3^{N-1}\le T\le C3^N$. Use $C=3252$ for area and $C=4842$ for diagonal. Choose the chain after the initial zero to be $0^{r+1}w0t$ where $t$ consists of $r$ letters over $0,1$ chosen by the [ternary address algorithm](chan-pak-guarded-height-windows.md#a-ternary-address-with-binary-choices). The final site is zero. Both [the area formula with one final zero](chan-pak-alternating-endpoints.md#an-alternating-endpoint-matrix) and the diagonal formula give gain two when $B(w)=0$. Exactly the same active-slot argument as in the [interior window](chan-pak-interior-residue-window.md#height-distinctness-and-the-remaining-gap) gives
$$
               H\equiv z\bmod q,\qquad |H-T|\le17954\cdot 2^r3^{N-r} .          \tag{2}
$$
The number of words yielding (2) with gain two is $\gg4^k/(q\sqrt k)$ by (1), [the area count](chan-pak-eight-vertex-area.md) and [the diagonal conditional minimum](chan-pak-alternating-endpoints.md#keeping-the-whole-first-row). The number of distinct lower integers in this family is at least $\gg 2^{k/4}/(q\sqrt k)$. Indeed freeze the first row and all but the separated second-row bits in the [distinctness proof](chan-pak-guarded-height-windows.md#separating-actual-integer-readings) by averaging over all successful words. That proof separates all settings of the remaining $k/4-O(1)$ bits, irrespective of any congruence. We may take $\delta<1/4$.

For example fix $0<\lambda<1$, take $k=\lambda N+O(1)$ adjusting parity, then $r=(N-k-2)/2$. Every sufficiently large $T$ has such pairs in every prescribed odd-modulus class up to $q\le T^{\delta\lambda\log_3(2)/2}$ at distance
$$
                 O(T^{\,1-(1-\lambda)\log_3(3/2)/2}).
$$
Taking $z=T\bmod q$ for odd integer $T$ puts the error in $2q\mathbb Z$. **OPEN.** These exponents still leave many possible quotients. The estimate controls local probabilities in a common window but does not imply that the prescribed integer itself occurs.

## Fourier reduction

Use uniform independent free bits and $e(t)=\exp(2\pi i t)$. We prove for primitive $b\bmod q$, odd $q>1$ in the indicated range and every real $\theta$,
$$
             |\mathbb E\,e(bH/q+\theta B(w))|\le 2^{-c_0 k}.     \tag{3}
$$
The signed statistic is quadratic. Integrate (3) against $e(-s\theta)$ on $[0,1]$, and take the finite Fourier sum over reduced conductors dividing $q$. The absolute error in the unconditional joint probability is $O(2^{-c_0k})$. The probability of any fixed signed value is $\gg_s1/\sqrt k$. For zero this was cited above. For other values concatenate $|s|$ short words of the required sign separated from each other and a balanced word by zeros. For area use $23,32$ and for diagonal use $23$ and $12$, whose diagonal sums are respectively 1 and $-1$. Shrinking $\delta,c$ proves (1).

Number chain sites after the fixed prefix starting at one, writing $x,y$ for apex win bits. Let $K$ be the number of Hamilton paths of the chain with its two apices alone. Write $h=105,365$ for the ordinary prefix heights. In the free variables
$$
                         H=hK+P_{\le3}.                          \tag{4}
$$
Here $P_{\le3}$ is an integer polynomial of degree at most three. Each apex has at most two incident tests. For a term of degree four all four tests must be in the middle. In particular both later slots after the apices must start in the chain. The entire ordinary prefix must therefore occur in the initial slot, with $h$ choices independently. This also works with repeated site indices across rows. If $d=q/\gcd(q,h)>1$ it suffices to prove (3) at primitive conductor $d$ for $K$ plus an arbitrary real cubic twist. For $\gcd(d,30)=1$ this is exactly [the four-contact estimate (1)](chan-pak-two-apex-four-contact-lift.md). We give the extensions needed at 3 and 5 and when $d=1$.

## Large odd conductors for the single reading

Here $d$ is sufficiently large and odd. Use sections 1 through 5 of the [four-contact argument](chan-pak-two-apex-four-contact-lift.md), specializing to $K_1$ only. We spell out the changes since powers of three make some geometric ratios nonunits.

Repeat guarded groups $Y\,X_1\,Y\,X_2\,Y\,X_1\,Y$ where each $Y$ is $T^- Z T^+$. The $X$ sites vary only in $x$, the other blocks only in $y$. Freeze other bits, leaving at least two intervening sites between blocks. Each group has length $O(\log d)$, so $\gg k/\log d$ groups fit for sufficiently small $\delta$. Difference the $X_1,X_2,Z$ blocks against independent copies by three Cauchy–Schwarz steps. Only terms with one bit in each of the three classes and one in the tests contribute to the linear phase on $T^\pm$. The cubic twist disappears from this phase. Write $\Delta_i$ for the signed bit differences.

For two second-row sites in one $Y$ at distance $a\ge2$, the coefficient after the first two differences, in numerator units, is
$$
 C_1 f_1(a)+C_2 f_2(a),\qquad
 f_1(a)=2^{a-1},\qquad f_2(a)=(3^{a-1}+1)/2^a .
$$
For each pair $i<j$ across the two $X$ classes, add $b'2^{j-i-1}\Delta_i\Delta_j$ to $C_2$ if the pair spans the region $Y$ and to $C_1$ otherwise. Here $b'$ is the primitive numerator at conductor $d$. This is the $s=1$ coefficient in the cited section 1 and uses only inversion of two. Its change across a single $X_1$ block in the $C_2$ coordinate is
$$
   \sum_i\Delta_i(U2^{-i}+V2^i),\quad
   U=(b'/2)\sum_{j\text{ right}}\Delta_j2^j,\quad
   V=-(b'/2)\sum_{j\text{ left}}\Delta_j2^{-j},
$$
where $j$ ranges over $X_2$. The two $U$ values in the same group differ by the local $X_2$ sum times a unit.

The needed projection is $D=C_1/2-C_2$. Its change is $-3/2$ times the preceding change, costing at most a factor three in additive order. Apply the forward-shift filter
$$
                Q(S)=(2S-1)(2S-3)(3S-2)
$$
to the test coefficients. With three sites fixed and the test site moving through a free interval, every slot arrangement has two consecutive numbers of available parts on the two sides, each at most three. A zero count kills the term because of the intervening sites. The four possible geometric terms have ratios $2,1/2,3/2,2/3$ over the rationals. **Filter before reduction.** Each unwanted term has an integer first-order recurrence given by the corresponding factor of $Q$, since the counts are products of nonnegative powers of the available part counts. This works even when 3 divides $d$. The remaining term has ratio 2, an invertible residue, so the filtered coefficients in each test block are $2^i v_\pm$. Terms from outside $Z$ sites have the same coefficient formula throughout the span of both tests, hence cancel in the difference. The local terms give
$$
           v_+-v_-=Q(2)D\sum_{j\in Z}\Delta_j2^{-j}\pmod d,
           \qquad Q(2)=12.
$$
The fixed multiplier costs at most a factor twelve in additive order.


For completeness these order estimates yield exponential decay as follows. The single-coordinate and two-coordinate atom bounds of the cited section 4 apply verbatim with $z=2$. Use $X_2$ blocks of length a sufficiently small positive multiple of $\log d$. Except with probability $d^{-\Omega(1)}$ per group the local difference of $U$ values has order exceeding $d^\eta$ for some $\eta>0$. Indeed short binary sums are injective modulo the relevant additive order after fixing the second copy and there are $O(d^{2\eta})$ residues of order at most $d^\eta$. One of the two $U$ values has order exceeding $d^{\eta/2}$. Conditional on the $X_2$ blocks choose such an $X_1$ block of length a sufficiently small positive multiple of $\log d$ depending on $\eta$. The two-coordinate bound gives maximum atom $d^{-\Omega(1)}$ for its change. Consequently a neighboring $Y$ has $D$ of order exceeding another fixed power of $d$, except on an event of probability $d^{-\Omega(1)}$. Choose such a region given the $X$ data. The single-coordinate bound on a sufficiently short logarithmic $Z$ gives maximum atom $d^{-\Omega(1)}$ for the local amplitude difference.

Use $\lceil\log_2 d\rceil+2$ consecutive filtered values on each test, with three extra sites for the filter. The small-energy carry count from the cited section 5 applies with ratio 2. There are at most $d^{o_{\epsilon\to0}(1)}$ times an absolute constant possible amplitudes whose squared distances to integers after division by $d$ sum to at most $\epsilon$ times the test length. Thus if both tests have small energy the local difference belongs to a difference set of this same subpower size. This costs $d^{-\Omega(1)}$ in probability by choosing $\epsilon$ sufficiently small. Otherwise the Fourier product of independent test bits costs $d^{-\Omega(1)}$, since the filter increases squared energy by at most a fixed factor. At each stage the necessary local differences use disjoint local randomness conditional on the preceding classes. More explicitly the first success event uses only the local $X_2$ block, the next only the selected local $X_1$ block given all $X_2$, and the last only the selected local $Z$ given all $X$. Averaging in reverse order gives $d^{-\Omega(1)}$ per group, hence exponential decay after the eighth root. No ratio with denominator three was inverted modulo $d$.

## A local test for bounded conductors

Suppose first $d>1$ is bounded, and let $p$ be any prime divisor of $d$. It suffices to detect a nonzero mixed coefficient modulo $p$. Use disjoint repeated groups of the following ordered sites with guards between groups,
$$
               j_-<i_-<k_0<t_-<t_+<j_+<i_+ .
$$
Here $i_\pm,j_\pm$ are first-row pairs, $k_0$ is a second-row singleton and $t_\pm$ a second-row pair. Take all the first-row sites congruent modulo $p-1$, and $t_-=k_0+1$, $t_+=k_0+p$. Keep all other gaps at least two. One concrete pattern, with $u=p-1$, is the list
$$
              3,\ 3+u,\ 3+2u,\ 4+2u,\ 4+3u,\ 3+5u,\ 3+6u .
$$
Expose the sum of the bits in each pair. A group with all paired sums one occurs with fixed positive probability independently. In such groups the choices of which bit is one are independent fair bits. Freeze all other sites and failed groups.

Take the coefficient with one orientation bit from each pair and the singleton bit. This means taking signed differences across the corresponding pairs. For first-row sites $i,j$ the coefficient before differencing the pairs is $2^{|j-i|-1} f_\ell(a)$ with $a=|t-k_0|$, and $\ell=2$ for a spanning pair, 1 otherwise. At distance one the correct values are
$$
                  f_1(1)=2,\qquad f_2(1)=1 .
$$
Indeed the reverse order of the second apex contacts, normally killed by a zero number of parts in the gap in the one-slot case, contributes one when the gap is empty. The two-slot formula still applies. For $p\ge5$ both $f_1(p),f_2(p)$ equal 1 modulo $p$. At $p=3$ these values are 1 and 2 modulo three. Thus the orientation coefficient on a single group is
$$
           (f_1(1)-f_1(p))-(f_2(1)-f_2(p))
                  \equiv\begin{cases}1&p\ge5,\\2&p=3.\end{cases}       \tag{5}
$$
The factor $2^{|j-i|-1}$ is $1/2$ modulo $p$ and each spanning type occurs twice with opposite sign to the other type.

All off-diagonal contributions vanish **modulo $p$**. If the singleton is outside the test pair's group, the two possible test positions stay on the same side of each of the other three selected sites with gaps at least two. Moving between them preserves the coefficient modulo $p$ by the available-part geometric formula. If a part count is divisible by $p$, an intervening free site already kills that term. If the singleton is local but one first-row pair is in an exterior group, moving that pair's site likewise leaves all relative orders unchanged. For the all-exterior case a separate observation is useful. The two first-row pairs are interlaced, with the $j$ pair's left site outside the $i$ pair and its right site inside. When both first-row pairs are in the **same exterior group**, the two second-row sites are on one side of both of them, so the explicit coefficient is always $2^{|j-i|-1}f_1(a)$ and is unchanged modulo $p$ even when first-row order changes.

Apply Cauchy–Schwarz differences to the $i$ orientations, $j$ orientations and singleton bits. All terms of degree at most three disappear from the remaining linear test coefficients. At a retained test, modulo $p$ its numerator is the unit (5) times the primitive numerator and the product of the three local differences. With probability $1/8$ the product is nonzero, independently by group. Whenever nonzero the test average has absolute value at most $\cos(\pi/d)<1$ since the coefficient cannot vanish modulo $d$. This gives exponential decay, including the preliminary averaging over the paired sums. The bound is uniform over the remaining finite range of conductors.

## When the prefix kills the quartic part

Now $q\mid h$. For a prime $p\mid q$ with $p\ge5$ use the preceding groups without the $j$ pair. The coefficient of $x_i y_{k_0}y_t$ modulo $p$ with $i$ outside the second-row pair is
$$
               P_A\,2^{i-1} f_\ell(|t-k_0|),
       \qquad \ell=1\text{ for }i<\min(t,k_0),\quad
              \ell=2\text{ for }i>\max(t,k_0).                 \tag{6}
$$
The index $i$ here is absolute in the chain after the fixed initial zero. $P_A$ counts prefix splits into two paths with the second starting at a first-apex win. Its value is 2214 for area and 774 for diagonal, a unit at the respective primes $5,7$ and $5,73$.

To see (6), both incidences of the second apex must be on the chain. If both later slots start on the chain all prefix vertices lie in slot zero, so the contribution is divisible by $h$. The only remaining cubic pattern has the first apex's outgoing contact in the prefix, with its incoming chain site $i$. This contributes $P_A$, regardless of apex order. Both incoming contacts supply minus signs so the sign is positive. Write $j<l$ for the second-row sites and $a=l-j$. If $i<j$, only the first-then-second apex order contributes. The forward assignment at the second apex gives $2^{i-1}2^{a-1}$ and the reverse adds $2^{i-1}$ only at $a=1$. If $i>l$ both orders give $2^{j-1}2^{i-l-1}(3^{a-1}+1)$ each by the same slot count. These are exactly (6). The top degree is three modulo $q$ since $q\mid h$, so the cubic formula does not depend on exterior bits.

Taking the $i,t$ orientation differences now gives (5) times $P_A 2^{i_- -1}$, again a unit. Off-diagonal contributions vanish by moving the exterior site as before. The same geometric argument works for the three contacts since the first apex's later slot has already started and moving the tested chain endpoint again changes the number of available parts by one. Two Cauchy–Schwarz steps on $i$ orientations and singleton bits suffice, eliminating the quadratic twist from the test coefficients.

Only area with $q=3$ remains. In this case $h=105$, $P_A=2214$ and its other-apex analogue $P_B=210$ all vanish modulo three. Thus the polynomial has degree at most two there. Indeed any three chain tests require one of these three prefix types, and a direct apex-to-apex edge leaves at most two tests. Freeze all $x$ bits, making the area twist linear. For $y_j y_t$ at least two sites from either chain boundary the coefficient modulo three is 1 at distance one and 2 at odd distance at least three. This is a finite transfer calculation. With $Z=M_0$ and $L=M_1-Z$, evaluate the initial prefix row times
$$
                   Z^{j-1}L Z^{t-j-1}L Z^{n-t}F,\qquad j<t,
$$
using $Z^4=Z^2\bmod3$ with $F$ the acceptance column. The two possible parities of positive outer runs of length at least two give the same values, and every gap of at least two intermediate sites depends only on parity. Use the singleton and $t$ pair above with extra guards, so the pair difference is nonzero locally and zero for every exterior singleton. One Cauchy–Schwarz step on the singleton bits finishes (3).

**FINITE-EXACT checks.** Run `python3 -B 04-computation/experiments/chan_pak_odd_conductor.py`. The [checker](../04-computation/experiments/chan_pak_odd_conductor.py) computes the prefix data and the modulo-three matrix certificate, probes (5) and (6) directly by signed differences, and lists residue support at middle lengths 5 through 7 for one fixed exterior. The small widths are illustrations only. The constants and threshold in (1) come from the analytic proof.
