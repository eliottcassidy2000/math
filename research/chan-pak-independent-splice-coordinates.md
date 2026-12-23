# The three coefficients of the two-apex splice are jointly uniform

**PROVED.** Write $c(w)=(c_1,c_2,c_3)$ for the three coefficients in the [sevenfold splice](chan-pak-spliced-independent-apices.md). The two freely varying contact rows are $u,v$, and the appended block $D$ gives the ordinary count
$$W_D=c_1H(D)+c_2 K_2(D)+c_3 K_3(D).$$
Use the same free interval of $N$ sites, the same two choices of language per row and the same arbitrary exterior as in the [four-contact theorem](chan-pak-two-apex-four-contact-lift.md). At every $q\le 2^{\delta N}$ coprime to 30,
$$
 \Pr(c=b\bmod q)=q^{-3}(1+O(2^{-\gamma N}))
$$
uniformly in $b$, for some absolute $\delta,\gamma>0$. The fixed-weight and Nim conclusions there apply here too. In particular the primitive lower block $B$ from the splice gives every residue of $W_B$ with equal asymptotic frequency even when the modulus divides $H(B)$. In this result it is the **coefficients** that are prescribed, not the three slot counts of the host.

A useful quantitative version is that every nontrivial character of $c$ has exponentially small mean even multiplied by an arbitrary linear bit phase. The distinction between the individual characters and their product matters because the three phases have different degrees.

## 1. Descent through degrees four, three and two

The degree-four part of $c_1$ is exactly that of the ordinary count $H(E(u,v))$ without the appended block. In the assignment formula of the splice the only degree-four term is $XYIJ$. With no appended block the expression is $(1-X)(I(1-Y)+eE)(J+F)$ and gives the same term. Here $X,I,Y,J,E,F$ are the six indicators defined in that formula. Thus the four-contact theorem treats the highest degree.

For degree three the only term of $c_2$ to consider is $-(X+Y)IJ$. For distinct separated sites $i<j$ and $k$, the coefficient of $u_i u_j v_k$ is the negative of
$$
 \begin{cases}
 2^{i-k+n-j}(1+3^{j-i-1}),&k<i,\\
 2^{k-i+n-j}3^{j-k-1},&i<k<j,\\
 2^{j-i-1+n-k},&j<k .
 \end{cases} \tag{1}
$$
Use one-based positions. The two first sites open runs and the last site closes one. If the last site comes first in chain order, no assignment remains for an intervening site before the first opening. In order of increasing position the other two patterns are first-last-first and first-first-last. Their ordinary-site choice counts between and after events are respectively $(2,1,2)$ and $(2,3,2)$, starting with one choice before all events. The repeated row supplies the closing site. For $k<i$ both patterns work with two assignments each, since the first $v$ may begin the middle part or the final one. For $i<k<j$ only the second pattern works with two assignments. For $j<k$ only the first works with one assignment. This proves (1). The last coefficient is simpler,
$$c_3=\sum_{i<j}2^{j-i}3^{n-j}(u_i v_j+v_i u_j). \tag{2}$$

For $c_i$ alone, use a primitive scalar character of conductor $d$ prime to 30. We claim exponential decay with arbitrary lower-degree phase twists, using groups of length $O(\log(2d))$. In addition we can multiply by **arbitrary complex functions bounded by one on the individual blocks**, taking a product of these functions, one per block. This follows by the same successive differences. A product factor on a differenced group separates from the remaining variables when that group is differenced, so Cauchy–Schwarz can discard it before taking that difference. More explicitly use
$$
 |\mathbb E_{U,V} f(U)g(V)e(P(U,V))|^2
 \le \mathbb E_{U,U'} f(U)\overline{f(U')}\,
       \mathbb E_V e(P(U,V)-P(U',V)),
$$
then bound by the mean absolute inner average. Thus the product factors have already gone before any test-block estimates. The blocks here are precisely the regions of independent bits after guards and the unused bits of the other row have been fixed. This also applies to the degree-four proof.

## 2. The two shorter difference estimates

For (2) use the arrangement $T^-\,X\,T^+$ and one difference on the $u$ block $X$, testing the $v$ blocks. In a test variable $k$ the two frequencies are $1/2$ and $2/3$. After applying the filter $2E-1$ in the forward shift $E$, only $2/3$ survives. The difference of its two amplitudes across $X$ is, up to a unit modulo $d$, $\sum_{i\in X}2^{-i}\Delta_i$. Its point masses are $d^{-\Omega(1)}$ on a sufficiently short positive multiple of $\log d$ sites by binary uniqueness. The two small-energy lists for $2/3$ have the same bound as for $3/2$ by reversing each filtered list. The argument in section 5 of the four-contact theorem proves the claim. For bounded $d>1$ an isolated change on one site gives a unit amplitude difference, so one of the test blocks pays a fixed loss.

For (1) repeat groups
$$T\,U_1\,T\,U_2\,T\,U_1\,T$$
differencing twice in the first row and testing the second. The test variable $k$ again has frequencies $1/2$ when outside a spanning pair and $2/3$ inside. Apply the same filter. After dropping a common unit the surviving amplitude in each test block is
$$\sum_{i<T<j}\Delta_i\Delta_j\, 2^{-i}(3/2)^j,$$
where the two sites belong to different input groups. The jump at a $U_1$ block is
$$
 \sum_{i\in U_1}\Delta_i\left(2^{-i}\sum_{j\in U_2\text{ right}}\Delta_j(3/2)^j
             -(3/2)^i\sum_{j\in U_2\text{ left}}\Delta_j 2^{-j}\right).
$$
The difference of the coefficients of $2^{-i}$ at the two $U_1$ blocks uses just the local $U_2$ block. On a sufficiently short multiple of $\log d$ bits it has maximum atom $d^{-\Omega(1)}$ by rational polynomial uniqueness.

The two-coordinate estimate of section 4 of the four-contact proof applies verbatim with coordinates $2^{-i},(3/2)^i$. For clarity, clearing denominators on $h$ consecutive sites costs at most $2^h$ after removing initial units. The integer determinants are $\exp(O(h))$. A large-order coefficient therefore forces each fiber to lie on a real line for small enough $h/\log d$. One term of the equation of a line dominates exponentially in one direction away from a bounded central interval. Spaced centers as in that proof give exponentially small mass. Thus with the same three stages of conditioning, first on all $U_2$, then on the selected $U_1$ choices, then on the test phases, the chance of two neighboring small-energy lists accommodating the jump costs $d^{-\Omega(1)}$ per group. For bounded $d$ take the local $U_2$ difference to be an isolated one. At least one of the two $U_1$ blocks has a nonzero coefficient of $2^{-i}$. The two bases differ by a unit, so among two consecutive interior sites at least one has a nonzero combined coefficient. Varying that site alone makes the jump nonzero with positive probability. This gives the bounded-conductor estimate.

## 3. A finite transfer lets the conductor vary in three coordinates

The assignment formula is a constant-size integer matrix product. For example keep the six indicator bits per apex order, appending a site to each of the three possible gaps and adding the three resulting operators. Evaluate the formulas at the end. Therefore the three outputs modulo $h$ are obtained by multiplying matrices over $\mathbb Z/h$. Across $r$ free blocks one may condition on the matrices of all the blocks, with at most $h^{C r}$ choices for an absolute $C$. Each such constraint is a product of indicators on single blocks.

For a nontrivial character of the triple let the individual conductors be $d_1,d_2,d_3$, of least common multiple $d$ dividing $q$. If $d$ is bounded, take the first nontrivial coordinate in degree order and apply its estimate directly, including the lower-degree twists.

For large $d$ fix a small constant $\theta>0$. If $d_1\ge d^{\theta^2}$ use the degree-four estimate. Otherwise if $d_2\ge d^\theta$ select the cubic, and if both tests fail select the quadratic. In the last case $d_3\ge d^{1-\theta-\theta^2}$. Thus at the chosen coordinate with conductor $d_i$,
$$\log\left(\prod_{j<i}d_j\right)\le 3\theta\log d_i$$
for $\theta$ small. Use its proof with $O(N/\log d_i)$ free blocks. Freeze the transfer matrices modulo $\prod_{j<i}d_j$ so the entire higher-degree twist is constant on every class. Summing the bounds with block indicators costs at most $\exp(O(\theta N))$. This is absorbed by the exponential estimate for small enough $\theta$, because its constant does not depend on the size of $d_i$. The linear twists and lower-degree terms have been allowed throughout. This proves the stated character estimate. Fourier inversion gives the joint law.

## 4. Equal inputs for several sevenfold ladders

Take any fixed positive integer $t$. In the [order-275 construction](chan-pak-spliced-independent-apices.md) join $t$ blocks in forward order, choosing each to be $B$ or $C$. The $j$th slot count of the join is $7^i K_j(B)^t$ if $i$ of the choices are $C$, by multiplicativity. Hence for **every** common pair of input words the resulting ordinary counts are exactly
$$
 L_t,\ 7 L_t,\ldots,7^t L_t,\qquad
 L_t=\sum_{j=1}^3 c_j K_j(B)^t .
$$
The defining vector is primitive for every $t$, so each $L_t$ separately fills all residues at moduli coprime to 30 at the same logarithmic cost in free sites. The fixed order cost is $275t+2$ beyond the free chain. This does not establish exact placement at a specified integer.

There is a precise loss when **the same word** must serve different values of $t$. For $p=7,23,61$ the valuations of $(K_2(B),K_3(B))$ are respectively $(12,13),(5,14),(3,2)$, while $H(B)$ is a unit. Thus
$$
 L_t\equiv H(B)^t c_1\pmod{p^{t d_p}},\qquad
 d_7=12,\ d_{23}=5,\ d_{61}=2.
$$
In each case the two valuations are unequal. The next digit contributed by the lower-valuation slot is freely prescribable at fixed $c_1$ by the joint theorem, since its normalized coefficient is a unit and the other term still vanishes at that precision. It is $c_2$ for 7 and 23 and $c_3$ for 61. This supplies an explicit point of separation between 23 and 61 on the physical sevenfold construction.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_two_apex_23_61.py` for the cubic and quadratic coefficient checks, the divisibility profile, and the [terminal construction](chan-pak-spliced-independent-apices.md) for the full certificate.
