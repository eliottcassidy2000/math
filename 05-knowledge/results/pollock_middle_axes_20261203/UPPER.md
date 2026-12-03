# Seven positive octahedral terms above exp(964520) in every residue class

**PROVED, using the repository's two previously certified quaternion graphs.** Every integer $N>\exp(964520)$ is the sum of seven positive octahedral numbers $O(u)=(2u^3+u)/3$. The strongest previous universal cutoff in this route was $\exp(4927520)$. Its classes $0,\pm1\bmod5$ already passed at $\exp(964520)$; the new argument covers **both** remaining classes $\pm2$. The finite gap persists. [Previous five-adic branches and graph certificates](../pollock_five_adic_scale_branch_20261203/README.md) · [Collision estimates](../pollock_trillion_seed_small_form_20261203/README.md)

## Switch the ternary form after choosing the singleton

For a triple $f=(a,b,c)$ write $r_f=abc$ and $B_f(T)=2\sum_{h\in f}O(hT)$. Use
$$
 f=(29,33,49),\qquad g=(33,37,41).
$$
They have equal coefficient sum 111 and both products are 1 modulo 4. Their cubic moments differ, giving the exact identity
$$
 B_f(T)-B_g(T)=29952T^3\equiv0\pmod{16T}.
$$
Consequently a single small positive singleton can impose the required 2-adic and 3-adic conditions on both ternary forms at once. The cubic moment difference makes their **modulo-five** conditions complementary.

For $N\equiv2,-2\pmod5$ choose, respectively, a $2,3$-smooth scale $T\equiv1,-1\pmod5$ with $68^3<N/T^3<69^3$. For each $i=1,2$, find $0<u_i\le48T$ with
$$
 O(u_i)\equiv N-B_f(T)-4Ti\pmod{16T}.
$$
For existence take $u_i=3y_i$. The polynomial $O(3y)=18y^3+y$ is bijective on every power of 2 and 3: it is the identity modulo the prime and its derivative is a unit, so ordinary digit lifting applies. Choose a positive representative $y_i\le16T$. By the baseline identity, the congruence also holds with $g$.

For each $i$ separately, choose a form $h\in\{f,g\}$ such that
$$
 r_h(N-B_h(T)-O(u_i))\equiv\pm4T\pmod5 .
$$
The following complete list shows why this choice always exists, irrespective of the singleton already chosen.

| $N,T\bmod5$ | Allowed $u_i\bmod5$ for $f$ | Allowed $u_i\bmod5$ for $g$ |
|---|---|---|
| $2,1$ | $0,1,2$ | $1,2,3,4$ |
| $3,4$ | $0,3,4$ | $1,2,3,4$ |

Write $h_i$ for the chosen form, $m_i=(N-B_{h_i}(T)-O(u_i))/(4T)$ and $M_i=r_{h_i}m_i$. Then $M_i\equiv i\pmod4$ and $M_i\equiv\pm1\pmod5$. The first norm is odd, the second has 2-adic valuation one, so their squarefree parts differ.

## Apply the two graph certificates to the appropriate candidate

Brady's Lemma 10 gives a lower bound for the primitive three-square count $t(M_i)$ for at least one of these two integers. Its hypotheses concern their squarefree parts and their residues at 2. They do not require equal attached ternary forms. With $\epsilon=1/5000000$ the certified product bound is $t(M_i)\ge CM_i^{1/2-\epsilon}$, where $C=12\epsilon/(11(22/7))$. Apply the graph and collision bound **for this particular $h_i$** to this one integer $M_i$. In detail, the [five-adic proof](../pollock_five_adic_scale_branch_20261203/README.md) verifies $2b+b\sum a_j<1$ for $\log M_i\ge643000$ in form $f$ and for $\log M_i\ge612000$ in form $g$, with $v_2(4M_i)\in\{2,3\}$ and $5\nmid M_i$. The nonzero square condition on $-M_i$ holds by the table. The proof then yields a primitive representation $m_i=h_{i,1}x^2+h_{i,2}y^2+h_{i,3}z^2$. No simultaneous representation of both candidates is needed. [Brady, Lemmas 7–10](https://arxiv.org/html/1509.04316v2#S6)

For either form $h$ the integer checks
$$
 3\cdot68^3>4\sum h_j^3+2\cdot48^3+12+2\sum h_j+48,\qquad
 3\cdot69^3<4\sum h_j^3+12(\min h_j)^3
$$
give $T^2<m_i<(\min h_{i,j})^3T^2$. The first estimate keeps the full linear correction at $T=1$ and so holds for all $T\ge1$. Since $T>N^{1/3}/69$, $T^2>\exp(643000)$. Every coordinate in the ternary representation has absolute value less than $(\min h_{i,j})T$. The six positive indices $h_{i,1}T\pm x,h_{i,2}T\pm y,h_{i,3}T\pm z$, together with $u_i$, give the requested sum by $O(w+x)+O(w-x)=2O(w)+4wx^2$.

For the scale, start with the largest power of two of the required residue modulo 5 at most $N^{1/3}/69$. Its distance in ratio from that lower scale edge is less than 16. While it is at or below the edge, multiply by $3^{212}/2^{336}$. This quotient is 1 modulo 5, lies strictly between 1 and $69/68$, and its 400th power exceeds 16. The initial dyadic exponent exceeds $400\cdot336$ since $\log N>964520$. Thus the first crossing supplies the asserted integer scale. This use of smooth scales does not require $N$ to take an octahedral value modulo any auxiliary prime.

## The zero residue on the smaller graph alone

**PROVED.** Every positive multiple of five above $\exp(918020)$ also admits seven positive terms. This removes the former $\exp(964520)$ bottleneck *within* the zero class. Together with the inherited $\pm1$ theorem this gives $\exp(918020)$ on three classes. The $\pm2$ proof above still uses the other graph.

Use $g=(33,37,41)$, write $r=\prod g$ and take $T=2^k5^e$ divisible by 80 with $69<N^{1/3}/T<70$. Start with the largest $5\cdot2^k$ below $N^{1/3}/70$ and increase by $5^{28}/2^{65}$ until crossing that edge. Its 72nd power exceeds 2. The original dyadic exponent retains at least four powers of two. CRT at 2 and a simple root $0\bmod5$ give a port $0<u_0\le4T$ with $O(u_0)\equiv N-B_g(T)\pmod{4T}$ and $5\mid u_0$. Let
$$
 u_j=u_0+4Tj,\qquad M_j=r(N-B_g(T)-O(u_j))/(4T).
$$
Since $80\mid T$, the sequence $M_j\bmod80$ is affine with slope $-r(6u_0^2+1)/3$, a unit whose residue at 5 is 3. Fractions use the inverse of 3 modulo 80. Call an entry eligible if it is $\pm1\bmod5$ and has residue $1,3,5\bmod8$ or $2\bmod4$. Mark it by its 2-adic squareclass, namely its valuation modulo 2 and its odd part modulo 8. Different marks ensure different squarefree parts.

Every **fourteen successive** entries have eligible entries with two different marks. This finite assertion enumerates the eight odd slopes modulo 16 and the 80 possible cyclic starting positions. The affine intercept is absorbed by a cyclic shift because the slope is a unit. Thus the selected two ports obey $u_j\le56T$. Both derived $m_j=M_j/r$ exceed $T^2>\exp(612000)$ and are less than $33^3T^2$, by the indicated scale window. Brady's Lemma 10 expressly admits $3\bmod8$, while Lemmas 9 and 17 require the nonzero square condition at 5 and the scale inequalities. The repo's refined collision estimates use only $v_2(4M_j)\in\{2,3\}$ at 2; both hold as appropriate for the eligible set. Therefore the smaller graph supplies at least one representation as before. [Brady, Lemmas 9–10 and 17](https://arxiv.org/html/1509.04316v2#S6) · [Smaller graph](../pollock_five_adic_scale_branch_20261203/README.md)

**Relation to an eight-term repair.** From any eight-term input summing to a height above the new bound one may compute these candidates, enumerate the bounded ternary representations in both, and replace the input by the resulting seven terms. This proof controls the height. It places no restriction on how many of the input terms survive. Below the threshold, the previously proved coherent Ferrers-row repair still supplies the certified finite range. [Ferrers paths](../pollock_ferrers_local_moves_20261203/OGLUE.md)

Run `python3 -B upper_check.py` here to verify the common baseline, the complementary residues, the positivity margins and the scale bounds in integer arithmetic. The inherited analytic dependencies have their own graph and collision replay commands. [Selector checker](upper_check.py)

## Six positive terms on one infinite exponent progression

**PROVED.** For every positive exponent $k\equiv3\pmod6$, the height $7(2^k+1)$ is a sum of at most six positive octahedral numbers. For $k\ge15$ the following construction gives exactly six, with a common odd sum for the two indices in each of three pairs.

Write $k=3b$, $X=2^b+1$, $s=7X/3$, and $h=(s-1)/2$. Since $b$ is odd, $s$ is an odd integer. Put $T_j=j(j+1)/2$. Direct expansion gives
$$
 O(h-j)+O(h+1+j)=\frac{s^3+5s}{6}+4sT_j.
$$
Since $2^{3b}+1=X(X^2-3X+3)$, the triangular residual after three such pairs is
$$
 R=\frac{3(X^2-3X+3)-(s^2+5)/2}{4}
   =\frac{5X^2-162X+117}{72}.
$$
For $b\ge5$, $X\equiv1\pmod4$, so both summands in the numerator of the first expression before subtraction are 3 modulo 4. Thus $R$ is an integer. At $X=33$ it is 3, and its quadratic numerator increases thereafter. Also $T_h-R=(44X^2+162X-126)/72>0$. By Gauss's three-triangular-number theorem, $R=T_{j_1}+T_{j_2}+T_{j_3}$ with all $j_i\ge0$. Each $j_i<h$, so each of the six resulting indices is positive. Gauss's theorem here also follows directly by applying Legendre's three-square theorem to $8R+3$, whose three squares must be odd. The small exponents give $63=O(3)+O(4)$ and $3591=O(4)+O(8)+O(11)+2O(12)$.
