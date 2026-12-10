# Two crossing flips: full residue classes at the sharp cubic scale

The transitive two-crossing-flip family has $\Theta((\log X)^3)$ gains up to $X$ [without a modulus](https://github.com/eliottcassidy2000/math/blob/d9569489a22139826798c2a7fe54c182e78d0f8a/05-knowledge/results/chan_pak_fixed_start_multiflip_sparse_spectrum_20261210.md). Here are moduli for which **every individual residue class still has that cubic order**. Examples include every $3^a$, every prime power $p^a$ at which 2 is primitive, and every $2027^a2029^b$. The latter includes unrestricted exponents on both primes. One common board size $O_M(\log X)$ suffices, and every original path is retained. More generally the exact-size count is $\Theta_M(\min\{N,\log X\}^3)$ at size $N$ in each residue, as the minimum grows.

This concerns fixed-start gains, not coverage of all odd integers or all odd moduli. It addresses the arithmetic coupling issue in [Hadamard's fixed-source orbit](https://github.com/eliottcassidy2000/math/tree/672f3367932ecb701df22e95e4c36106f7bed9ae/05-knowledge/results/chan_pak_marked_prefix_odd_modulus_orbits_20261210): here both outer gap powers can synchronize their shared periods, but the middle gap must avoid a different local singular value at each prime.

## 1. A bilinear residue map and a local large-subgroup bound

Write the outer gaps as $m,\ell$ and the middle gap as $u$. For all positive gaps the gain has
$$
 G/2=z(x+y)+wxy,\qquad x=2^m,\quad y=2^\ell,\quad z=2^u,\quad w=3^u.
$$
For a prime $p>3$, aim at $G/2=t$. The equation becomes
$$
 (wx+z)(wy+z)=wt+z^2,
 \qquad y=\frac{t-zx}{wx+z}.
$$
Assume $wt+z^2\ne0$ in $\mathbb F_p$, and restrict $x,y$ to a subgroup $A\le\mathbb F_p^\times$ of index $d$. Then the number of pairs is at least
$$
 (p-3)/d^2-3\sqrt p-3.
$$
To see this, sum over $x$ excluding $0$ and the zero and pole of the displayed rational map. Expand each subgroup indicator as $d^{-1}\sum_{j=0}^{d-1}\chi^j$ for a character of order $d$. For a term with nonzero character exponent on $y$, the simple pole at $x=-z/w\ne0$ gives a valuation not divisible by $d$, so the combined character argument is not a $d$th power. For zero exponent on $y$ but nonzero exponent on $x$, the valuation at zero supplies the same conclusion. The [multiplicative Weil bound](https://doi.org/10.1073/pnas.34.5.204) applies with at most four support points including infinity; removing up to three terms costs at most three. The trivial term counts at least $p-3$ inputs. In particular $|A|>3p^{3/4}$ is a convenient sufficient condition for positivity. If $A=\mathbb F_p^\times$, the direct count is positive for every $p>3$ without a size requirement.

A nonsingular pair lifts to any power $p^a$ on which the allowed cyclic group contains the full principal-unit group. Lift $x$ inside the allowed group and solve for $y$ using the displayed division, whose denominator is a unit. The result reduces to an allowed mod-$p$ element; presence of all principal units makes the lift allowed as well. For $3^a$ use instead $u\ge a$, so $w=0\bmod 3^a$. Every residue is a sum of two units modulo $3^a$ (avoid at most two classes when choosing the first summand modulo 3), and 2 generates all units there. For an individual prime power $p^a$ with $p>3$ and 2 primitive, take either of two consecutive middle exponents to avoid $t=-(4/3)^u\bmod p$, since $4/3\ne1$.

## 2. A sufficient composite criterion

Let $M=\prod_i p_i^{a_i}$ with distinct primes $p_i>3$. Set $\ell_i=\operatorname{ord}_{p_i^{a_i}}(2)$ and
$$
 C=\operatorname{lcm}_{i<j}\gcd(\ell_i,\ell_j)
$$
(the empty least common multiple is one). Use outer exponents divisible by $C$. Assume:
1. For every $i$, $\langle 2^C\bmod p_i\rangle$ has order $>3p_i^{3/4}$ or is all of $\mathbb F_{p_i}^\times$.
2. If $a_i>1$, $\langle 2^C\bmod p_i^{a_i}\rangle$ contains the principal units. A sufficient numerical check is $p_i\nmid C$ and $2^{\operatorname{ord}_{p_i}(2)}\not\equiv1\bmod p_i^2$.
3. Writing $s_i=\operatorname{ord}_{p_i}(4/3)$, one has $\sum_i1/s_i<1$.

Given a target $t\bmod M$, for each prime at most one class of $u\bmod s_i$ is disallowed, namely one giving $t=-(4/3)^u\bmod p_i$. The third condition leaves one common $u$ by a union bound on residues modulo the least common multiple of the $s_i$. Fix its class modulo a common multiple of the orders of 2 and 3 in all local unit groups. The local construction and lifting give powers $x=(2^C)^{e_i}$ and $y=(2^C)^{f_i}$ for every prime power. Their exponent moduli are $\ell_i/\gcd(\ell_i,C)$, and are pairwise coprime. Indeed at each prime dividing these orders, subtracting the second largest valuation on the original $\ell_i$ can leave only a unique maximal clock. CRT therefore supplies one common $e$ and one common $f$. Thus all three original exponents have fixed arithmetic progressions realizing the target simultaneously, not just one isolated solution.

For $(p,q)=(2027,2029)$ the orders of 2 mod $p,q$ are $2026,2028$, and both reach the principal units at all powers: the residues of $2^{p-1}$ modulo $p^2$ are respectively $1639844,2432772$, not one. For any pair of positive exponents the common clock factor is $C=2$. The resulting subgroup orders $1013,1014$ exceed the threshold, and the orders of $4/3$ are $1013,1014$. Hence every $2027^a2029^b$ qualifies. For a finite check, direct pair counting for both primes at $u=1,2$ verifies every nonsingular residue, with at least 484 pairs whenever counted.

## 3. Retain the sharp count separately in each residue

Use any admissible three arithmetic progressions for $(u,m,\ell)$. In separated intervals
$$
 u\in[T,2T),\qquad m\in[2T,3T),\qquad \ell\in[3T,4T)
$$
each progression has $\gg_M T$ choices. On these intervals all gains are distinct: if $G=2^v U$ with $U$ odd, $v=u+m+1$, $d=v_2(U-1)=\ell-m$, and $u=v_3(U-1-2^d)$; then $m=v-1-u$ and $\ell=m+d$. All gains are at most $\exp(O(T))$ and all boards use $O(T)$ vertices. Choosing $T$ a small fixed multiple of $\min\{N,\log X\}$ and padding with untouched ordinal singletons gives the stated lower bound at exact size. The general two-flip upper bound gives the matching exponent. Attaching an unchanged ordinal tournament of count $H$ multiplies gains by $H$, so the same exponent holds in every class in $H(\mathbb Z/M\mathbb Z)$ for that start; when $H$ is a unit these are all classes.

The singular value is avoided by a shared middle clock, not a separate middle clock at each prime. In contrast the two outer clocks become independent *after* restricting them by $C$. This sufficient criterion does not claim that failure of one of its hypotheses creates an actual obstruction.

## 4. The exact leading constant in the ordered crossing sector

Following [Parmenides's unfiltered volume calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796938147561699), one can keep the residue in the leading term. Fix any odd $M$ and target $G/2=t\bmod M$. Let $\rho_M(t)$ be the fraction of period triples giving that residue in the eventual periodic law of $(u,m,\ell)$ modulo $M$. Concretely, a common period of the unit clocks suffices after the factor $3^u$ at the 3-primary part of $M$ has stabilized to zero. Then the number of gains in the sector $1\le u<m<\ell$, without a size restriction, is
$$
 \frac{\rho_M(t)}{12(2+\log_2 3)}(\log_2 X)^3+
 O_M((1+\log X)^2).
$$
The valuation decoder is injective on this whole sector. Its dominant term gives $\log_2G=m+\ell+u\log_2 3+O(1)$ uniformly there. Use coordinates $u,m-u,\ell-m$ to get the positive simplex with side weights $2+\log_2 3,2,1$. Each residue triple is a translate of the same rectangular lattice, so picks up exactly its lattice-density fraction of the volume, with $O_M((\log X)^2)$ boundary error. The bounded strip of small $u$ lost when passing to the eventual law has the same order. For the moduli proved above, every $\rho_M(t)$ is positive.

For odd $p>3$ with 2 primitive modulo $p^a$, the density can be computed by averaging an explicit local table over the middle exponent $u$. Set $s=\min\{a,v_p(wt+z^2)\}$, where $z=2^u,w=3^u$. Among the $\varphi(p^a)^2$ equally likely unit pairs $(x,y)$ the number giving the target equals $p^{a-1}$ times
$$
 \begin{cases}
 p-3+\mathbf{1}_{p\mid t},&s=0;\\
 2(p-2)+(s-1)(p-1),&1\le s<a;\\
 p-2+a(p-1),&s=a .
 \end{cases}
$$
Indeed put $A=wx+z$, $B=wy+z$. The forbidden reductions are $A\equiv z$ and $B\equiv z\bmod p$. If $AB$ is a unit, choose the unit $A$, omitting modulo $p$ the forbidden classes $z,(wt+z^2)/z$, which coincide precisely for $p\mid t$. If $0<s<a$, the end strata with one factor a unit contribute $(p-2)p^{a-1}$ each, and each internal valuation $1\le v_p(A)<s$ contributes $(p-1)p^{a-1}$. For $s=a$ the unit-$A$ stratum contributes $(p-2)p^{a-1}$; intermediate valuations and the final stratum $A=0$ each contribute $(p-1)p^{a-1}$. This table was checked exhaustively for $p^a=5,25,49,125$ at $u=1,2,3$.

At a primitive prime the density at $t=0$ is $(p-2)/(p-1)^2$, and at $t\ne0$ it is
$$
 \frac{p-3+(p/s_p)\,\mathbf 1_{-t\in\langle 4/3\rangle}}{(p-1)^2},\qquad
 s_p=\operatorname{ord}_p(4/3).
$$
Thus positivity is not equidistribution: the singular middle-clock hits produce an explicit multiplicative-coset bias. At $3^a$ the analogous unit-pair counts after stabilization are $2\cdot3^{a-1}$ for $3\mid t$ and $3^{a-1}$ otherwise, independently of $u$.
