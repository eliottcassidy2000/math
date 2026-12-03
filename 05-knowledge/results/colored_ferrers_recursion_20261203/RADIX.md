# Which cut gives the golden ratio, and which color choices give an exponential?

Use $F_0=0,F_1=1$ and $\varphi=(1+\sqrt5)/2$. The canonical stripe $W$ is obtained from the Fibonacci word $U\mapsto UV,V\mapsto U$ by spelling $U=CA,V=B$. Results about this continuation use that rule in addition to the supplied finite prefix. The calculations below on subsets mark positions in the stripe. They do not identify a position with a Fibonacci denomination or enumerate all proper Fibonacci decompositions. [Stripe convention and color frequencies](../ferrers_zeckendorf_stripe_lanes_20261203/README.md)

## A color-only cancellation with a Boolean set of survivors

**PROVED.** Cut a finite portion of the canonical word at letters $B$ so it consists of whole runs of $CA$ or $CACA$ separated by $B$. For each subset of sites with no adjacent selections, multiply the activities of its selected letters, then sum. Give $B$ activity zero, $C$ activity $-1$, and each $A$ its own indeterminate $x_a$. If $D$ is the set of the first $A$ of each run and $E$ the set of second $A$s of double runs, the result is
$$
             \prod_{a\in D} x_a\ \prod_{a\in E}(1+x_a).
$$
The macro word has neither $VV$ nor $UUU$. A pair $VV$ cannot occur in a substitution image, and three successive $U$s require two adjacent singleton images of $V$. This proves the run classification.

After discarding the zero-weight subsets, fix the selections among the $A$s. No two $C$s are adjacent. If a $C$ has no chosen neighbor, toggling the first such $C$ pairs two terms with opposite signs and with identical $A$ weights. For each remaining selection, every $C$ has a chosen neighbor, so no $C$ may occur. The first $C$ of a run forces the first $A$. This already covers the second $C$ in a double run, leaving the second $A$ optional. These local choices give exactly the displayed product. Site labels can be retained through cancellation; deleting them preserves only the number of optional sites chosen.

For example $CAB CACA$ has two mandatory and one optional $A$. With a common activity $x$ the polynomial is $x^2(1+x)$. For $m$ runs and $h$ double runs it is $x^m(1+x)^h$. Inclusion–exclusion over absent optional labels leaves the one selection using all of them. The survivors have $2^h$ subsets, although the absolute alternating sum counts a different signed object before cancellation. The polynomial loses the order of the runs once all $A$ weights agree.

The normalized factor $(1+x)^h$ has $j$th derivative $(h)_{\underline j}$ at zero. These are the falling factorials underlying the forward-difference calculus. Giving each optional site activity $x=\lambda/h$ gives $e^\lambda$ in the limit, since $(h)_{\underline j}/h^j\to1$ for fixed $j$. Both growth laws describe the same optional sites with different weights. With $\alpha=\varphi^{-2}$, the stripe densities are $f_A=f_C=\alpha$, $f_B=1-2\alpha$. A whole-run interval of length $N$ therefore has $h/N\to f_A-f_B=3\alpha-1>0$, since its number of runs differs from its number of $B$s by one. The zero activity assigned to $B$ is an algebraic evaluation at the time of measurement. The fixed colorless zero in the underlying Fibonacci seed remains a separate object.

## What adjacency contributes before cancellation

**PROVED.** On the first $n-1$ colored sites compare $P_n$, the generating function for all subsets, with $Z_n$, the generating function for subsets containing no adjacent sites. At unit activities they have respective sizes $2^{n-1}$ and $F_{n+1}$, the second by conditioning on the last site. Give a site of color $i$ activity $\lambda_i/n$ with $\lambda_i\ge0$ fixed. Both functions then tend to
$$
 \exp\bigl(\alpha(\lambda_A+\lambda_C)+(1-2\alpha)\lambda_B\bigr).
$$
The first difference still reads off stripe geometry:
$$
 n\log(P_n/Z_n)\ \longrightarrow (4\alpha-1)\lambda_A\lambda_C+(1-2\alpha)(\lambda_A\lambda_B+\lambda_B\lambda_C).
$$

Indeed for activities $a_i=\lambda_{W_i}/n$ the free polynomial is $\prod_i(1+a_i)$. For the constrained polynomial let $q_i$ be the ratio of its prefix length $i$ value to the prefix length $i-1$ value. The last-site recursion gives $q_i=1+a_i/q_{i-1}$ with $q_0=1$. Put $a_0=0$. Uniform Taylor expansion at small activities gives
$$
 \log q_i=a_i-\tfrac12a_i^2-a_i a_{i-1}+O(n^{-3}).
$$
Subtracting and summing yields $\log(P_n/Z_n)=\sum_i a_i a_{i-1}+O(n^{-2})$. Every $C$ is followed by $A$, and every $B$ occurs between $A$ and $C$. The directed pair frequencies are $f_{CA}=\alpha$, $f_{AB}=f_{BC}=1-2\alpha$, and $f_{AC}=3\alpha-1$. Substitution proves the limit. Reversing a word preserves both subset polynomials after reflecting positions. Thus symmetric marking measures the total $AC$ and $CA$ frequency but a directed edge statistic is needed to tell those frequencies apart. The finite coefficient of $t^2$ in $P_n(t)-Z_n(t)$ at activities $t\lambda_{W_i}$ is precisely the sum of the forbidden adjacent-pair weights.

## Gold along a Fibonacci diagonal in the simplex array

**PROVED.** A strip of $n$ cells tiled by $d$ unit tiles and $j$ double tiles has $d+2j=n$. Its multiplicity is $S(d,j)=\binom{d+j}{j}$, the same simplex number as the number of weak compositions of $j$ into $d+1$ parts. The ordered tile gaps before, between and after the $d$ singles give that composition. Summing this diagonal counts $F_{n+1}$ strips. Compare adjacent chambers of the array. Their two exact multipliers are
$$
 \frac{S(d,j)}{S(d,j-1)}=1+\frac dj,qquad
 \frac{S(d,j)}{S(d-1,j)}=1+\frac jd .
$$
On a layer of maximal multiplicity at a large prescribed $n$, the first tends to $\varphi^2$ and the second to $\varphi$. Adding a double tile consumes two width units, while adding a single consumes one. On an arbitrarily chosen ray $d=F_k,j=F_{k+1}$ the first multiplier instead equals $F_{k+2}/F_{k+1}\to\varphi$. Neither limit occurs along the integral mixed-radix steps $j\mid d$, where $1+d/j$ is an integer. The repo's lower budget uses chains of precisely these integral steps. [Mixed-radix theorem](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Hoggatt and Lind on maxima along Fibonacci diagonals](https://www.fq.math.ca/Scanned/5-2/hoggatt.pdf)

One can identify exactly when two row multiplicities tie for the maximum. Write $b_n(j)=\binom{n-j}{j}$. Over adjacent legal positions the sign of $b_n(j+1)-b_n(j)$ equals the sign of
$$
 Q_n(j)=5j^2-(5n-3)j+n^2-2n
$$
by taking the ratio of factorials. For $n\ge2$ the larger root exceeds $n/2$ and the smaller root is
$$
 t_n=\frac{5n-3-\sqrt{5(n+1)^2+4}}{10}.
$$
For a nonintegral $t_n$ the unique maximum is at $\lceil t_n\rceil$. For an integral $t_n$ the two maxima occur at $t_n,t_n+1$. Thus any modal sequence has $j/n\to(5-\sqrt5)/10$, giving $d/j\to\varphi$.

**Exact tie criterion.** The exceptional widths are $n=F_{4s}-1$ for $s\ge1$, beginning $2,20,143,986,6764$. To see this, set $y=n+1$ and $z^2-5y^2=4$. The positive solutions have $(z,y)=(L_{2r},F_{2r})$, where $L_i$ is the Lucas sequence. Indeed $z,y$ have equal parity. The reduction $(z,y)\mapsto((3z-5y)/2,(3y-z)/2)$ preserves the norm and strictly decreases positive $y$ until it reaches $(2,0)$. The inverse step multiplies $(z+y\sqrt5)/2$ by $\varphi^2$ and gives all the stated pairs. The integer $5F_{2r}-8-L_{2r}$ is even. It is divisible by five precisely when $L_{2r}\equiv2\pmod5$. The even-index Lucas recurrence with characteristic polynomial $X^2-3X+1$ yields $L_{2r}\equiv2(-1)^r\pmod5$. Consequently $t_n$ is integral exactly when $r$ is even. The width-one and empty strips each have a unique layer.

This gives a common counting geometry for two operations in the simplex array. Integral adjacent multipliers permit actual exchanges of that many equal rows for one larger row. The Fibonacci diagonal counts all ordered tilings of a fixed width and selects its most numerous layer. Its modal multiplier measures multiplicity, so it supplies no additive-budget upper bound.

**FINITE-EXACT checks.** Run `python3 -B radix_check.py` in this directory. It checks the signed cancellation with independently marked sites, the adjacent-pair coefficient, both free and constrained totals, and the Fibonacci tie criterion against the actual binomial maxima.
