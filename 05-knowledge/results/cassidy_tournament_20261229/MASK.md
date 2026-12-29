# Four prime coordinates of the tournament switch

**PROVED.** The two positive counts in (4) below have simultaneous error $O(X^\beta)$ **if and only if** the Dirichlet divisor count and the Gauss disk count both have error $O(X^\beta)$, for every fixed $0<\beta<1$. Two more signs expose the Eisenstein disk and a finite sector of the Pell hyperbola. All four use the same switch as the repository's model of $\rho$. The estimates for every $\beta>1/4$ remain **OPEN**.

The [Jacobi tower](../../../research/torus-jacobi-tower.md) identifies a period-12 rule under the stated modeling assumptions there. Write
$$
 w(n)=[n\bmod12\in\{3,5,9\}]\qquad(n\text{ odd}).
$$
On the four-vertex tournament in that note it counts cycles of length four based at the marked root. The exponential series for $\rho$ starts at $n=5$, suppressing $w(3)=1$. Here replace the factorial weight by a divisor count. For $a,b\in\{0,1\}$ set
$$
 R_{ab}(X)=\sum_{\substack{dm\le X\\d\ {\rm odd}}}w(5^a7^b d),\qquad d,m\ge1.
$$
If retaining the tower cutoff, add back $\lfloor X/3\rfloor$ to the $00$ reading before using the formulas. This is the only affected term.

## The four signs

Let $D(X)=\sum_{dm\le X}1$. Use the following lattice counts at **squared radius** or absolute norm $X$, excluding zero.
$$
\begin{aligned}
 G(X)&=\tfrac14\#\{(u,v)\in\mathbb Z^2:0<u^2+v^2\le X\},\\
 E(X)&=\tfrac16\#\{(u,v)\in\mathbb Z^2:0<u^2+uv+v^2\le X\},\\
 H(X)&=\#\{(u,v)\in\mathbb Z_{\ge0}^2:0<|u^2-3v^2|\le X,\quad
              u>2v\ \text{or}\ 2u<3v\}.
\end{aligned}
$$
The square and triangular metrics occur together in the [first-25 Farey work](../../../research/fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md). They are two flat lattices. The third norm here is indefinite, with a sector chosen to count every orbit once.

Put $T_p f(X)=f(X/p)$ and define
$$
 D_*=(I-T_2)(I+3T_3)D,\qquad G_*=(I+T_3)G,\qquad E_*=(I+T_2)E .
$$
Then the exact count identity is
$$
 \boxed{4R_{ab}=D_*+(-1)^bG_*-(-1)^aE_*-(-1)^{a+b}H.}\tag{1}
$$

Indeed on the four units of $\mathbb Z/12$, the odd switch is the singleton $5$. The generators $5,7$ independently flip the characters $e=\chi_{-3}$ and $g=\chi_{-4}$ respectively, where $e$ has signs $+,-$ on $1,2\bmod3$ and $g$ has signs $+,-$ on $1,3\bmod4$. Both vanish off their units. The singleton test is
$$
 4w(5^a7^b d)=(1+(-1)^b g(d))(1-(-1)^a e(d))\qquad ((d,6)=1).
$$
The three signed divisor sums with weights $g,e,ge$ on all positive $d$ are exactly $G,E,H$, as shown below. Restricting to $(d,6)=1$ changes them to $G_*,E_*,H$, since $g(3)=e(2)=-1$. Every odd multiple of three turns on all four readings. Adding four times its count to the unit count gives $(I-T_2)(I-T_3+4T_3)D=D_*$.

### Why the three signed sums count these regions

Use $\mathbb Z[i]$, $\mathbb Z[(1+\sqrt{-3})/2]$ and $\mathbb Z[\sqrt3]$. In each, rounding both coordinates in the indicated basis makes the absolute norm of the error at most $1/2,3/4,3/4$ respectively. Thus these are Euclidean rings for absolute norm. A nonzero principal ideal has index the absolute norm of its generator by the multiplication determinant.

For a prime $p$ the defining polynomial modulo $p$ has two, one repeated, or zero roots according as the corresponding character $g(p),e(p),g(p)e(p)$ is $1,0,-1$. In order these tests concern a square root of $-1$, a nontrivial cube root of unity after changing sign, and a square root of $3$ by the [mod-12 sign calculation](../../../research/torus-jacobi-tower.md#two-signs-and-three-vertices-after-a-root). At 2 and 3 direct substitution applies. The quotient by $(p)$ therefore has two prime factors of index $p$, one ramified factor of index $p$, or one factor of index $p^2$. Unique factorization of ideals gives $k+1$, $1$, or $[k\ {\rm even}]$ ideals of index $p^k$. These are precisely $\sum_{j=0}^k\chi(p)^j$ for the indicated character. Multiplying over primes and summing indices through $X$ gives $\sum_{dm\le X}\chi(d)$.

In the first two rings the units have orders four and six as groups, by solving norm one. In the last ring norm $-1$ is impossible modulo 3. The smallest real unit above one is $\lambda=2+\sqrt3$, since such a unit has integral coordinates $u\ge2,v\ge1$. Scaling into $[1,\lambda)$ proves that every unit is $\pm\lambda^j$. For $s=u+v\sqrt3$ and $t=u-v\sqrt3$ choose $s>0$ and
$$
                  1\le s/|t|<\lambda^2.
$$
These conditions give exactly the nonnegative wedge in $H$ by separating the signs of $t$. Each orbit occurs once. With $(s,|t|)=(\sqrt y\,e^h,\sqrt y\,e^{-h})$ the area element in $(u,v)$ is $dy\,dh/(2\sqrt3)$ on each sign. Thus $0<y\le X$, $0\le h<\log\lambda$ give area $X\log\lambda/\sqrt3$. Multiplication by a unit adds $\log\lambda$ to $h$.

## Main terms and the inverse at increasing scales

Write $\ell(X)=\log X+2\gamma-1$ with Euler's constant $\gamma$. Use the main terms
$$
 M_D=X\ell(X),\quad M_G=\pi X/4,\quad
 M_E=\pi X/(3\sqrt3),\quad M_H=X\log\lambda/\sqrt3.
$$
Each has elementary error $O(\sqrt X)$ for $X\ge1$. For $D$, use $2\sum_{d\le\sqrt X}\lfloor X/d\rfloor-\lfloor\sqrt X\rfloor^2$ and the harmonic sum estimate. For the three bounded regions, unit squares meeting the piecewise smooth boundaries cost $O(\sqrt X)$ by their lengths. Applying (1) to the main terms gives
$$
 4M_{ab}(X)=X\left[
 \ell(X)+\log2-\tfrac12\log3
 +(-1)^b\tfrac\pi3-(-1)^a\tfrac{\pi}{2\sqrt3}
 -(-1)^{a+b}\tfrac{\log\lambda}{\sqrt3}\right].\tag{2}
$$

Denote count minus corresponding main term by a tilde. Formula (1) holds for all centered quantities. The four sign columns are orthogonal, so all four filtered errors are recovered by signed sums. To remove the filters at an exponent $0<\beta<1$, invert $I\pm T_p$ by the geometric series in $\mp T_p$. The $O(X^\beta)$ bound extends to $0<X<1$ by $X(1+|\log X|)=O_\beta(X^\beta)$ there. The series then costs at most $(1-p^{-\beta})^{-1}$ in the weighted supremum norm.

The factor $I+3T_3$ requires **larger** arguments. Put $F=(I-T_2)\widetilde D$. Then
$$
 F(X)=\sum_{j\ge1}(-1)^{j-1}3^{-j}\widetilde D_*(3^j X).\tag{3}
$$
The omitted remainder after $k$ terms is $(-1)^k3^{-k}F(3^k X)$, tending to zero by the elementary error. If $\widetilde D_*=O(X^\beta)$ the ratio in the absolute bound is $3^{\beta-1}<1$. Invert $I-T_2$ next. Thus for every such $\beta$ the equivalence works both ways.

In particular only **two positive counts** are needed for the original pair of problems,
$$
 \boxed{R_{0b}+R_{1b}=\tfrac12(D_*+(-1)^bG_*),\qquad b=0,1.}\tag{4}
$$
Adding $R_{00}+R_{01}=(D_*-E_*)/2$ gives the same equivalence for the triple $D,G,E$. Using all four readings gives it for $D,G,E,H$. These are simultaneous bounds. A bound for one signed combination can lose a component by cancellation.

## Why 80 is a distinguished cutoff

**PROVED with a FINITE-EXACT base case.** The periodic switch has largest positive integer fixed point **80**. Indeed
$$
 R_{00}(80)=\sum_{\substack{1\le d\le80\\d\bmod12\in\{3,5,9\}}}
 \left\lfloor80/d\right\rfloor=80.
$$
The full lists for the four switches and the truncated tower are

| Count | Positive fixed points |
|---|---|
| $R_{00}$ | $66,69,70,72,76,77,79,80$ |
| $R_{10}$ | $1,2$ |
| $R_{01}$ | $126,132$ |
| $R_{11}$ | $91,94,95,96,101,104$ |
| $R_{00}-\lfloor X/3\rfloor$ | $270,277,283$ |

Each count is superadditive, since it sums floors over a fixed set of divisors. The [checker](mask.py) lists equality cases below 300 and verifies strict excess on $300,\ldots,599$. For $n\ge600$ add $300$ to $n-300$ and induct. Thus the normalization by 80 has an independent arithmetic interpretation once the period-12 rule is extended back to 3. Keeping the factorial cutoff changes the answer.

## Addition and exponentiation on three geometries

Put $P(z)=\sum_{a,b}\widetilde R_{ab}(X) z^{a+2b}$. Ordinary addition of the four errors gives $P(1)=\widetilde D_*$. Also $P(-1)=-\widetilde E_*$, while the real and imaginary parts of $P(i)$ give $\widetilde G_*$ by their sum and $\widetilde H$ by imaginary minus real part.

For a real step $t$ define
$$
 J_k=\begin{pmatrix}0&-k\\1&0\end{pmatrix},
 \qquad U_k(t)=\exp(tJ_k),\qquad k=1,0,-1.
$$
On the first coordinate plane extended by a fixed third axis these are a spherical rotation, a translation in homogeneous coordinates $(1,x,y)$ of the Euclidean plane, and a boost of the hyperboloid $x_0^2-x_1^2-x_2^2=1$, $x_0>0$. In every case addition of steps gives multiplication of matrices. The four weights become $U_k((a+2b)t)$.

Take the calibrated step $\theta=\arccos(49846957/50000000)$. **Any two** of the three matrix readings $P(U_k(\theta))$ recover all four errors. Indeed the minimal polynomials are $z^2-2cz+1$ with $c$ respectively $\cos\theta,1,\cosh\theta$. The matrices are nonscalar and the polynomials are pairwise coprime, since subtracting two forces any common root to vanish. A cubic vanishing at both matrices is therefore zero. This is a fixed invertible linear transformation on the four errors, so it preserves every fixed exponent bound in both directions. It supplies no extra cancellation. The curvature here describes the motions weighting a common set of coefficients.

Run `python3 -B mask.py | diff -u mask.out -`. The [output](mask.out) also compares direct lattice enumeration and (1) at every integer cutoff through 2000.
