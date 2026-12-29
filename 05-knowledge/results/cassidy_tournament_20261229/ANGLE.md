# Cassidy's constant and the last of 25 returns

**Definition and scope.** The supplied turn length was given numerically. Here is a proposed unit convention, with a proof of transcendence. The name is local to this construction. Nothing about a finite decimal specifies a unique angle law.

Take the [period-12 rooted tournament switch](../../../research/torus-jacobi-tower.md) as the model. Its identification from a decimal is conditional on the class of rules. The following series itself is an exact definition.
$$
 \rho=4e^{-\pi}\sum_{\substack{n\ge5\\n\bmod12\in\{3,5,9\}}}
                \frac{\pi^{n-2}}{(n-2)!},\qquad
 \delta=1-\rho=0.003060860449985331628155\ldots .
$$
Use its nearest eight-place decimal $r=49846957/50000000$. In a unit circle a rotation of angle $\theta=\arccos r$ loses $1-r$ in horizontal projection. Assign this rotation $r$ tournament units. Equivalently an arc of radian length $s$ has value $s r/\theta$. This gives the full-turn function and **Cassidy's constant**
$$
 T(x)=\frac{2\pi x}{\arccos x},\qquad
 \boxed{\ C=\frac{T(r)}{80}=\frac{\pi r}{40\arccos r}
      =1.000485868891794355639392936362\ldots\ } .
$$
The three measures of a full turn are $2\pi$ radians, $360$ degrees and $80C$ tournament units. The integer 80 is also the [last fixed point of the periodic divisor count](MASK.md#why-80-is-a-distinguished-cutoff) with the initial 3 restored. Its status as a fixed point depends on that choice.

| Argument | Tournament units per turn | Nearest five-place decimal |
|---|---|---|
| $r$ | $80.03886951134354845115\ldots$ | $80.03887$ |
| $\rho$ | $80.03886358884690893095\ldots$ | $80.03886$ |

The displayed $80.03887$ is matched by rounding, not as a literal digit prefix. The distinction between the two inputs also affects the transcendence argument.

## Transcendence, addition and exponentiation

**PROVED.** Put $\zeta=e^{i\theta}=r+i\sqrt{1-r^2}$. If $\theta/\pi$ were rational, $\zeta$ would be a root of unity. Then $2r=\zeta+\zeta^{-1}$ would be a rational algebraic integer, hence an integer. It is strictly between 1 and 2. If $\theta/\pi$ were algebraic irrational, the [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html) would make the value $(-1)^{\theta/\pi}=\zeta$ obtained using $\log(-1)=i\pi$ transcendental. This contradicts its quadratic expression. Thus $\theta/\pi$ and its nonzero rational multiple after inversion, $C$, are transcendental. In particular $C-1$ and $C^{25}$ are transcendental too.

Write $T=80C$ and $W(s)=\exp(2\pi i s/T)$. The additive and multiplicative laws agree exactly,
$$
 W(s+t)=W(s)W(t),\qquad W(r)=\zeta,\qquad W(1)^{49846957}=\zeta^{50000000}.
$$
Thus an integer step is algebraic and of infinite order. An equivalent additive description uses the small correction $d=T-80=80(C-1)$. For integral $j$,
$$
 W(80j)=W(-jd)=W(80)^j,\qquad
 D(80j):=1-\Re W(80j)=2\sin^2(\pi jd/T).
$$
Here $D$ denotes a projection deficit, distinct from a divisor count.

## The boundary at 2000

**PROVED with rational interval bounds.** For either $x=r$ or $x=\rho$, let $T=T(x)$, $d=T-80$ and measure $D$ with this turn. Then
$$
             25d < \rho < r < 26d,\qquad 26d<T/2.
$$
Since cosine decreases from $0$ to $\pi$ in its argument, $D(80j)\le 1-x$ precisely when $jd\le x$ for $0\le jd\le T/2$. The definition of $T(x)$ gives $2\pi x/T(x)=\arccos x$. In fact even with the **same** threshold $\delta=1-\rho$ for both turns the first failure is $j=26$.

| Turn | $D(80)$ | $D(2000)$ | $D(2080)$ |
|---|---:|---:|---:|
| $T(r)$ | $0.00000465528$ | $0.00290814$ | $0.00314532$ |
| $T(\rho)$ | $0.00000465386$ | $0.00290726$ | $0.00314436$ |

Thus $2000=2^4 5^3$ is the **last consecutive accepted multiple** of $80=2^4 5$ starting at zero. Later returns are possible. The criterion holds on an open interval of tolerances, so these finite observations cannot determine $\delta$ uniquely.

For both inputs the continued fraction of $T$ starts $[80;25,1,2,\ldots]$. The convergents of $1/T$ start
$$
             0/1,\quad 1/80,\quad 25/2001,\quad 26/2081 .
$$
The first batch of 25 steps gives $2000$. Adding the previous denominator gives $2001$. On the calibrated circle, continued fractions continue indefinitely. For each convergent $p_j/q_j$ of $1/T(r)$, define
$$
 \eta_j=1-\Re W(q_j),\qquad
 0<\eta_j<2\pi^2/q_{j+1}^2.
$$
Indeed the two neighboring fractions bracket $1/T$ and differ by $1/(q_j q_{j+1})$ by the determinant recurrence. Now use $1-\cos u\le u^2/2$. The $\eta_j$ are positive algebraic numbers tending to zero. A bound at every $\eta_j$, even with unrelated constants, implies every positive exponent loss. A single $\delta$ cannot perform this step.

## Arithmetic of the projection

**PROVED.** Put $a=49846957$, $b=50000000$. The marked primes enter via
$$
 b=2^7 5^8,\qquad b+a=3\cdot7^3\cdot19\cdot5107,\qquad b-a=11\cdot13913.
$$
For $c_n=\cos(n\theta)$ and every positive integer $n$, the reduced denominator is $2^{6n+1}5^{8n}$. The following valuations hold.
$$
\begin{aligned}
 v_3(1-(-1)^n c_n)&=1+2v_3(n)+2[3\mid n],\\
 v_7(1-(-1)^n c_n)&=3+2v_7(n),\\
 v_{11}(1-c_n)&=1+2v_{11}(n).
\end{aligned}
$$
Indeed $2c_n$ is a monic integer polynomial of degree $n$ in $2r$ by the recurrence $2c_{n+1}=(2r)(2c_n)-2c_{n-1}$. Its numerator over $(b/2)^n$ is a unit at 2 and 5.

For the valuations write $T_m$ for the Chebyshev polynomial, and start at $x=-r$ for 3 and 7, $x=r$ for 11. Composition multiplies indices. As $T_m'(1)=m^2$, a multiplier prime to $p$ preserves $v_p(1-x)>0$. For $p=7,11$ the linear term in $1-T_p(1-u)$ is $p^2u$ and the quadratic coefficient is $-p^2(p^2-1)/6$, obtained by expanding $\cos(p t)$ at zero. Since $T_p(X)\equiv X^p\bmod p$ by substituting $2X=z+z^{-1}$, all terms of degrees 3 through $p-1$ have coefficients divisible by $p$. Thus the valuation rises by exactly two. At 3 use
$$
 1-T_3(x)=(1-x)(2x+1)^2.
$$
For $x=-r$, $v_3(1-2r)=2$, so the first increase is four. Thereafter $v_3(1-x)>1$ forces $v_3(2x+1)=1$. These are laws for the $r$-unit step, which differs from the one-unit step used at 2000.

## The unrounded alternative

**CONDITIONAL on the complex Schanuel statement** for tuples of lengths four and five. This section uses the statement only as a hypothesis. The [December 11, 2026 manuscript](https://github.com/openai/math/tree/main/preprints/Schanuels-conjecture-December-11-2026) is not assessed here. The proof above for $C$ uses no such hypothesis.

Under that hypothesis $\rho$ and $T(\rho)/80$ are algebraically independent. Apply the statement to the rationally independent tuple $\pi,i\pi,\sqrt3\pi,i\sqrt3\pi$. It makes $\pi,U=e^\pi,V=e^{\sqrt3\pi},Z=e^{i\sqrt3\pi}$ algebraically independent, since $e^{i\pi}=-1$. By the [root-of-unity sum](../../../research/torus-jacobi-tower.md#the-exact-expression), $\rho$ is affine in $\pi$ with nonzero slope $-4/U$ over the algebraic closure $K$ of $\mathbb Q(U,V,Z)$ in $\mathbb C$. Thus $\rho$ is transcendental over $K$.

Put $t=\arccos\rho$. If $it$ lay in the rational span of the four arguments, then $t/\pi\in\mathbb Q+\sqrt3\mathbb Q$, so $e^{it}$ and $\cos t$ would belong to $K$. This contradicts $\cos t=\rho$. Adjoin $it$ as the fifth argument. Its exponential is algebraic over $K(\pi)$, hence the required fifth transcendence degree forces $t$ transcendental over $K(\pi)$. So $\pi\rho/(40t)$ is transcendental over that field as well, as claimed.

**Reproduction.** Run `python3 -B angle.py | diff -u angle.out -` in this directory. [The checker](angle.py) brackets $\pi$ by alternating arctangent sums and uses the next term times a geometric bound after exponent 90 for both positive series. It uses $2\arctan\sqrt{(1-x)/(1+x)}$ for the inverse cosine, integer square roots and outward rounding. [The intervals](angle.out) certify the comparison including the crossed tolerances. The denominator and valuation probes cover $1\le n\le2000$.
