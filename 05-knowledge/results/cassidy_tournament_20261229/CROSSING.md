# Two last crossings and 25 points in one sector

**PROVED with a finite exact base case.** For a positive integer $n$ use the periodic extension of the [tournament switch](MASK.md) and the diagonal plane of the [integer ball](SPHERE.md).
$$
 R(n)=\sum_{\substack{d\le n\\d\bmod 12\in\{3,5,9\}}}\lfloor n/d\rfloor,\qquad
 S(n)=\#\{(x,y,z)\in\mathbb Z^3: x+y+z=0,\;0<x^2+y^2+z^2\le n\}.
$$
The divisor $3$ is included. The origin is excluded. Let
$$
 a=\max\{n\ge1:R(n)\le n\},\qquad b=\max\{n\ge1:R(n)\le S(n)\}.
$$
Then
$$
 \boxed{a=80,\quad S(a)/6=25,\quad b=a\,S(a)/6=2000.}
$$
Both last inequalities are equalities. In particular $R(80)=80$ and $R(2000)=S(2000)=3642$. The two complete equality lists are

| Equation | Positive integer solutions |
|---|---|
| $R(n)=n$ | $66,69,70,72,76,77,79,80$ |
| $R(n)=S(n)$ | $1,1929,1965,1966,1978,1979,2000$ |

The geometric factor is an orbit count. Writing $z=-x-y$ gives $S(n)=6E(n/2)$ in the notation of [the four signs](MASK.md). The order-six rotation $(x,y)\mapsto(-y,x+y)$ acts freely off the origin. A half-open sixty-degree sector takes one point from each orbit. At $n=80$ take $x>0,y\ge0$ and $x^2+xy+y^2\le40$. For $x=1,\ldots,6$ the counts are respectively $6,6,5,4,3,1$, totaling 25. Equivalently these 25 representatives times the 80 counted divisor pairs make a Cartesian product of size 2000. This cardinality calculation supplies no identification of individual products with points of the much larger diagonal disk at 2000.

## Proof that the crossings are final

Use $N=5000$ and the 1250 active divisors $d\le N$. For every $n\ge N$,
$$
 \frac{R(n)}n\ge \sum_{\substack{d\le N\\d\bmod12\in\{3,5,9\}}}\frac1d-\frac{1250}{N}
              > \frac{19}{10}.
$$
The last comparison uses an exact rational sum. To bound $S(n)$, realize the triangular lattice with basis of unit lengths at a sixty-degree angle. Each centered fundamental parallelogram has area $\sqrt3/2$ and radius at most one. The cells centered at the counted lattice points fit inside radius $\sqrt{n/2}+1$. Thus
$$
 \frac{S(n)}n\le\frac{2\pi}{\sqrt3}
               \left(\frac1{\sqrt2}+\frac1{\sqrt n}\right)^2
 \le \frac{2\pi}{\sqrt3}\frac{51^2}{5000}
 <\frac{19}{10}.
$$
The [finite computation](crossing.py) increments the multiples of each active divisor and independently enumerates nonzero pairs with $2(x^2+xy+y^2)\le N$, then takes prefix sums. The coordinate bound is $\lfloor\sqrt{2N/3}\rfloor$ by completing the square. It checks every positive integer through $N$ and the rational tail comparisons using $\pi<22/7$ and $\sqrt3>173/100$. This proves both assertions. Run `python3 -B crossing.py | diff -u crossing.out -` for the [output](crossing.out).

## What is preserved when the coordinates change?

The period-12 rule selects $d$ in this divisor count. In the [original Jacobi model](../../../research/torus-jacobi-tower.md) the factorial weight omits $d=3$. Keeping that omission here would subtract $\lfloor n/3\rfloor$. The last equality with the line then occurs at 283, but the last weak inequality is at **284**. The truncated count there is 283 and jumps to 287 at 285. The distinction is checked through 5000 and the tail bound for $R(n)/n$ still exceeds one after subtracting $1/3$. Restoring the term for the divisor count is explicit. The rotation in [the angle calculation](ANGLE.md) uses the original series with its cutoff. Its first 25 accepted multiples of 80 end at exactly the same $b$. Both comparisons can be established separately. Neither comparison determines the rotation law.

One further equality concerns the [four-branch Moore exterior](../moore57_four_20261227/README.md). The full [ball at 80](sphere.out) has $2969$ points, hence $2968=53\cdot56$ away from zero. A partition of these points into 53 **individually** rotation-invariant branches of size 56 is impossible even for the cyclic coordinate shift $(x,y,z)\mapsto(y,z,x)$. Its only fixed points have $x=y=z=\pm1,\ldots,\pm5$, ten in total. Every invariant branch requires at least two of them since $56\equiv2\bmod3$. If the shift instead permutes the branches, their number of fixed branches is at most five and congruent to $53\bmod3$, hence two or five. This obstruction concerns a proposed symmetry of the ball. A Moore graph would impose no such symmetry just from the number of rows.
