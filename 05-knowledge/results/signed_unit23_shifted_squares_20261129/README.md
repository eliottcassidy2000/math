# Three unit contacts at 23: exact lifting and shifted-square coverage

**PROVED:** the unique consecutive signed-unit window, its singular
lift, a shifted-square product theorem, a prime-power tournament
selector, the three-speed margin, and a quadratic-order construction.
**FINITE-EXACT:** the residue table and discrete runner grids.
These are not solutions of Chan–Pak, Collatz, or general lonely runner.

Inheritance: [the genus-five rank and knot comparison](../catalan_torus_knot_fixed_field_20261129/RANK-AND-PLANE-KNOTS.md)
found 36 points versus 3 at 23, with extra base coordinates
15, 16, 17. The [reflection-matching theorem THM-4510](../../../session211/square-sum-port-bridge/sources/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md)
found this triple as the first square-sum window supported by
9, 16, 25. The [H=23 chain construction](../chanpak_h23_golay_chains_20261124/UNEQUAL-CHAINS.md)
and the [Cullen–Woodall clock](../cullen_woodall_signed_collatz_clocks_20261127/README.md)
supply actual physical and arithmetic inverse maps, not just number matches.
The common theme is that a lifted orbit and a lifted **target value**
are different objects.

## 1. The only three consecutive signed units of this cubic are at 23

Write $f(u)=u^2(1-u)$. In a field of characteristic $p>3$, suppose
$f(u-1),f(u),f(u+1)$ are all in $\{1,-1\}$. Then $p=23$,
$u=16$, and the ordered signs are $(1,1,-1)$. This holds over
extensions too, not just over prime fields.

**Proof.** For adjacent positions $x,x+1$, the difference is
$-x(3x+1)$.
* Equal signs force $x=-1/3$ and $f(x)=4/27$. Thus $(1,1)$
  is possible only at 23 and $(-1,-1)$ only at 31, in each case
  at one starting position.
* A transition $1\to-1$ forces $(3x-2)(x+1)=0$.
  The $-1$ root has $f(-1)=2$, so $x=2/3$ and again $p=23$.
* With a transition $-1\to1$, the equation is $3x^2+x=-2$.
  Substituting into the cubic gives $f(x)=(2x-8)/9$.
  Thus $f(x)=-1$ forces $x=-1/2$, incompatible with the quadratic
  when $p>3$.

Only the two 23-transitions can concatenate: $-1/3+1=2/3$.
Their residues are exactly $15,16,17$. The critical value
at $r=2/3$ is $4/27$ and
$$
f(r+h)=4/27-h^2-h^3.
$$
At 23 the $+1$ fiber consists of the double root $r$ and the
simple root $r-1$; the $-1$ fiber gives $r+1$ with its other
factor $(h+1)^2+1$, which has no roots since $-1$ is nonsquare.
So there are no other signed-unit base sites over $\mathbb F_{23}$.
As $23-1=2\cdot11$, the nonzero eleventh powers are precisely
$\pm1$; each has 11 preimages, giving $36=3+3\cdot11$ points
on the smooth degree-11 Kummer curve, including its three
ramified boundary points. For the companion $u(1-u)$ the two
unit targets have discriminants $-3,5$, both nonsquares at 23;
only the three boundary points survive. The count contrast
comes from **which unit contacts occur**, not genus or degree.

**The middle point does not lift as a literal unit contact.**
For $u\equiv r\bmod23$ the displayed expansion makes
$f(u)-1=-23/27\bmod23^2$. No lift in this class satisfies
$f(u)=1\bmod529$. In contrast the simple unit contacts lift
uniquely at every precision (first lifts $38$ and $362\bmod529$).
But the middle class still lifts on the *Kummer curve*:
every lift of its base coordinate in $\mathbb Z/23^k$ has
11 choices of $w$, obtained by Hensel on $w^{11}=f(u)$
since $11w^{10}$ is a unit. The radicand is allowed to move.
In critical coordinates $H=h\sqrt{1+h}$ for $h\in23\mathbb Z_{23}$,
the equation becomes $f=4/27-H^2$; the square root reducing
to 1 exists uniquely and the coordinate has derivative 1.
Thus the local necessary and sufficient condition for a
specified value is a square in $(23\mathbb Z_{23})^2$, meaning
a square of an element of $23\mathbb Z_{23}$.
There is also an exact mod-31 critical contact for value $-1$,
but no third adjacent site.

Three equal-sized free packets do **not** give an order-three
geometric symmetry. In characteristic different from 11 the
three branch exponents of this marked cover are $(2,1,8)$
mod 11. An automorphism normalizing the deck group descends to
a permutation of the branch points and acts on their exponents
by a common nonzero multiplier. A multiplier stabilizing this
three-element set has order dividing 3 (its action on nonzero
residues is free), and also dividing 10. It must be trivial;
the distinct exponents then fix all three base points, so
the automorphism is a deck transformation. Thus the normalizer
is precisely the order-11 deck group. For the companion, the
two equal exponents allow their swap, realized by $u\mapsto1-u$.
This is the geometric version of retaining marks while dividing
an incidence count into packets.

## 2. The Collatz clock moves sheets, not the three base sites

At 23, $2$ has order 11 and $9/4\equiv8=2^3$. Thus both
doubling and the centered two-odd-step Collatz multiplier
run through the entire deck group on each finite-field fiber.
The [local clock framework](../guarded_moore_pollock_collatz_cullen_machines_20261127/README.md)
measures persistence by valuation:
$$
v_{23}(2^{11}-1)=1,\qquad
v_{23}(9^{11}-4^{11})=2 .
$$
So the two-step multiplier is already an exact generator of the
order-11 deck subgroup modulo $23^2$, while doubling is not.
Neither remains a deck transformation at every precision.
The unique $23$-adic root of unity reducing to 8 corrects the
Collatz multiplier, agreeing with it exactly through two digits.
This does not turn the map into a positive-integer Collatz cycle.

The same result has a safe-prime form. For primes $p=2\ell+1$
with $\ell$ prime greater than three, $(3/2)^2$ reduces to a
nonidentity square, hence generates the order-$\ell$ subgroup.
Its persistence as a deck multiplier for an $\ell$th-root
cover is exactly $v_p(3^{p-1}-2^{p-1})$ digits. The ordinary
doubling clock works on the same deck subgroup when $2$ is
a square and nonidentity there, and its own valuation can
differ. No claim is made that 23 is the only safe prime where
the first valuation is at least two.

The old $(23,25)$ Woodall–Cullen fork supplies another literal
case: $W_3=3\cdot2^3-1=23=3^3-2^2$. The equality follows
from $3^2=2^3+1$ and $2^2-1=3$. This explains that equality;
it does not identify integer signed Collatz trajectories with
the three geometric unit contacts. On the [common Pollock torus](../cullen_woodall_pollock_orbit_exact_20261129/README.md),
the very same nonsquare $-3$ at 23 is what gives a Woodall norm-one
group of order $24$; it also excludes one of the two signed-unit
fibers of the quadratic companion above.

## 3. A theorem for the two growing chains, not just a census at 23

Let $p\equiv11\bmod12$ be prime, $\ell=(p-1)/2$, and let
$Q$ be its nonzero squares. Then
$$
(1+Q)(3+Q)=\mathbb F_p^\times .
$$
Both factors are nonzero because $-1,-3$ are nonsquares
and 3 is square. To prove coverage, suppose $v\ne0$ is missing.
Then $1+Q$ and $v/(3+Q)$ would be disjoint sets of size
$\ell$, partitioning the units. The first two power sums of
$1+Q$ are both $\ell$ since $\ell>3$. From
$\prod_{q\in Q}(z+q)=z^\ell+1$, logarithmic differentiation
at $z=3$ gives
$$
\sum_{q\in Q}(3+q)^{-1}=\ell/6,\qquad
\sum_{q\in Q}(3+q)^{-2}=\ell(2-\ell)/36.
$$
The sum of all units is zero, so the first moment forces
$v=-6$. The second moment would then be $\ell(3-\ell)$,
nonzero mod $p$, a contradiction. This is a small case where
two moments decide a **set-level** inverse, not just a histogram.

For the inherited physical tournament with clone lengths
$a,b\ge1$, $4H+7=(2^{a+2}+1)(2^{b+2}+3)$.
At 23, $2$ generates $Q$, so the exact image modulo 23
misses only $H=4$, the residue where $4H+7=0$.
Now hold the first length $a$ fixed and choose the phase
$b\bmod11$ to produce a given permitted residue. Replacing
$b$ by $b+11t$ multiplies its exponential contribution by
$(2^{11})^t$. As $v_{23}(2^{11}-1)=1$, this generator runs
through all principal units at every finite precision. The
coefficient $2^{a+2}+1$ is a unit; consequently every lift
of that residue mod $23^k$ is attained by a unique $t\bmod
23^{k-1}$, for that marked pair of starting phases.
Take a nonnegative representative to make the length positive.
So the local spectrum at **every** $23^k$ is exactly the
complement of the cylinder $H=4\bmod23$.
This extends to the above primes when $4$ generates $Q$ and
$v_p(4^\ell-1)=1$, using both clone lengths even.

This is a genuine inverse for a residue on one tournament family;
it is not an absolute inverse and does not forbid $H=4\bmod23$
in other tournament families. In particular the 23-adic
inverse works because its coefficient is a unit, exactly what
fails at the middle signed-unit contact in section 1. The
[physical 23–25 and 11–13 edge tower](../three_chains_and_group_arc_orbits_20261129/README.md)
keeps a different datum, a common physical arc under deletion.

## 4. Two further places where the number three is structural

**The three square-sum coordinates as runner speeds.** For
consecutive positive speeds $(m-1,m,m+1)$ with $m\ge2$, their
exact common-time margin is $(m-1)/(2m)$. At $t=1/(2m)$ the
outer speeds are the two active contacts. To beat the margin,
their three phases must all lie in the middle arc of width
$1/m$. Restrict $0\le t\le1/2$ by reflection. Phase differences
of successive speeds must be $t$ without wrap (a wrap costs
at least $1/2$, outside the strictly smaller feasible interval).
The three sites then span $2t<1/m$, forcing the first speed
below the proposed margin. At $m=16$ the time $1/32$ is exact;
the finite grids of orders 23 and 36 yield $7/23$ and $5/12$
instead. Thus the three base coordinates do yield a new
runner theorem, but 23 is not their optimizing time denominator.
The [previous Catalan runner example](../catalan_carmichael_torus11_runner_20261129/README.md)
had a different pair of active contacts, with denominator 11.

**A split prime of exact order three, with an all-orders extension.**
For any $r\ge3$ take the quadratic order of discriminant
$D=9-2^{r+2}$, not assumed fundamental, and write
$\omega=(1+\sqrt D)/2$. Since $D\equiv1\bmod8$, the prime 2
splits into two invertible primes of norm two. The norm of
$1+\omega$ is $2^r$, and it vanishes at exactly one prime
over 2 (the one with $\omega\equiv1$), so its ideal is that
prime's $r$th power. No smaller positive power is principal.
Indeed $N(x+y\omega)=(x+y/2)^2+(2^r-9/4)y^2$, and $y\ne0$
forces a norm greater than $2^{r-1}$. With $y=0$, an even
integer generator lies over both primes at 2, not just one.
Thus the chosen class has exact order $r$ in the order's
class group. At $r=3$, $D=-23$, and the reduced forms
$(1,1,6),(2,1,3),(2,-1,3)$ show there are exactly three
classes. This is a norm-power mechanism, not a claim that
the three classes identify the three curve fibers.

## 5. What should and should not be unified

| Earlier result | What survives | What must still be checked |
|---|---|---|
| [Three-square path in 15, 16, 17](../../../session211/square-sum-port-bridge/sources/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md) | three adjacent absolute labels | the reflected edge itinerary, not the cubic signs |
| [36-point character probe and 36 divisor incidences](../divisor36_collatz_cubic_lift_20261129/README.md) | finite phase actions and orbit counts | fixed-incidence and collision data; 36 alone does not recover the two nines |
| [Three known negative Collatz cycles](../divisor36_collatz_cubic_lift_20261129/README.md) | three different itineraries, separable with an extra phase | no assertion that the list is complete or that a phase selects an integer |
| [Moore pentagon packings](../moore_pentagon_residual_spectrum_20261128/README.md) | common-partner totals are constrained by placements | a marginal count cannot identify the actual route placements |
| [Marked two-chain tournament](../chanpak_h23_golay_chains_20261124/UNEQUAL-CHAINS.md) | two independent finite-field inputs, one locally sufficient lift direction | exact height still has a dyadic shell constraint |

The reusable rule is: **keep the signed target, its first derivative
or active contact, and the actual relation between phases**. An
orbit count can be correct at every level even where one literal
target stops lifting. Inspecting the lost contact produces an exact
failure at 529, an exact selector on a tournament family, and a
separate optimal-time theorem, rather than one numerical analogy.

Run python3 replay.py for the cubic lifts, shifted-square images
at sample primes, the 23-adic chain controls, the runner grids,
and the reduced forms.
