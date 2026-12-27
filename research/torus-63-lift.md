# The modulus 63 on an actual Fano child

**PROVED with FINITE-EXACT seeds.** A shift by six binary places lifts
every residue simultaneously at three and seven after a bounded
preparation. All ten choices per normalized ternary digit survive.
Nevertheless no two canonical child counts with a common last block
and equal block depth can be in ratio seven, even with independent
binary widths and word choices. The obstruction concerns this
restricted family.

## Exactly what the shears measure

Use [the binary preparation](torus-free-binary-starts.md), with
$P(0)=0$, $P(2q+i)=P(q)+i(q+[q\text{ odd}])$ for $i=0,1$.
Write $Z=P(x)+[x\text{ odd}]$. Then $2y=x+Z$, $0\le Z\le x$,
by induction using evenness of $P$. This is the shared parity of
the [half-grid](half-natural-pythagorean-wedge-dyadic-exchange-gluing.md).
In particular $(x+Z)/2,(x-Z)/2$ are nonnegative integers, and Euclid parameters
$x,Z$ give three even entries $(x^2-Z^2,2xZ,x^2+Z^2)$ when both
are odd. The boundary $Z=x$ is degenerate. Consecutive counts $H,H+2$ have midpoint
$H+1$ and half-gap one, so their half-grid has another literal
Pythagorean reading $((H+1)^2-1,2(H+1),(H+1)^2+1)$.

For a concatenation of short ABBJJ blocks let $b$ be its positive
return coefficient, allowing $b=0$ for the empty word. The lower count is
$$
 H_b(x)=c_b+A_bx-B_bZ,\qquad
 (c_b,A_b,B_b)=(2701,3073,333)+b(7758,8802,954).
$$
Every block has $14\mid b$, and $3073=7\cdot439$. Hence
$$
 H_b(x)\equiv1+4x\pmod9,\qquad H_b(x)\equiv6-4Z\pmod7 .
$$
On even $x$, doubling fixes $Z$ and moves $x$ modulo nine. Write
$x=a+3d\bmod9$ using the balanced representative $a=-1,0,1$.
Multiplication by $4,7,2$ modulo nine acts on $(a,d)\in\mathbb F_3^2$
by $(a,d+a),(a,d-a),(-a,a-d)$, all of determinant one.
Here $7$ on that component can be implemented by **sixteen** on
the integer address. Multiplication of the whole address by seven
need not fix $Z$. The map to the plane uses the chosen representatives
and does not preserve arbitrary sums.
The [signed triple](../05-knowledge/results/mod9_vortex_solfeggio_marked_carry_20261208/README.md)
$(-1,5,-7)$ is the negative sheet $8,5,2$ of the first shear.
The signed Collatz two-cycle instead uses $-5,-7$.

## A simultaneous lift

Take $x=262\cdot2^m+u$ with $u$ even, $0\le u<2^m$, and
$R_m(u)\equiv3\bmod7$ where $R_m$ reverses the $m$ bits.
The high block is the Fano child 131 followed by zero. Replacing
$x$ by $64^h x$ increases $m$ by $6h$ without changing the reverse
reading. Thus the three parents and their integer average remain
valid at every step.

For each free sequence of $j$ ternary blocks, prepend BBJAJ and
BBJJA, then append a correction block and a fixed final ABBJJ.
Choose the correction so that $441\mid b$. Indeed the leading
two have combined coefficient zero modulo nine and the multiplier
$Q=25366448111847648$ is divisible by three. Also $Q\equiv1\bmod7$,
and $b_{\rm block}/7$ attains every residue modulo seven, so one
block sets the sum to zero modulo seven after dividing by seven.
This leaves all $10^j$ choices at every free normalized address.
Distinct words give distinct coefficients by base-$Q$ uniqueness.
Changing AB to BA inside a free block still gives the local signed
$42D$ change before any subsequent adjustment of the correction.

**Finite seeds.** For every $N\bmod3969$, where $3969=49\cdot81$,
some $x$ of the indicated form at $m=21$ satisfies
$$
 7\nmid x,\quad v=v_3(x)\le2,\qquad
 H_0(x)\equiv N\pmod{49\cdot3^{v+2}}.
$$
Enumerate the even suffixes, apply the three tests on reversal,
seven and 27, and mark every extension of each resulting residue.
The [checker](../04-computation/experiments/torus_63_lift.py)
finds 122540 accepted addresses covering all 3969 classes. At
$m=20$ two classes are missing. The same seed works for every
corrected word since $9\mid D$ and $441\mid b$.

Now $A_b$ is a unit at three and has valuation one at seven. For
$s\ge v+2,t\ge2$, exactly one exponent class
$$
 h\pmod{3^{s-v-2}7^{t-2}}
$$
gives $H_b(64^h x)\equiv N\bmod3^s7^t$. In fact
$$
 H_b(64^h x)-H_b(x)=A_b x(64^h-1).
$$
Since $64=1+63$, the binomial expansion gives valuations
$2+v_3(h)$ and $1+v_7(h)$ of $64^h-1$ for positive $h$.
Thus the displayed period is exact and its size equals the
number of lifts. The absence of an order-six prime in $2^6-1$
([THM-5254, Zsigmondy wheels](../01-canon/theorems/THM-5254-zsigmondy-wheels-covering-periods-for-k-2-n-plus-minus-1-reduce-to-the-odd-part-least-periods-24-80-112-the-classical-covering-sets-are-full-wheels-and-the-riesel-primes-meet-24-only-through-von-staudt-clausen.md))
leaves exactly these two primes. The lifting proof uses only the
factorization and the binomial expansion. Each free word may need
a different exponent. Exact equality on a seed still requires
$(N-c_b+B_bZ)/(A_b x)$ to be a nonnegative power of 64.

## An absolute obstruction

Allow any $m\ge0$ and any suffix, even discarding the reversal
test. Either endpoint lies between
$$
 262(A_b-B_b)2^m\quad\text{and}\quad c_b+2+263A_b2^m .
$$
With the same $b$, a ratio of counts whose numerator has width
at most two greater than the denominator is below $4.99$.
If its width is at least three greater, the ratio exceeds $7.08$.
Substitute the coefficients above and compare the constant and
linear terms separately. At fixed positive depth with common last
block, the possible $b$ differ by a factor at most $1+3/(Q-1)$,
since every block coefficient lies strictly between $Q/3$ and $Q$.
The bounding expressions have positive coefficients, so the two
inequalities still keep the ratios strictly away from seven.

In particular both $N$ and $7N$ can be hit to arbitrary precision
with the same free word, yet they cannot both be reached exactly
in this family at equal depth. The [exact paired ray](torus-free-binary-starts.md#4-exact-zeros-a-synchronized-ray-and-its-failure-boundary)
changes the high block. The obstruction explains why that freedom
matters. It does not exclude using unrelated words or depths.

## A degree-two Moore projection and its lost coordinate

For the five-cycle adjacency matrix $A$, counting walks gives
$A^2+A=I+J$ with $J$ all ones. On the zero-sum lattice $T=-A$
satisfies $T^2=T+I$. In the basis $w,Tw$ for $w=e_0-e_1$ this
is the Fibonacci matrix $T=\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$.
This is a degree-two analogue of the
[Moore parity packets](heraclitus-moore-half-grid-pythagorean-parity-packets.md).
The [Zeckendorf and Ferrers lift](../05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md)
suggests keeping both coordinates and modifying the return to
preserve parity. Indeed $T^{16}=987T+610I$, so
$$
 M=I+4(T^{16}-I)\equiv I+42(T+I)\pmod{63},\qquad M\equiv I\pmod2.
$$
The normalized swap compares BA with AB at the first two sites.
For initial scale $D$ put $S=D/9$ and let $r$ be the change of
midpoint from the initial midpoint divided by nine. The swap
acts by $(r,S)\mapsto(r+42S,S)$. Using the coordinates $(r,S-r)$,
the Moore return $M$ gives instead
$$
 (r,S)\mapsto (r+42S,S+42(3S-r))\pmod{63}.
$$
The first projection agrees exactly. The second agrees precisely
when $3\mid r$. The linear parts after subtracting identity and
dividing by 21 have different ranks over $\mathbb F_3$, two
versus one. Both maps have determinant one modulo 63. Thus the
Jacobian does not justify identifying the two actions. At $x=8394$,
a legal child with $m=5,u=10$, the initial $S$ is two modulo
three, so division by nine makes a real swap visible modulo 63.

**Replay.** Run `python3 -B 04-computation/experiments/torus_63_lift.py`.
The [output](../04-computation/experiments/torus_63_lift.txt) includes
both widths. No claim of Chan–Pak coverage follows.
