# Simultaneous lifts inside the short ternary alphabet

**PROVED with FINITE-EXACT inputs.** Take the 30 chronological orders
of ABBJJ from the [ternary construction](torus-return-digits.md#2-a-thirty-way-ternary-step).
Use *only* this alphabet. In particular every correction block also
contributes a prescribed ternary digit. For $j$ blocks write
$$
 Q=25366448111847648,\qquad x=b/2=\sum_{i=0}^{j-1}Q^i d_i ,
$$
where $d_i$ is the one-block normalized coefficient. These digits
are distinct, are divisible by seven and lie in $[0,Q)$. The swap
BA to AB at the start of block $i$ adds $21Q^i$ to $x$ and $42D Q^i$
to the height $L+2Dx$.

* For $p_0=1597$ the [first lift](torus-fano-stopping.md#3a-a-finite-stopping-result-modulo-the-moore-label-prime)
  needs five blocks. **The second lift needs eight** at the address
  $23\bmod27$. For every $j\ge8$ and every prescribed $x\bmod3^j$
  extending 23, every $x\bmod p_0^2$ occurs. No choice of the seven
  digits extending 23 works for all residues at that length.
* There is an absolute $C$ such that for **every** $M\ge2$ coprime
  to $Q$ and $j\ge C(\log(2M))^C$, every pair of residues
  $x\bmod3^j$ and $x/7\bmod M$ occurs. More precisely, for any fixed
  $1<\lambda<10$, increasing $C$ if needed gives at least
  $\lambda^j/M$ distinct words per pair. The length bound is
  polylogarithmic with a large exponent. No numerical efficiency
  claim is made.

Thus if $\gcd(14D,M)=1$ we can prescribe the actual height modulo $M$
on a fixed paired input. When the gcd is larger, the attainable
height classes modulo $M$ are exactly those congruent to $L$
modulo that gcd. A pair of preparations with registers in the
ratio seven gives $7(L+2Dx)$ automatically under the identical
word. Any physical Fano average synchronized in both $(L,D)$
registers remains physical under these same edits. Its offsets
modulo seven are preserved. The ternary address determines a
corresponding height class modulo $3^j$, so the two ternary
requirements are not independent.

The [older swap suffix](torus-return-digits.md#4-simultaneous-congruences-and-physical-multiplicity)
has a better length estimate with free tail digits. The
[prime deficit for direct hits](torus-fano-stopping.md#6-why-a-single-input-cannot-do-this)
still applies to the corresponding two seeds. These modular results
do not bound the quotient of a prescribed integer hit.

## Eight blocks at the square modulus

Set $m=1597^2=2550409$. For the indicated low three-digit address
$z$, enumerate every $r\bmod3^j$ reducing to $z$, then count the
number of $j$-block words with $x\equiv r\bmod3^j$ and $x\equiv y\bmod m$.

| $j$ | $z$ | minimum | maximum | first minimizing $(r,y)$ | number of missing $y$ per $r$ |
|---:|---:|---:|---:|---|---:|
| 7 | 23 | 0 | 21 | $(23,88)$ | 49908 to 51100 |
| 8 | 23 | 9 | 85 | $(4451,1737156)$ | 0 |
| 8 | 0 | 9 | 83 | $(1080,2075997)$ | 0 |

At lengths below seven there are only $10^j<m$ words per address.
For $j=9$ choose one leading block with
$d_0+Qz\equiv r\bmod81$ for one of $z=0,23$. This is possible
for each of the three lifts $23,50,77$. For $j=10$ the residues
$d_0+Qd_1+Q^2z$ cover **all** classes modulo 243. In each case
subtract the chosen prefix and divide by the appropriate power of
$Q$, removing its power of three first in the ternary coordinate.
The remaining eight-block problem is in the table, with any
desired residue modulo $m$ since $Q$ is a unit there. Hence from
ten blocks on, all ternary addresses work. Take any prefix of
length $j-10$ with the prescribed low digits to get at least
$9\cdot10^{j-10}$ representations per pair.

The [enumerator](../04-computation/experiments/torus_swap_lift.cpp)
splits off the first four blocks and groups suffixes by their
ternary contribution. For each $r$ it adds the two residues modulo
$m$ over exactly the compatible products. Multiplicities are retained.
The independently known row sum $10^j$ excludes any byte-counter
wrap. The [checker](../04-computation/experiments/torus_swap_lift.py)
gets the digits from the physical return matrices and checks the
three minimizing cells by subtracting prefixes and solving for
the required suffix residues.

## Splitting the digits into two streams

For the asymptotic argument keep triples of consecutive blocks.
A triple contributes a digit
$$
             y=(d_0+Qd_1+Q^2d_2)/7.
$$
Write $K=3^6=729$ and $T=Q^6$. Among the 27000 choices each
residue of $y\bmod K$ has **25 to 51** representatives. The gcd
of all differences inside common residue classes is **exactly $K$**.
Both checks use the entire three-block bank. Using just one
block and its residues modulo nine would give gcd $9\cdot193$,
so would leave an extra possible resonance.

Choose a residue uniformly, then a representative uniformly inside
it. With $e(t)=\exp(2\pi i t)$ let $\phi(t)=\mathbb E e(ty)$.
For independent copies form
$$
       U=\sum_{i=0}^{n-1}T^i y_i,\qquad
       F(t)=\mathbb E e(tU)=\prod_{i=0}^{n-1}\phi(T^it).
$$
The law of $U$ modulo $K^n$ is exactly uniform since $T/K$ is a
unit modulo $K$. If $V$ is an independent copy of $U$ then
$U+Q^3V$ is exactly $x/7$ for $6n$ legal blocks, with alternating
triples in the two streams.

**Key estimate.** For $n\ge C(\log(2M))^C$ we will show
$$
 \sum_{a=1}^{M-1}\sum_{t\bmod K^n}
       |F(a/M+t/K^n)|^2\le 1/20 .                            \tag{1}
$$
For the stream multiplied by $Q^3$, the analogous sum costs at
most $27/20$, since $Q^3$ is a unit modulo $M$ and has kernel
size 27 modulo $K^n$. By Cauchy–Schwarz, the sum of magnitudes of
their products is at most $\sqrt{27}/20<1/2$. All terms with
$a=0$ and $t\ne0$ already vanish by uniformity. Fourier inversion
therefore gives probability at least $1/(2 M K^n)$ at **every**
joint residue of $x/7$. Multiplication by seven is invertible on
the ternary side. Each word has probability at most $(25K)^{-2n}$,
so the number of witnesses is at least
$$
       \frac{(3\cdot25^{1/3})^{6n}}{2M}.
$$
For a larger length $j$ we may freely take each of the
$10^{j-6n}$ prefixes with the desired low ternary digits and
solve the remaining problem with these $6n$ blocks. Taking $n$
at the threshold and $j/n$ sufficiently large gives the stated
bound for every fixed $\lambda<10$. Distinct words give distinct
integers by their base-$Q$ digits.

## A carry bound for the sum of squares

Fix $1\le a<M$. For each $t\bmod K^n$ follow
$\theta_i=T^i(a/M+t/K^n)\bmod1$ for $0\le i\le n$. Reading
backwards from $\theta_n$, each node has $K$ predecessors in
this tree spaced by $1/K$. Indeed $T/K$ is invertible modulo $K$.
Every leaf corresponds to exactly one $t$.

The sum of the squared edge weights $|\phi|^2$ at these predecessors
is, for any one of them $\theta$,
$$
 \sum_{v\bmod K}|\phi(\theta+v/K)|^2
  =\frac1K\sum_{r\bmod K}
      \left|\mathbb E(e(\theta y)\mid y\equiv r\bmod K)\right|^2
  \le1 .
$$
This is orthogonality on the uniform first residue. Equality requires
every within-class difference times $\theta$ to be integral, hence
$K\theta$ integral by the gcd test. By compactness this sum is at
most a fixed $\rho$ strictly between zero and one whenever
$\|K\theta\|\ge1/(2T)$, with double bars denoting distance to an
integer. The constant is effective. For example write $K$ as a
Bézout combination of the tested differences with coefficient
absolute sum $B$. Some difference has phase distance at least
$1/(2TB)$. Its two ordered contributions in the squared mean of
a class of size at most 51 already give a fixed strict loss.

Use centered representatives $u_i\in[-1/2,1/2)$ for $K\theta_i$,
and integer carries $c_i=T u_i-u_{i+1}$. Every nonzero carry
forces the preceding strict loss. All siblings have the same
$u_i$. Dividing each family's squared weights by its sum makes
a probability transition, omitting zero-mass branches. Thus the
sum over leaves of products of squared weights is at most the
maximum over paths of $\rho$ to the number of nonzero carries.
This normalization handles the growing number of ternary lifts.

**Bands of consecutive indices.** Start at the terminal end and
take disjoint bands of lengths
$$
       L_b=2^b L,\qquad L=\lceil\log_2 M\rceil,\quad b=0,1,\ldots
$$
as long as they fit. For a band $[i,i+L_b)$, we have $n-i\le2L_b$.
The initial $u_i$ is on the grid of denominator $M K^{n-i}$ and
$$
                  T^{L_b}> M K^{2L_b}.
$$
Indeed $T>2K^2$. Equal carry strings on this band force the
initial $u_i$ values to differ by less than $T^{-L_b}$ by
back-substitution, so they agree exactly. That value determines
$a\bmod M$ because $KT^i$ is a unit modulo $M$ and the other
summand has denominator dividing $K^{n-i}$. In particular the
zero carry string would force $a=0$ by comparison with the zero
path. This is the [fixed-modulus carry count](torus-return-heights.md#4-binary-choices-and-a-ternary-correction)
with the length adjusted for the unresolved ternary denominator.

Let $h_b(a)$ be the minimum number of nonzero carries on that
band among all choices of $t$. The minimizing choices may differ
between bands. Set $f_b(a)=\rho^{h_b(a)}$. Choose one minimizing
string per $a$. These are distinct, and a nonzero carry has at
most $T+2$ choices. For any $s\ge1$,
$$
         \sum_{a=1}^{M-1} f_b(a)^s
             \le (1+(T+2)\rho^s)^{L_b}-1 .
$$
Choose
$$
 s_b=1+\frac{\log(100(T+2)L_b)}{-\log\rho}.
$$
The last sum is at most $\exp(1/100)-1<1/20$.
There exists an absolute $C_1$ such that the first
$J=\lceil C_1(1+\log L)\rceil$ bands have
$\sum_{b<J}1/s_b\ge1$. Indeed $s_b\le C_2(1+\log L+b)$, and
the reciprocal sum dominates $\log(1+C_1)/C_2$ by integration.
Taking $n\ge(2^J-1)L$ suffices, a fixed power of $\log(2M)$
up to constants. Increase the exponents proportionally to make
the reciprocal sum exactly one. Hölder gives
$\sum_{a\ne0}\prod_{b<J} f_b(a)\le1/20$, and the path bound gives
(1). This proves the full-address assertion. The constants obtained
by this argument can be very large.

**Replay.** Run
`python3 -B 04-computation/experiments/torus_swap_lift.py`
with a C++17 compiler. The optional `--quick` omits the full
square-modulus census, retaining the extremal cells, the prefix
tests and all triple data needed for the infinite proof.
[Expected output](../04-computation/experiments/torus_swap_lift.txt).
