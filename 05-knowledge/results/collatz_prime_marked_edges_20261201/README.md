# Prime-marked edges in the two Collatz graphs

**PROVED**, with finite exact controls, December 1, 2026. The marks are attached to **sources**, not to literally prime values of the Collatz iterate. No claim about convergence, infinitely many marked-to-marked edges, or the statistics of a single orbit is made.

## The two rows and the meaning of half

For $s\in\{+1,-1\}$ write $P_s(n)=4n-s$. Mark the outgoing $3x+s$ Collatz edge at positive $n$ when $P_s(n)$ is prime, including even sources whose actual move is halving. This agrees with the [inherited tagged rows](../paired_prime_collatz_20261003.md):

| Dynamics | Test on the source | First marks |
|---|---|---|
| $3x+1$ | $4n-1$ prime | $1,2,3,5,6,8,11,12,15,17,\ldots$ |
| $3x-1$ | $4n+1$ prime | $1,3,4,7,9,10,13,15,18,22,\ldots$ |

In the second row 8 would test 33, so 9 (testing 37) is the mark between 7 and 10.

The [prime number theorem in fixed arithmetic progressions](https://www.cambridge.org/core/journals/compositio-mathematica/article/pretentious-multiplicative-functions-and-the-prime-number-theorem-for-arithmetic-progressions/9DBD8AD24A1E42CF6AC685EEE18628FF) gives each row $2X/\log X$ marks through source $X$, asymptotically: each sign gets half the odd primes, and the prime cutoff is $4X+O(1)$. Among all source indices the fraction is asymptotic to $2/\log X$ for each sign, not $1/(2\log X)$. Partial summation gives weighted mass $\sum_{n\le X\ \mathrm{marked}} 1/n\sim 2\log\log X$, and logarithmic density zero (divide the mass by $\log X$).

Both marks can coexist: this is the twin-prime test at $(4n-1,4n+1)$. They coexist at $n=1$, and for $n>1$ only when $3\mid n$, because otherwise exactly one label is divisible by 3 and larger than 3. In fact the overlap is $o(X/\log X)$ by the two-form argument below. Thus each sign also supplies asymptotically half the addresses in the **union** of the marked rows.

## A live ternary gate, not two independent flags

On positive odd sources put
$$
m=S_s(n)=\frac{3n+s}{2^a},\qquad a=v_2(3n+s)\ge1 .
$$
Reduction mod 3 gives $m\equiv s(-1)^a$. Consequently the only eligible mark at $m$ is $t=-s(-1)^a$, except for the isolated label 3 when $m=1$. This is a necessary local condition, not a primality prediction. A mark with the same sign as the step requires **odd** $a$; one with the opposite sign requires **even** $a$. In the unaccelerated graph, an odd move resets the target residue to $s\bmod3$, and every subsequent halving negates it. After any odd move, multiples of three cannot reappear along a trajectory, even if the signs of later odd moves are changed. Hence there are no double marks after an odd move except at the address 1.

For any prescribed finite sign schedule and valuation word $a_1,\ldots,a_h$, the positive odd starts following it occupy exactly one residue class modulo $2^{1+\sum a_i}$. One induction is to write the first-step class as $n=n_0+2^{a_1+1}j$; the output then runs bijectively over all odd residues at every finite dyadic precision because its increment is $6j$. Repeat in the output coordinate. For starts whose source label $P_s(n)$ is prime, the same fixed-progression theorem shows that the limiting relative frequency among the odd marked starts is $\prod 2^{-a_i}$. Thus the first valuation is odd on **two thirds** and even on **one third** of odd marked sources, asymptotically. These are the fractions that pass the *residue gate*, not the fractions whose targets are marked.

## Most marked sources do not see another mark soon

**For any fixed number of steps, almost every marked source has no later mark of either sign in that window.** Here “almost every” is relative to the marked sources up to $X$ as $X\to\infty$. The assertion holds for either the ordinary unhalved graph or the accelerated odd graph (there it is relative to odd marked starts). It holds even if a sign is chosen adaptively at each odd visit.

The arithmetic behind one accelerated step with source tag $s$, step sign $s$, and target tag $t$ is especially simple:
$$
2^aP_t(m)=3P_s(n)+7s-2^at .
$$
The nonzero constant is the information lost by retaining only a multiplication slope. The parity gate describes **all local obstructions** to the corresponding fixed-$a$ prime-pair forms: after parametrizing the exact valuation class by $n=n_0+2^{a+1}j$, the two forms have slopes $2^{a+3}$ and $24$. Both forms always take odd values, and the destination test mod 3 is exactly the gate above; for $p\ge5$ at most two residues are excluded at any prime, never all. This is a local admissibility statement, not a proof of infinitely many paired primes.

For the full proof, fix legal branches so that the destination has the affine form
$$
m=(3^u n+B)/2^K .
$$
Here $K$ is the total number of halvings and $B$ is integral. With arbitrary source/target marks $s,t$ this gives
$$
2^K P_t(m)=3^u P_s(n)+3^us+4B-2^K t .
$$
If $K\ge1$ the constant on the right is odd, so nonzero. If $K=0$ over a positive time interval, only a single unhalved odd move is possible; if its constant happens to vanish, the target label is three times the source prime and cannot be prime. These formulae hold separately on each legal residue cylinder.

For a fixed cylinder with nonzero constant, let $P=P_s(n)$ and choose any finite set of auxiliary primes $\ell$ not dividing the denominator, slope, constant or the cylinder modulus. The target test rules out one nonzero residue of $P$ modulo each $\ell$, barring finitely many occurrences in which the target equals $\ell$. Among prime labels in the cylinder, the fixed-progression theorem and CRT bound the limiting surviving proportion by $\prod_\ell(1-1/(\ell-1))$. This tends to zero with the auxiliary set, by divergence of $\sum_\ell1/\ell$. A cylinder with a nonunit source restriction has at most finitely many source primes and causes no change. The same two-form proof handles the simultaneous signs at one source (constant gap two).

For an ordinary fixed horizon there are only finitely many branch words. For an accelerated horizon, first keep the valuations at most $A$; there are then finitely many cylinders. The excluded proportion for any one sign schedule tends to $1-(1-2^{-A})^h$ by the dyadic word calculation, and the union over the finitely many sign schedules also tends to zero as $A\to\infty$. This proves the statement, without assuming prime values of any pair of affine forms.

## What the odd multiplication table does and does not retain

The [inverse-of-four central blocks](../paired_prime_collatz_20261003.md) explain how $4n-s$ indexes the two shortcut pairings. In the table for $M=4n-s$, $4n\equiv s\bmod M$ holds for **every** source. The actual prime mark is a global property of the same table: no two nonzero rows and columns have product zero (equivalently, every nonzero row is a permutation). Thus the [signed one-eighth table wedge](../ramanujan_collatz_eighth_wedge_20261130/README.md), which reconstructs by sign reflections and transposition, also detects primality: a nonzero zero-product pair, if any, has a representative in the wedge. The order of one multiplication row is not enough. Moduli 19 and 27 have identical inert sign mod 4 and identical doubling order 18, but $3\cdot9=0$ in the latter table. In the signed integer graphs, $n\mapsto-n$ exchanges the two update signs and the two prime decorations if primality is tested on absolute labels; it does not give equality of the positive-only graphs.

The replay checks both initial lists, the two-step dyadic cylinders through total valuation 12, the exact marked-edge identity and the mod-3 gate through 200,000 sources, and the 19/27 control. The substantial conclusions above are asymptotic across starting addresses, not numerical extrapolations from that sample. Run **node replay.js**.
