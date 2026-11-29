# An exact integer prime-error register, and what it can select

**PROVED:** a rounding-safe integer register, exact rank/select
reductions, a black-box limit for joint patterns, and a shared
Euler-product inversion for primes and tournament cycles.
**CITED:** RH verification and the published Schoenfeld bound.
**ANNOUNCED:** Ni's separate running-time result. The replay
uses a sieve, not an implementation of Ni's method.

## 1. Define the integer register without a fragile last digit

The standard $\operatorname{li}(x)=\operatorname{Ei}(\log x)$
is real. Mathematically one may set
$Q_{\rm floor}(n)=\pi(n)-\lfloor\operatorname{li}(n)\rfloor$.
But an algorithm that brackets the real number and then rounds
needs a separation argument when an integer is near the bracket.
We do not need to decide exact equality with an integer.

Instead choose a deterministic, exactly rational approximation
$r(n)$ with $|r(n)-\operatorname{li}(n)|<1/16$ and define
$$
B(n)=\lfloor r(n)+1/2\rfloor,\qquad Q(n)=\pi(n)-B(n)
\quad(n\ge2);
$$
use $B(0)=B(1)=0$. This is an exact integer, not an approximate
prime count. The continuous error is
$\pi(n)-\operatorname{li}(n)=Q(n)+B(n)-\operatorname{li}(n)$,
with the last term of absolute value below $9/16$.

The baseline costs polynomial time in the bit length $b$ of $n$.
The supplied reference uses only rationals. To evaluate a logarithm,
reduce the argument into $[1,2]$ by a power of two and use
$$
\log z=2\sum_{j\ge0}\frac{((z-1)/(z+1))^{2j+1}}{2j+1}.
$$
On the reduced interval the ratio in the powers is at most $1/9$.
For $\log n$ use $4(b+4)$ terms, getting width at most
$1/(1000n)$ and a lower approximation $t\ge1/2$.
Evaluate $\operatorname{Ei}(t)$ using
$\gamma+\log t+\sum_{j\ge1}t^j/(j\cdot j!)$.
The harmonic-integral bound at 64 brackets $\gamma$ in an interval
of width $1/64$, and the midpoint introduces at most $1/128$
plus the tiny error evaluating $\log64$. The derivative
$e^t/t$ contributes at most $2n$ times the error in $t$.
As $t<b$, truncating at $K=8(b+2)$ has tail at most
$2b^{K+1}/(K+1)!<1/128$ (use $j!\ge(j/e)^j$).
The same geometric logarithm bound controls $\log t$.
All terms and intermediate denominators have polynomially
many bits. The replay checks the full error certificate on
its tested inputs. Thus $Q$ and exact $\pi$ have the **same
computational difficulty up to polynomial-in-bit-length overhead**:
add or subtract the explicitly computed $B$. Integer inputs
already determine the prime staircase everywhere.

### What RH and a fast exact algorithm give separately

The November 21 [Lean FRO–Mathlib joint statement](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/)
certifies Alpöge's RH proof, and [Sutherland's independent replay
of the shorter archive](https://math.mit.edu/~drew/shortgrh/)
also covers the Dirichlet statements and the Schoenfeld $\psi$
inequality. RH is the spectral statement about the zeros;
[Schoenfeld's published prime-counting bound](https://doi.org/10.1090/S0025-5718-1976-0457374-X)
then gives $|\pi(x)-\operatorname{li}(x)|<\sqrt{x}\log x/(8\pi)$
for $x\ge2657$. This bounds the *size* of $Q$ (add $9/16$);
it does not determine any of its missing digits.

For **exact** evaluation, [Hirsch–Kessler–Mendlovic](https://arxiv.org/abs/2212.09857)
give an elementary algorithm in $\widetilde O(\sqrt N)$ time.
A separate [November announcement by Jiayan Ni](https://www.alphaxiv.org/abs/2611.sublinear-prime-counting-deterministic-finding.pdf)
reports Lean-verified exact $\pi(N)$ and prime finding in
$2^{O(b/\sqrt{\log b})}$ time. That is subexponential in
input length, not polynomial and not reported as practical.
This note uses it only as a cited announcement, not as a
dependency or an independently repeated verification.
Its claimed improvement does not come from rounding the RH bound.

## 2. What an exact register buys

For integers $a<b$,
$$
\#\{p:a<p\le b\}=[B(b)-B(a)]+[Q(b)-Q(a)].
$$
Consequently two queries decide emptiness in any interval.
To find its $k$th prime, binary search for the first integer
with $B+Q\ge \pi(a)+k$, using $O(\log(b-a+1))$ queries.
At unit intervals the discrete derivative is the prime
indicator. In fact even the parity of $Q(n)$ at **every** integer
recovers that indicator by the derivative mod 2. This is a local
readout, not a fast algorithm for integrating parity data.

* **Gaps and Mills searches.** In the
  [repo's Mills-tree work](../chanpak_mills_buenos_aires_periodic_20261128/README.md),
  an exact register tests whether a proposed interval has
  a genuine prime child and selects the first one, for example
  in $(m^3,(m+1)^3)$. The replay gives 1009 at $m=10$.
  No root-count procedure for one interval proves a
  usable child exists at every depth of a different tree.
* **Chan–Pak candidate obligations.** The
  [atom theorem](../chanpak_two_holes_atoms_20261123/README.md)
  and the [Schoenfeld count](../chanpak_1755_schoenfeld_torsion_20261129/SCHOENFELD.md)
  give, for $X\ge343$, the exact census
  $A(X)=\pi(X)+\pi(\lfloor X/7\rfloor)-2$.
  Thus the *correction* to the integer baseline
  $B(X)+B(\lfloor X/7\rfloor)-2$ is precisely
  $Q(X)+Q(\lfloor X/7\rfloor)$. The atom list now has
  the same exact rank/select interface. For certification:
  in a finite interval, a bank of **distinct** valid
  atom heights covering the computed cardinality has no
  omissions. Counting candidates does not construct
  a tournament or a marked single-arc witness.
* **Exact solution selection in other problems.** For a marked
  tournament-compatible family of choices, a counter for global
  completions with designated patches fixed gives a witness
  by partitioning one patch's options and choosing a nonempty
  half. With one row from each table $R_i$, this uses at most
  $\sum_i\lceil\log_2|R_i|\rceil$ such decisions after the
  initial nonemptiness check. This works for the
  [marked gluing compiler](../tournament_marked_gluing_language_20261129/README.md)
  and the finite Moore matching board, provided the counter
  sews together the **actual** same shared choices. The
  ordinary Hamilton total from a closed host is not that counter.

The interval formula suggests studying the *increment*
$Q(b)-Q(a)$, rather than only $|Q(a)|+|Q(b)|$. A large pointwise
amplitude bound gives little information at a much shorter
scale unless one can control how much that error can change.

## 3. An exact counter for one set is not a joint counter

For twin primes one needs the count of $n$ with both $n,n+2$
prime. For a Lemoine target $N$ one needs simultaneous primality
of $p$ and $N-2p$, not just separate marginal counts.
An entire exact prefix oracle determines all bits, but the
following black-box theorem shows why using a few values
does not automatically make those joint searches fast.

**Prefix-query barrier.** Take $4k$ arbitrary zero-one positions,
with exactly two ones per aligned block of four. An exact
prefix-count oracle needs at least $k$ queries in the worst
case to decide whether two ones are adjacent. On the
negative instance every block is 1010. Replacing any one
block by 1100 changes only its second prefix value, by one,
and creates a pair. A query outside that one prefix cannot
see the change. If a second-prefix probe is missed, the same
transcript gives opposite answers. This persists for any
known baseline subtracted from the prefix counter, and the
two prefix functions are everywhere within one. The example
may be placed on an odd grid to model separation by two.
It is **not** a lower bound for specialized number-theoretic
algorithms for primes.

Even recovering the exact count from a prefix-parity oracle
on an arbitrary $L$-bit string requires $L$ deterministic
queries in the worst case. Relative to the all-zero input,
put two ones at positions $i,i+1$ to alter only prefix parity
at $i<L$, or one at $L$ to alter only the final value.
This quantifies the phase-versus-target distinction from
our tournament, Pollock and Collatz constructions.

## 4. The literal common algebra: take the logarithm before cutting off

The Euler product and the odd-cycle path expansion are two versions
of the same formal operation of recovering elementary components.
In a commutative completed rational algebra let
$Z=\prod_i(1-w_i)^{-a_i}$ with well-defined coefficientwise
products. Let $\psi_m$ be ring maps fixing scalars with
$\psi_m(w_i)=w_i^m$ and $\psi_m\psi_k=\psi_{mk}$. Then
$$
\sum_{m\ge1}\frac{\mu(m)}m\psi_m(\log Z)=\sum_i a_i w_i.
$$
Indeed the term $w_i^j$ has coefficient
$a_i j^{-1}\sum_{m\mid j}\mu(m)$, so only $j=1$ survives.

* **Primes.** In the formal Dirichlet series take $w_i=p^{-s}$
  and $a_i=1$. The logarithm of the Euler product counts
  prime powers with weights $1/j$. Applying a cutoff at $x$,
  the same inversion gives
  $\pi(x)=\sum_{m\ge1}\mu(m)J(x^{1/m})/m$, where
  $J(x)=\sum_{p^j\le x}1/j$. This is exact before using
  a smoothed analytic approximation.
* **Tournaments.** In the squarefree vertex algebra
  take $w_i=z^U$ for each actual odd directed cycle on $U$,
  with $a_i=2$, plus a singleton mark of weight 1 per vertex.
  Then $(1-w_i)^{-a_i}=1+a_i w_i$, and multiplication
  enforces disjointness automatically. This is the
  [Rédei–Berge Hamilton path expansion](https://arxiv.org/abs/2307.05569)
  for all induced subtournaments. Repeated powers are killed
  by nilpotence; taking the logarithm gives the primitive
  supported cycles as in the
  [seven-term recursion](../seven_term_tournament_torsion_defects_20261129/README.md).

So the deeper parallel is not that zeta zeros and tournament
orbits are identical. It is that **an exact primitive-component
inverse exists before projecting to a coarse statistic**.
Prime powers require Möbius inversion; tournament conflicts
require the vertex marks. RH adds quantitative control to
one projection; our compiler adds explicit recovery to another.
Neither gets the missing joint conditions for free.

Run python3 replay.py for a rational-baseline demonstration,
exact interval selection, the atom-count check, and the prefix
adversary. It uses a sieve only on its small test range.
