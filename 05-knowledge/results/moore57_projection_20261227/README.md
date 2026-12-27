# Forcing binary entries in a degree-57 Moore projection

**OPEN.** No degree-57 Moore graph or proof of nonexistence is obtained here. There are now quantitative tests under which a relaxed candidate gives an actual graph. The two concrete charts of the [previous session](../moore57_six_20261227/README.md) lie on the excluded side of the tests. Those charts do not exhaust the possible matchings.

## What would finish the problem

Start from a root of a putative graph, its 57 neighbors and their branches of 56 leaves. Between branches the unknowns are perfect matchings, as in [Smith and Montemanni, Introduction](https://www.mdpi.com/2227-7390/14/23/4318). Keep the 218 matchings touching four chosen branches. They must satisfy all six common projections on the same 2,968 exterior rows, with all specified short routes distinct. In every row below these data are fixed, and all the other matching permutations are unrestricted.

| Search | Additional condition sufficient for an actual completion | What it forces |
|---|---|---|
| [Real projection](ROUNDING.md) of rank 1,452 in dimension 2,695 with zero diagonal blocks for $L$ | Total negative mass at most $3/10$ in **each** row of $L$ | Threshold at $1/2$ to get a graph. A maximum entry error $1/100$ in the quadratic equation is also allowed with exact linear constraints. |
| [Four contraction steps](ROUNDING.md#3-the-fixed-term-88-and-four-steps) | For the exact projection problem, mass at most $3/14$ using $R_4+15Q$ | The same threshold works even on the truncated matrix. |
| [Real erasures](ERASURE.md) | Binary on 1,283 of the exterior matching tables in the specified pattern | The other 95 are uniquely forced. Alternatively, confine all negative entries to any five branches. |
| [Fibonacci operator over 71](ENERGY.md) | Exterior ordered-entry sum of squares below 167,400 after conversion to least adjacency representatives | All entries of the candidate itself are binary. Every graph has score 154,336. |
| [Local direction tests](WHEEL.md) on the [same field equation](VORTEX.md) | 110 differences and one support union per unknown table | A scalar times a permutation locally. The marked branches force all scalars to one. |
| [Binary subspace](DUAL.md) of dimension 1,520 in the full vertex space | Prescribed columns and zero within-branch blocks as specified, with at most 92,681 edges | Every surplus edge disappears. A failed candidate needs at least 58 extra edges. |

Each test is also necessary **as an existence criterion** because a graph gives a candidate passing it. No claim is made that arbitrary real or finite-field solutions satisfy the extra condition. The real and modular projection spaces need not be reductions of one another.

The shortest outstanding target is to exhibit a legal chart and a symmetric operator $Y$ on the full branch contrasts over $\mathbb F_{71}$ satisfying $Y^2=Y+I$, the linear matching conditions on $(15Y-16I)/17$ and the [score bound](ENERGY.md). Conversely, a lower bound of 167,400 on **every** such chart would disprove existence. The full contrast formulation works even when the four-branch Gram matrix is singular at 71.

## Why the proof changes with the representation

* The [previous contraction](../moore57_six_20261227/PROJECTOR.md) fixes the action on 220 directions. The fixed term contains $J/88$. For the free part, a missed target needs a whole unit of positive mass. After the targets are hit, one shortage must be repaired at four distinct contacts **and** across the same branch. This is the source of the factor five in rounding.
* Modulo 71, the two golden roots give a return of order 35 up to sign. The scalar gain argument needs the marked matchings. The [one-branch false positive](VORTEX.md#one-marked-branch-and-one-more-measurement) splits the other branches into two sets of 28. The independent score argument uses both [91 missing words](../moore57_nonlinear_20261227/NINETY-ONE.md) and [minimum support](../moore57_nonlinear_20261227/SEVENTY-ONE.md#up-to-91-leaves-in-arbitrary-positions). Existence of an integer repair alone would leave a possible modular discrepancy.
* The [binary alternative](DUAL.md) pays for surplus routes by incidence to specific branches. The [fixed-cover counting argument](../heraclitus_moore57_fixed_cover_fractional_far_completion_gap_20261211.md) supplies a separate ingredient in the five-branch erasure proof. Both use [retain local incidence through counting](../../../00-navigation/META-PATTERNS.md#retain-local-incidence-through-counting). The leading signs alone can pass on the [excluded alternating and symmetric examples](ROUNDING.md#4-the-sign-of-a-legal-entry-and-the-cost-of-changing-it). This is why no general spectral sufficiency rule is promoted.

## Tournament counts and the determinant-one lift

[One parent and two children](RESISTANCE.md) gives a family of strong tournaments of every height $H=2^k+1$, $k\ge7$, admitting both $2H-1$ and $2H+1$ by one-vertex insertion into the **same** tournament. Exactly three incident arcs must change to switch signs on this family. The proof counts all possible contacts. Deletion realizes the two inverse steps. The numerical parent forest has five roots after excising 7 and 21. It differs from the Collatz rule which triples on one of the two classes. The two obstructed halving primes $13=3^2+2^2$ and $41=5^2+4^2$ both have one vanishing triangle.

[The doubling matrix](DOUBLING.md) acts on $1-H$ and on the Moore eigenspaces with determinant one on the ambient plane. It retains the missing coordinate at 63. For the joint modulus $63\cdot71$, the forward and reversed bits exhaust their compatible readings by length 29, yet 48 plane states are still missing. All 20,007,729 are attained at length 30. The [incoming synchronized-return construction](../../../research/torus-synchronized-returns.md) gives actual terminal tournament counts for those marks. The numerical words alone do not give the intervening induced boards. In particular neither primality, all Chan–Pak heights nor Collatz convergence follows from finite-state coverage.

## Evidence and reproduction

These are written proofs and finite computations. The supplied Jaswal manuscript motivated the distinction between contraction along a fixed choice and uniform separation across choices. Its mathematical claims are not assumed. [Section 4 of the rounding note](ROUNDING.md#4-the-sign-of-a-legal-entry-and-the-cost-of-changing-it) identifies the source and scope.

Run from this directory with Python 3.10 or newer, assertions enabled, and a C++17 compiler. The scripts use the standard library and the previous chart generators. They check the finite steps and controls, without enumerating all projections or claiming proof-assistant verification.

```sh
set -e
tmpdir=$(mktemp -d)
c++ -O3 -std=c++17 plane.cpp -o "$tmpdir/plane"
"$tmpdir/plane" > "$tmpdir/plane.out"
diff -u plane.out "$tmpdir/plane.out"
for script in check_*.py
do
  python3 -B "$script" > "$tmpdir/result"
  diff -u "${script%.py}.out" "$tmpdir/result"
done
```
