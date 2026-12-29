# Cassidy's constant, two integer crossings and Hardy's circle problem

**PROVED for the definitions below.** Start with the period-12 tournament switch and count its divisor pairs. The last point where this count is at most the integer input is **80**. The last point where it is at most the size of the diagonal section of the three-dimensional lattice ball, excluding the origin, is **2000**. At the first crossing the section has **25** orbits under rotation by sixty degrees. Thus the second cutoff is exactly the first times its orbit count.

$$
 R(n)=\sum_{d\le n,\ d\bmod12\in\{3,5,9\}}\lfloor n/d\rfloor,\qquad
 S(n)=\#\{(x,y)\in\mathbb Z^2:0<2(x^2+xy+y^2)\le n\}.
$$

| $n$ | $R(n)$ | $S(n)$ | $S(n)/6$ |
|---:|---:|---:|---:|
| 80 | 80 | 150 | 25 |
| 1999 | 3640 | 3642 | 607 |
| 2000 | 3642 | 3642 | 607 |
| 2001 | 3647 | 3642 | 607 |

[Proof and finite certificate](CROSSING.md). The divisor model extends the switch back to 3. Omitting 3 moves the last fixed point to 283 and the last weak inequality against the input to 284.

## A unit of angle

The [Jacobi series](../../../research/torus-jacobi-tower.md) gives $\rho=0.996939139550014668\ldots$ under its stated rule. Round to eight decimal places, $r=49846957/50000000$. Assign $\arccos r$ radians the measure $r$ in tournament units. The full turn is $80C$, where
$$
       \boxed{C=\frac{\pi r}{40\arccos r}
              =1.0004858688917943556\ldots .}
$$
[The definition and proof](ANGLE.md) give transcendence unconditionally by Gelfond–Schneider. The resulting $80.03886951134\ldots$ rounds to the suggested $80.03887$. The proposal is a calibration. With the unrounded series the same recipe gives $80.03886358884\ldots$ and the transcendence argument for that different value uses Schanuel as a hypothesis.

There is a geometric test of the same two cutoffs. Write $W(t)=\exp(2\pi i t/(80C))$ and $\delta=1-\rho$. Then
$$
 1-\Re W(80j)\le\delta\quad(0\le j\le25),\qquad 1-\Re W(2080)>\delta .
$$
On this rotation, 80 is also the **minimum** number of consecutive samples admitting exact first-harmonic quadrature with relative weight corrections at most $\delta$. [The sphere calculation](SPHERE.md) proves this and constructs positive weights for all finite height ranges by a convergent linear iteration. They recover the Gaussian and Eisenstein equators from the same height-marked integer ball. The ordinary ball count loses the height mark.

## What this proves toward Hardy

We take Hardy's conjecture in the [centered Gauss circle sense](https://arxiv.org/abs/2609.04725), with squared radius $X$. The target $O_\epsilon(X^{1/4+\epsilon})$ for **every** $\epsilon>0$ is **OPEN here**. A fixed exponent $1/4+\delta$ would be insufficient. The following use of a fixed allowance is equivalent to the full target.

* [Four signs](MASK.md) turn the 5 and 7 switches into exact combinations of divisor, Gaussian, Eisenstein and Pell counts. The dilation inverses at 2 and 3 preserve every fixed error exponent between zero and one. The Euclidean, spherical and hyperbolic matrix readings preserve the four coefficients. They supply no automatic saving.
* [One-sided shells](BLOCKS.md) and [the sharp logarithm](BLOCKS_SHARP.md) reduce the pointwise problem to positive imbalances of adjacent shells of equal area on $O(X^{3/4})$ marked comparisons. A monotone staircase shows why the primitive estimate alone cannot prove the target.
* [The energy calculation](ENERGY.md) uses the single signed combination $A=R_{00}+R_{10}-R_{01}-R_{11}=G(X)+G(X/3)$. For the specified grid and $b=2A(y)-A(y-h)-A(y+h)$ it proves $\sum b^2\ll X(1+\log X)^9$. Hardy is equivalent to
$$
       \sum \left(\frac{[b]_+}{X^{1/4}}\right)^{2q}\ll_q X^{1/2+\delta}
$$
for an unbounded subsequence of the angular denominators $q=1,80,2001,2081,\ldots$. The second moment proves this for $q=1$. Taking a $2q$-th root divides the exponent loss by $2q$. The missing estimate controls exceptional positive imbalances at unbounded orders. The final section there gives an explicit remaining floor sum over $X^{1/4}$ to approximately $\sqrt X$.

[The analytic third problem](ZETA.md) extends the same one-sided grid and fixed-allowance equivalence to the zeta mean-square error using two cited estimates. It connects the concurrent [return-grid note](../../../research/torus-hardy-grid.md) and the [geodesic variance convention](../../../research/torus-cassidy-constant.md), whose distinct $80.0388716759\ldots$ matches the literal digit prefix. Both conventions agree on the first 25 returns and the minimum of 80 first-harmonic samples.

## Inheritance and checks

The main target is the one-sided Hardy comparison. The arithmetic side calculation keeps the four prime coordinates, and the geometric one keeps height. The closest mechanism is the [two-switch rooted cycle](../../../research/torus-jacobi-tower.md#two-signs-and-three-vertices-after-a-root). The [marked-shell example](../named_shell_hall_pairing_gauss_20261208.md) warns that a good mean over all translations can hide the centered phase. The repaired distinction between a decimal and a unique rule is retained here. The [earlier first-four-prime geometry](../understand_2357_s90bl.out) motivates the choice of motions. The [complete subgroup principle](../../../00-navigation/META-PATTERNS.md#demodulate-then-average-a-complete-subgroup) is used on the four signs. Keeping the height rather than averaging over it first makes the two equators recoverable.

The [sphere check](sphere.out) also gives $2968$ nonzero points at 80. [The branch test](CROSSING.md#what-is-preserved-when-the-coordinates-change) explains the limitation of using that size alone for the Moore problem.

Run from this directory with standard Python 3 and assertions enabled.

```sh
set -eo pipefail
for test in angle mask crossing sphere shells
do
    python3 -B "$test.py" | diff -u "$test.out" -
done
```

The interval, floor-sum, lattice and finite identity checks are exact. The final derivative samples in `sphere.py` are a floating diagnostic only. The proofs use the displayed identities and estimates, independent of that diagnostic. No priority claim or formal verification is implied.
