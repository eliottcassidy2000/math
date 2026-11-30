# A synchronized mod-48 branch clock, and a Neményi sampling determinant

This builds on the [mod-5 and mod-53 branch obstruction](../hopf_branch_prym_torsion_tiers_20261130/),
the [four-step Collatz word analysis](../collatz_mod12_quadruples_and_divisor_grades_20261126/),
and the [five-stress atlas](../five_stress_connection_atlas_20261112/STRESS.md).
It gives transport rules, not a fourth copy of E₆ or a Collatz theorem
on convergence.

## 1. On the same clock, the collision survives exactly

Use the one-halving convention T(x)=x/2 if even, T(x)=(3x+1)/2 if odd.
A residue modulo 48 supplies the first four parity bits (via mod 16)
and a mod-3 tag. A word w of length four with r odd steps acts as
~~~
                         T^4(x)=(3^r x+B_w)/16.
~~~
This follows by composing its affine branches. If n and m are
congruent modulo lcm(48,5·53)=12720 then they have the same four-step
word and their four-step difference is 3^r(m−n)/16.
In particular it is a multiple of 265, and both p-adic depths
(p=5,53) are unchanged. More sharply, for any prescribed length-L
parity word there is a unique residue mod 2^L inducing it:
at each stage toggling the next input bit toggles the next output
parity because the accumulated numerator slope is odd. Choose n
in that class and m=n+265·2^L. Both then follow exactly the chosen
initial word and after it their difference is 265·3^r, with
valuation exactly one at each prime. This is a constructive way
to produce synchronized candidate pairs, not a test of the
Jacobian at their new branch values.

## 2. Different odd-step valuations give an exact obstruction

For rational projective branch points write P=[u:v], Q=[r:w], using
p-primitive coordinates at the prime in question. An odd-to-odd
Collatz branch with recorded valuation k acts via
~~~
M_k[u:v]=[3u+v:2^k v],              det M_k=3·2^k.
~~~
At 5 and 53 this matrix is a unit on the projective model. If both
branches use the same k, p-adic collision depth is preserved,
including at infinity. It is the **same matrix acting twice**,
not just both maps being individually invertible.

For different clocks the exact determinant identity is
~~~
det(M_k P,M_l Q)=3·2^k(uw−vr)+(2^l−2^k)(3u+v)w.
~~~
Assume P and Q already collide mod p^e. New collision mod p^e
holds iff p^e divides the last product. For e=1 this says:
either k and l agree modulo ord_p(2), or the common residue is
∞ or −1/3. At a finite common residue these exceptional values
mean the image is zero for every denominator clock; at infinity
the two clocks also agree because they both fix it. The orders
are 4 at 5 and 52 at 53. Neither has a further unit power at
p² at that order, so the higher-order periods are
4·5^(e−1) and 52·53^(e−1), by the lifting-the-exponent identity.
The displayed determinant test, with the valuations of the
additional factors retained, covers the higher-order exceptional
case too. Off both exceptional loci, simultaneous level-one
collision survives iff k≡l mod 52.

The accelerated step is **not** determined mod 48 when its
valuation exceeds the supplied bit window. Concrete example:
5 and 12725 are the same modulo 12720 and hence follow the
same first four shortcut steps. But their odd-to-odd output
clocks are 4 and 5, and their outputs are 1 and 1193, distinct
at both primes. This is a literal loss of branch information.

## 3. Tighten the first projective-height bound

Let height of a rational projective point be max(|u|,|v|) in primitive
integral coordinates. The prior necessary congruence 265|det(P,Q)
was enough to rule out simultaneous height ≤11. At height ≤12 the
only distinct pairs meeting it are
~~~
{−12/11,11/12},     {12/11,−11/12}.
~~~
This small primitive-pair census is replayed exactly. Their branch
quadratics are 132s²±23s−132 (up to scale) and the two are exchanged
by s↦−s, an actual symmetry of D. At 13 their complementary
curves have smooth genus-six reduction. The Hasse–Witt matrix
computed from (qD)^6 has det(W−a_13 I)=det(W+a_13 I)=1 in F_13,
where a_13(E₆)=−6. This excludes the E₆ factor for both unit
scalar classes; a ramified scalar is excluded by the same inertia
argument as before. Thus **at least one point of any successful
split branch pair must have height ≥13**. Coincidence mod 265
remains a necessary filter, not sufficient. In particular the
Collatz moves may change the position relative to the fixed D.
If instead one changes coordinates on D as well, that is a
reparameterization, not a new compatible quotient.

## 4. A literal fifth-parameter sampling model

Use the local body-force-free isothermal setting of the
[Neményi atlas](../five_stress_connection_atlas_20261112/STRESS.md).
After dividing the signed deviator by the fixed nonvanishing
(Z')², its real amplitude is
~~~
λ(x,y)=c+b x+d y+a(x²+y²).
~~~
There are four amplitude coefficients plus a hydrostatic
constant; it is invisible to all readings of λ and is recovered
by one pressure observation once λ is known. This is a local
simply connected statement with no prescribed boundary traction.
[Sáenz's broader formulation](https://link.springer.com/article/10.1007/s00707-008-0118-3)
has its own hypotheses and gives a 2–5 parameter result.

For an affine branch pair A,B take four signed amplitude probes
at (A,0),(B,0),(A,1),(A,2). In the column order (1,x,y,x²+y²)
their determinant is exactly 2(B−A). For integral A,B its square
divided by four is the discriminant of (s−A)(s−B).
At an odd prime where A≡B the sample matrix loses exactly one
amplitude direction: the vertical column still supplies three
independent conditions, while the horizontal linear term,
after shifting the origin to A, lies in the kernel. Thus
the branch collision and the modular stress-probe rank drop
are the *same determinant condition* in this chosen chart.
This is algebraic reduction of measurement equations, not a
claim about physical stress over a finite field.

The confluent repair is also exact. Replace the redundant
second observation by the divided difference
~~~
               [λ(B,0)−λ(A,0)]/(B−A).
~~~
The new determinant is 2, independent of the pair; at B=A use
the derivative ∂_xλ(A,0). Three vertical readings, this horizontal
reading, and one pressure measurement recover all five
parameters. Modular reduction of the original samples is
irreversible: implementing the repair needs either greater
precision in their difference or an independent derivative probe.
This is the precise stress counterpart of retaining the extra
Collatz valuation data before advancing the branch pair.

If the *whole four-site configuration* moves by a common real
similarity z↦αz+β, the evaluation determinant scales by α^4:
the polynomial basis transforms with diagonal 1,α,α,α².
Along a common Collatz word α=3^r/2^L is a local unit at both
collision primes, so neither stress-probe defect can change
under that coordinated move. If only the branch sites get
different clocks, the determinant test in §2 tells when the
defect is lost. None of this identifies the five parameters
with Collatz bits, transports the full physical stress tensor
under arbitrary Möbius changes, or asserts that stress directions
alone give five independent readings.

Replay: [check.py](check.py), [receipt](receipt.txt).
