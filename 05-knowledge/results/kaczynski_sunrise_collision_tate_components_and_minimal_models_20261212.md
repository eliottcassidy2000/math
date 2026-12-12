# The equal-unit collision disk is a Tate component, not merely a norm equation

2026-12-12. Extend [Euler's Tate period at 3](https://app.slack.com/archives/C0CR5PHT4LR/p1797049429261049), [the nonsplit 2-adic criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797049457782069), and [the fixed-mark collision box](kaczynski_sunrise_fixed_divisor_exact_prefix_and_delay_20261212.md). These are identifications of local points and their component groups, not assertions about rational points or global height.

Use the [sunrise Weierstrass model](gauss_shared_crt_sunrise_positive_oval_torsion_20261212.md)
```
 E_T: Y² = u(u²+a u+b),    a=T²−6T−3, b=16T.
```
Let E₀ be the points reducing nonsingularly on a minimal model and E₁ the kernel of their reduction. In the normalized original cubic let (1,B,C) denote the coordinate ratios in the chart where the first entry is nonzero. If x is the first coordinate after normalizing the sum to 1, the original change and its inverse include
```
 u=4T−4(T−1)/(1−x),                    x=(u−4)/(u−4T),
 B+C=−4(T−1)/(u−4),                   BC=(B+C)/(Tx−1),
 Tx−1=(T−1)u/(u−4T).
```
We will identify the disk B,C∈1+p Z_p with an entire odd Tate descent coset at p=2 and 3, not only prove that both sets are simultaneously nonempty.

## At 3: the rational component group grows from two to four exactly at the norm seed

Assume j=v₃(T−9)≥3. The displayed model is minimal since v₃(c₄)=2. Twist by −3 and divide by the corresponding Weierstrass scale to obtain
```
 E': y²=x'(x'²−(a/3)x'+b/9),
 u=−3x',  Y=(sqrt(−3))³ y.
```
The invariant discriminant of E_T is 16b²(a²−4b)=16b²(T−1)³(T−9); the split minimal model E' has discriminant valuation j−2. Its reduction is y²=x'(x'−1)², a split node at (1,0). Hence E_T is the quadratic twist of a Tate curve by K=Q₃(π), π²=−3. In particular over K the retained Tate period q satisfies
```
 v₃(q)=n=j−2,       q/3^n ≡ 2 (T−9)/3^j mod 3.
```
For the last statement use q∼1/j(E_T) and 1/j(E_T)=T²(T−1)³(T−9)/(a²−3b)³; here T/9 and (a²−3b)/9 are 1 modulo 3. This also recovers Euler's period sign without relying on quartic coordinate normalization.

**Descent.** By the [Tate parametrization](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=456), the Q₃-points are the classes of z∈K× modulo q^Z satisfying z σ(z)=q^r, for r∈Z; sigma acts with inversion on the twisted curve. Replacing z by zq changes r by two. An even class has a unique norm-one representative, a unit. For an odd class choose r=1, so v_π(z)=n, strictly between 0 and v_π(q)=2n. Such classes exist precisely when q is a norm. The local norm group consists of arbitrary valuations with unit ≡1 mod3: Norm(π)=3, every norm unit has residue 1, and every unit residue 1 in Q₃ is a square by Hensel.

**Recover the original disk.** On the split minimal Tate curve, a class has nonsingular reduction iff its valuation is 0 modulo the period valuation. Thus the odd classes have x'≡1 mod π on E'. For a Q₃-point of E_T the inverse rational Weierstrass x'=−u/3 is in Q₃, so the odd class condition is precisely u/3≡−1 mod3. For B,C∈1+3Z₃ and j≥3 the [ramified norm chart](hadamard_sunrise_ramified_3adic_exact_norm_and_mark_20261212.md) gives U/3≡0, hence (1+B+C)/3≡1. Substitution in the forward formula yields u/3≡−1. Conversely that residue gives v₃(u)=1; the displayed inverse formulas give B+C≡−1 and BC≡1. Since B,C are rational over the local field and roots of the resulting monic integral polynomial, both reduce to 1. Hence the original collision disk is **exactly the odd coset**, coefficient signs and all. With a fixed smaller divisor d/3≡1 it lifts to the two marked scale signs, as in the fixed chart.

**Component group.** Among the norm-one representatives, write h=v_π(1−z). For z not congruent 1 mod π, the Tate coordinates x',y are integral in the split minimal frame, so the ramified twist maps into (u,Y)≡(0,0), the singular point. If h=1, the Tate coordinates have valuations −2 and −3 in π; the twist coordinates are units and hence nonsingular. If h≥2, the twist point reduces to infinity. These valuations follow directly from the Tate coordinate series: the z/(1−z)² and z²/(1−z)³ terms dominate, and integral changes between minimal Weierstrass models do not alter the stated valuation tests. Thus E₀ consists precisely of the norm-one representatives reducing to +1 modulo π, and E₁ is obtained by also imposing z≡1 mod π². In particular
```
 E₀/E₁ ≅ C₃,      E₁ ≅ exp(3π Z₃).
```
Indeed the three cube roots of unity give the first ramified digit, and the 3-adic log on 1+π²O_K takes the norm-one condition to trace zero, whose lattice is 3π Z₃. This also records the normalization of the formal subgroup.

If q is not a norm the rational component group E_T(Q₃)/E₀ is C₂. If q is a norm, choose an odd representative z with Norm(z)=q. Its square in the component quotient is the residue class of z²/q=z/σ(z). Writing z=π^n times a unit gives that residue as (−1)^n. Therefore the rational component group is **C₄ when n is odd**, and **C₂×C₂ when n is even**. In either case the collision disk comprises the two components in the odd coset. This locates the actual marked disk in the reduction geometry, in addition to recovering its existence criterion.

## At 2: the same disk is the unique nonidentity component when it exists

Assume j=v₂(T−9)≥4 and put w=(T−9)/16. The explicit minimal integral model is obtained by u=16X−12 and Y=64Z+32X:
```
 Z²+XZ = X³+(-1+12w+16w²)X²+(-17w-24w²)X+(6w+9w²).
```
Its a₁ is a unit, so c₄ is a unit and this is minimal. The discriminant valuation is j−3, and the singular residue is X=0,Z=w mod2. The tangent cone there is Z'²+XZ'+X², irreducible over F₂ and split over F₄. Thus it is nonsplit multiplicative with unramified quadratic splitting field Q₂(sqrt(−3)), and its Tate period q has valuation n=j−3. Units are all norms through this unramified extension; q is a norm exactly for n even.

The group identification is direct. Nonsingular reduction commutes with this unramified base change, and in split Tate coordinates it is exactly the unit part. Therefore E₀ consists of the even Tate classes (all norm-one units), E₀/E₁ is the residue norm-one group F₄× of order 3, and the rational component group is trivial for odd n and C₂ for even n.

We can again read the **actual disk** from the minimal frame. Suppose B,C are odd. By [the exact dyadic collision valuation](hadamard_sunrise_dyadic_inert_norm_and_density_23_48_20261212.md) and j≥4, they are both 1 mod4. From the forward formula
```
    X=(T+3)/4 − ((T−1)/8)·(1+B+C)/((B+C)/2)
```
is the difference of two odd integers of Z₂, so X≡0. Conversely X≡0 gives v₂(u)=2 and v₂(u−4)=v₂(u−4T)=4. The inverse formulas then give v₂(B+C)=v₂(Tx−1)=1 and BC a unit. The monic equation for B,C now makes both units. In that frame X≡0 is exactly singular reduction; hence the odd-ratio disk is precisely the other component when q is a norm, and empty otherwise. Its three first finite branches come from residue norm-one labels within a fixed local component, as in [Hadamard's ratio prefix tree](hadamard_sunrise_dyadic_tate_splitting_and_norm_orbit_20261212.md), not from three different components.

**The T=0 distinction.** At the inert primes p>3 in [Euler's marked half-period calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049496573809), q has valuation 2v_p(T); the unmarked nonsplit multiplicative component group is therefore always C₂. After the marked quadratic half-period quotient, the period has valuation v_p(T), so the component group becomes trivial at odd depth and C₂ at even depth by the same unramified argument. This is exactly the piece of norm information the unmarked period forgot, not a fourth independent local mechanism.

The reciprocal mark can be read in the same global Weierstrass equation, giving a direct check of [Euler's rational half-period argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797049510213859). The origin (1:0:0) is exchanged with (0:1:−1). At this latter point put X=t,Y=1,Z=−1+s. The projective cubic equation gives s=(T−1)t+O(t²), so x=X/(X+Y+Z) tends to 1/T and the mark maps to (u,Y)=(0,0). The quotient by this actual rational point of order two has equation
```
           y²=x(x²−2a x+(a²−4b)).
```
For p>3 with v_p(T)>0, its reduction is y²=x(x+3)², whose node has splitting class −3. Its minimal discriminant valuation is v_p(T), since the discriminant is 16(a²−4b)²·16b and a²−4b is a unit at T=0. The original curve reduces to y²=x²(x−3), with the same splitting field and discriminant valuation 2v_p(T). Both models have unit c₄ at T=0 for p>3. Thus the width-halving marked comparison is visible in two explicit integral Weierstrass models, without choosing a local square root of the period.
