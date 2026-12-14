# Near-sharp cyclic stopping precision extends to noncyclic abelian clocks

Let the wild p-primary group have order p^k and exponent D=p^s, and let the tame factor have any unramified coefficient ring O. A finite solution of σ(U)=U^p whose augmentation is zero modulo p has **zero seed** once the comparison holds modulo p^r at the following sufficient exponents:
```
odd p, s≥2:     r = D(k+1−s);
p=2, s≥3:       r = D(k+3/2−s).
```
Here σ is coefficient Frobenius and multiplication by p on the wild group. This improves the [general conductor-trace bound](https://github.com/eliottcassidy2000/math/blob/cd4fc7dae62863a176dbf7282514c9e215cca27e/research/rule90_abelian_clock_conductor_trace_precision_20261214.md) in these ranges. In the cyclic case it gives Hadamard’s [D+1 and 3D/2+1](https://github.com/eliottcassidy2000/math/blob/33bca51beb92c42713e05cc3583259f3f5877f7a/research/rule90_near_sharp_zero_clock_recognition_primitive_valuation_descent_20261214.md), also [independently proved for binary clocks by Shannon](https://github.com/eliottcassidy2000/math/blob/75d5e442923e9cb8bee3cff3fe97f1fec8a13d88/research/rule90_binary_clock_zero_branch_three_halves_upper_bound_20261214.md). The argument below corrects one radical exactly by a convergent binomial series; it applies unchanged on the separate character chains of noncyclic clocks. The last digit can be saved by the augmentation-ideal argument, as in the [cyclic boundary improvements](https://github.com/eliottcassidy2000/math/blob/1f9377378d01c1811829e991c85cddffa717e7ce/research/rule90_binary_zero_clock_three_halves_stopping_bound_20261214.md). Examples: C₂₇×C₃ needs at most 54 zero-branch digits instead of 67, and C₈×C₂ at most 20 instead of 23. The smallest stopping exponents are not asserted. This is the zero-augmentation branch, to be paired with the separate unit recognition result.

**Filtered version.** To force divisibility by p^e of the retained lift, for any e≥1, take r=D(k+e−s) at odd p or r=D(k+e+1/2−s) at 2. In the proof use N=k+e−s and require trace valuation k+e before division by |G|. The inequalities use only N≥1. This extends [the cyclic filtered conductor bound](https://github.com/eliottcassidy2000/math/blob/6ed1967d72910a2384b1cccccd87fc3b7663f2e5/research/rule90_terminal_conductor_boundary_every_prime_filtered_precision_20261214.md).

## 1. A trace step uses the conductor, not just the group size

Write K for the fraction field and L_b=K(ζ_(p^b)). If y_χ is the evaluation at a character of order p^b, repeated application of the congruence gives
```
y_χ^(p^j) ≡ φ^j(y_(p^j χ)) mod p^r,   j≤b.
```
On the cyclotomic extension φ here acts on the unramified coefficients and fixes the chosen cyclotomic roots. The augmentation congruence forces v_p(y_0)≥r because its valuation is positive and otherwise the two terms have distinct valuations. Thus v_p(y_χ)≥r/p^b. For strictness, subtract the augmentation from U (a change divisible by p^r), making it zero integrally without changing the modular solution. If I is the augmentation ideal, the new defect lies in p^r I: it is divisible by p^r and has exactly zero augmentation. Since σ preserves I and the difference of two powers is a multiple of the difference, every iterate σ^j(U)−U^(p^j) still lies in p^r I. Evaluation at a character of order p^b sends every generator g−1 of I to a multiple of ζ_(p^b)−1. At j=b the first term has exactly zero value, so in fact v_p(y_χ)>r/p^b. This strictness is used at the top conductor.

For an integer n≥0, any z∈L_b with v_p(z)≥n+1/(p−1) has trace into p^(n+b)O. Indeed, with π=ζ_(p^b)−1, z lies in p^n π^(p^(b−1))O_(L_b) by Eisenstein ramification. Modulo p, the remaining power of π equals ζ_(p^b)^(p^(b−1))−1. On the integral powers basis, the trace is the Ramanujan sum at conductor p^b, always divisible by p^(b−1). The two powers in each difference after multiplication by ζ^(p^(b−1))−1 have traces congruent mod p^b: both are zero modulo p^b if their exponents are not multiples of p^(b−1), and both are −p^(b−1) modulo p^b otherwise. The p-error also traces into p^bO. This proves the claim, also after multiplying z by a root of unity.

Put N=k+1−s. For b=s−t<s with t≥1, the direct iterate estimate at the asserted r implies v_p(y_χ)≥N+t+1/(p−1): for odd p use p^t N≥N+t+1/(p−1), and at 2 use 2^t(N+1/2)≥N+t+1. Thus every trace at lower conductor is divisible by p^(k+1); this includes the trivial character. For a highest-conductor character it remains to prove v_p(y_χ)≥N+1/(p−1).

## 2. Correct the top value to an exact relative radical

Suppose the remaining inequality fails at a character of order p^s, and write y=y_χ, v=v_p(y)<N+1/(p−1). Let t₀=1 at odd p and t₀=2 at p=2, and m=p^(s−t₀). The iterate comparison says y^m≡w mod p^r for w∈L_(t₀), namely the corresponding lower evaluation with its unramified coefficient twist. Moreover
```
v_p(w/y^m−1) ≥ r−mv > (s−t₀)+1/(p−1).
```
For odd p this follows already from r−mv>DN−(D/p)(N+1/(p−1)); at 2 use r−mv>D(N+1/2)−(D/4)(N+1). In the stated s-ranges the right-hand sides exceed the required bounds even at N=1, and grow with N.

Therefore (w/y^m)^(1/m) is a unit of L_s defined by the binomial series: the j-th binomial coefficient of exponent 1/m loses at most j v_p(m)+v_p(j!) digits, so the displayed strict inequality gives convergence, and the ordinary formal power identity verifies the m-th power. Its product with y, say y', satisfies (y')^m=w exactly and has valuation v.

The relative cyclotomic extension L_s/L_(t₀) is cyclic of order m. A generator sends ζ_(p^s) to ζ_(p^s)^(1+p) at odd p or ζ_(2^s)^5 at 2, so its ratio on ζ_(p^s) is a primitive m-th root. Its ratio on y' is also an m-th root because the m-th power is fixed. Divide y' by a suitable power of ζ_(p^s) to make it fixed by that generator. The resulting element of L_(t₀) has the same valuation. This quantizes v into (1/(p−1))Z at odd p and (1/2)Z at 2.

At odd p the bound v≥r/D>N and this quantization force v≥N+1/(p−1); at 2 they force v≥N+1. Both contradict the assumed failure. Group inverse Fourier now groups all characters into conductor traces; each term is divisible by p^(k+1) as above. Dividing by |G|=p^k leaves zero seed. No common rational or global arithmetic descent is asserted.

The test is guided by the [marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) (divide only after the conductor sums gain digits), the [ramified Frobenius comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) (retain the nearby exact radical), and [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) (wild order sets the Fourier denominator, while wild exponent sets the return time).
