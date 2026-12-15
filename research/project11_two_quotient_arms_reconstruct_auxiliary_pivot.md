# Either released Project 11 quotient arm recovers the whole auxiliary pivot

At the actual target the unshifted constant quotient is not the generic field-chosen ratio one usually reads from a unit pivot. The numerator vanishes at both marked points. The **first nonzero coefficient**, after removing this forced vanishing, is the right read. More strongly, the source's upstream degree cap means either quotient packet recovers the entire auxiliary form at the selected prime. Two are needed in general only at the broader division-lemma cap.

## Read the actual source equation

[M34862:39–64](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L39-L64) obtains one field-chosen nonzero homogeneous h of degree δ and uses the target (Y(X+Y))^J with J=2κ+1. [Its two calls at 103–107](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L103-L107) use the same h, with complementary forms Y and X+Y both raised to G=3κ+2. These are the [two identities in M42316](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L99-L139).

Dehomogenize at X=1, t=Y/X. Write
```
h(1,t)=t^v (1+t)^w R(t),   R(0) R(−1) ≠ 0,
J=2κ+1,   G=3κ+2,   L=G−J=κ+1.
```
Here v=ord_0(h), w=ord_(−1)(h), with v+w≤δ≤J. In the two source identities let Q_0,Q_− denote the q₁ polynomial in each arm after dehomogenizing. The target identity at 0 is
```
t^J(1+t)^J = h(1,t) Q_0(t)   mod t^G .
```
In particular Q_0 has order exactly J−v, because G>J and the target's leading coefficient is nonzero. Dividing by t^J and the unit (1+t)^(J−w) gives the packet
```
Q_0(t) / [t^(J−v) (1+t)^(J−w)] = 1/R(t)   mod t^L .
```
At −1 the identical calculation removes (1+t)^(J−w) and the unit t^(J−v) from Q_− and retains 1/R modulo (1+t)^L. Only truncation of units is needed; the quotients need not be exactly divisible by the unit as polynomials. The two orders J−v,J−w are obtained directly from the two marked quotients. In particular a naive constant read can be zero while a nonzero normalizing scalar is present deeper in the *retained* range.

## At the actual source cap one arm is enough

[The upstream hypothesis in M41697:48–50](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M41697.lean#L48-L50) gives δ≤κ, as [Shannon independently noted](https://github.com/eliottcassidy2000/math/blob/db0825b3ee123b233734c3443eed52a6af60bbe4/research/project11_two_quotient_charts_reconstruct_auxiliary_pivot_20261215.md). The Y-arm alone gives v from the location J−v of its first nonzero coefficient. Divide Q_0 by t^(J−v) and the known unit (1+t)^J: the result is the inverse of h(1,t)/t^v modulo t^L. Invert again. The result is the entire polynomial h(1,t)/t^v because its degree is at most δ−v≤κ=L−1. The same holds at the other axis with the roles reversed. If δ and v are fixed, the first δ−v+1 reciprocal coefficients suffice and this read count is tight for arbitrary forms of that degree: perturb the coefficient of t^(δ−v) without changing the preceding unit jet. With δ=v, this simply says the sole scalar cannot be dropped.

## Two arms at the wider formal-division cap

Invert each unit packet and CRT-glue the resulting R residues modulo t^L and (1+t)^L. The two ideals are comaximal in every characteristic since the centers differ by one. The CRT representative of degree <2L must equal R, because
```
deg R ≤ δ−v−w ≤ 2κ+1 = 2L−1.
```
This also yields a complete compatibility test at fixed δ and orders: the glued representative must have degree ≤δ−v−w. With nonzero local heads, that condition is sufficient for a pivot in the two truncation equations, not necessarily in the released upstream submodule hmem. An arbitrary narrower degree cap is exactly the vanishing of the higher coefficients of this Hermite representative. [M58801:14–36](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M58801.lean#L14-L36) then dilates the monomial addresses injectively without changing their coefficients. It therefore does not lose this read or pay for it arithmetically.

At fixed δ, v,w, if one starts from **any** such auxiliary polynomial over the field, these are exactly the truncated packets that its two formal quotient arms produce; adding an allowed tail changes neither. This is a source-level reconstruction, not an identification with the MC3 necklace model. The [joint-height obstruction](https://github.com/eliottcassidy2000/math/blob/c7307f5ec9a910ed8c786d6995fc3a70d8eb9814/research/witt-composite-returns-exact-named-ghost-ambiguity.md) is useful here as a warning that separate local witnesses do not provide the missing joint integral object.

## Even two normalized heads do not bound the joint tail

For κ≥2, consider field-pivots δ=2, v=w=0 with R_p(t)=1+λ_p t(t+1), λ_p=floor(√p) mod p. Both normalized leading coefficients equal 1. At 0 the next coefficient of 1/R_p is −λ_p; at −1, in the variable t+1, it is +λ_p. All formal quotient equations and degree caps hold. But no fixed rational λ=A/B reduces to λ_p at all sufficiently large primes: for large p the nonzero integer B floor(√p)−A has magnitude <p. This lack of a rational lift persists even after any finite exceptional set is removed. It is a countermodel for the two division steps alone, **not** a claim that these arbitrary h satisfy hC or hmem. Thus any joint height bound on these quotient packets has to use the upstream choice of h or a new arithmetic normalization of more than the two leading values.

Reuse: [fixed-prime Hermite puncturing](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) supplies the two-center packet idea; [Ramanujan's joint lattice](https://github.com/eliottcassidy2000/math/blob/d8e619ae33caf1ac14a662ebbff2fd1ddc785683/research/ramanujan_witt_joint_mark_lattice_smith_20261215.md) separates individually free reads from joint conditions; the [constant translation example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a69138f57f8c0a19d1688dac23b9ebbd560e160/sources/project11-roth-constant-translation-fiber-in-terminal-jet-bank.md) explains why it matters to locate the constant in the actual source, rather than in a generic unit model.
