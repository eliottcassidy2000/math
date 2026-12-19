# Joint cold certificates for overlapping parallel pre-dyadic observations

In the synthetic cap-two parallel model, condition on the entire dependency interval of the chosen output marks being initially even. Let the initial hot indicators there be iid Bernoulli(θ), with 0<θ<1. At t=L−r with L a power of two and r fixed, each time-t hot indicator H_i is the parity of the translate X^i(1+X)^(L−r) on those inputs. This is the [pre-dyadic clock](https://github.com/eliottcassidy2000/abstract-structures/blob/83c0c2d4536d9b8ea96df13d1eed6d9c267157ae/abstract-concepts/gilbreath-parallel-ring-all-fixed-pre-dyadic-phases.md), now applied to arbitrary fixed named sets of output ports, including gaps, not just the complete run.

For a finite set S of observed indices use f_A(X)=Σ_(i∈A)X^i for A⊆S over F₂. Write ρ=1−2θ, v=2θ(1−θ), and wt for polynomial Hamming weight. Then the exact limiting joint cold probability is
```
2^(−|S|) Σ_{A⊆S : (1+X)^r | f_A} ρ^(2 wt(f_A/(1+X)^r)).
```
Use exponent zero for A empty. The same expression with each summand multiplied by (−1)^(Σ_{i∈A} y_i) gives the limiting probability of any prescribed binary read word y. For two or more possibly overlapping read banks use their set union, retaining the actual marked indices. This is a joint read law conditioned on a common even interval, not a claim that two distinct maximal runs overlap.

## Proof and a finite certificate

For any finite L where the dependency interval is unwrapped, independence of the input bits gives the Walsh expectation for A exactly as ρ^wt(f_A(1+X)^(L−r)). If f_A=(1+X)^r g, the stencil is (1+X^L)g; for large L the two copies are disjoint and the Fourier coefficient is exactly ρ^(2 wt(g)). Otherwise divide with remainder f_A=(1+X)^r g+h, 0≠h of degree <r. Fix a power of two b≥r. The stencil for h is
```
h (1+X)^(b−r) · (1+X^L)/(1+X^b).
```
The nonzero block h(1+X)^(b−r) has degree <b and repeats L/b times. Adding the two finite copies of g changes the weight by at most 2 wt(g). Thus its Fourier coefficient decays exponentially in L for the fixed observed set. Fourier inversion gives the joint formula. At any L the same Walsh sum without limit is itself an exact certificate; no assumption about pair independence is required.

## An unresolved port can stay hot after two cold reads

If r is a power of two (including r=1), the r-th difference rule is H_i+H_(i+r)=e_i, where the e_i's are independent Bernoulli(v) endpoint XORs in the limiting bounded window. The initial r marks are jointly fair and independent of the e_i's (equivalently use the Walsh formula). The output splits into r independent stationary two-state chains, one per residue modulo r. For each occupied residue, list the chosen indices in order and let g be each successive gap divided by r. Its contribution to the all-cold probability is
```
(1/2) ∏_g [1+(1−2v)^g]/2.
```
Unoccupied residues contribute one. In particular at r=1, even though H_0=H_2=0, the unobserved H_1 is hot with conditional probability v²/((1−v)²+v²). At θ=1/4, that is 9/34. The two observed zeros do not certify cooling at the intervening port. Conversely, if every marked port in the union is physically read cold, there is no unobserved hot mark in that union. Separate exact cold events must still be combined as joint events, not multiplied as independent probabilities.

At the exact dyadic phase r=0 and bounded offsets, all endpoints are disjoint and the cold probability is (1−v)^|S|. For arbitrary finite dyadic offsets, if opposite endpoints coincide, form the graph of observed XOR edges i↔i+L. Each nontrivial connected component is a path in the unwrapped model, and its contribution is θ^|V|+(1−θ)^|V| because all its input bits must agree. This describes shared input endpoints directly and also works when intervals are not close enough for the bounded-offset asymptotic.

Exact-polynomial checks used r=0,…,4 and observed sets {0,2}, {0,1,2}, {0,2,5}, {0,1,4,5} at L=64, θ=1/4. For r=1 the two cold endpoints had probability 17/64; all three cold had 25/128, giving the stated conditional gap. The conceptual transfer is from the [shared-witness archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) (retain one input bank), [exact vs noisy reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) (a read bank need not observe every port), and [named local updates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) (translate the actual stencil). No transfer to the consecutive-prime entrance law is proved.
