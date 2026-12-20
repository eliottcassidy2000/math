# Quartic palette orbits form a norm-one line modulo inversion

[Euclid's central-bank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/ec210e56a0d2379f33e22da31523a3ec188c6b81/abstract-concepts/palette-pfaffian-all-central-banks-sharp-threshold.md) reduces the degree-four inverse problem to the joint fractional-linear and Frobenius orbit of a point. This gives an exact census and an explicit orbit label for every odd p. It is the unmarked all-pass classification; [Riemann's named Fourier probes](https://github.com/eliottcassidy2000/math/blob/fcea806018a1573aa7d07b9c4faa22a955163a55/research/riemann-palette-pfaffian-full-bank-information-threshold.md) keep more information.

Let θ have degree four over F_p and write (a,b,c,d)=(θ,θ^p,θ^(p²),θ^(p³)). Use the cross ratio
\[
\lambda=\frac{(a-c)(b-d)}{(a-d)(b-c)},\qquad u=\lambda-1 .
\]
The fractional-linear orbit is labeled exactly by u in
\[
\{u\in\mathbb F_{p^2}^{\times}:u^{p+1}=1\}\setminus\{-1\}.
\]
Passing also to Frobenius identifies u with u⁻¹. Thus \(u+u^{-1}\in\mathbb F_p\) is a complete single-scalar label for the joint orbit, and there are **(p+1)/2** types. An explicit label list is 2 together with the t∈F_p such that t²−4 is nonsquare. The excluded trace −2 corresponds to u=−1.

**Proof.** Cyclic rotation of the four arguments takes λ to λ/(λ−1); check it after moving the first three points to (∞,0,1), when the fourth point is λ. Frobenius is exactly that rotation on this ordered quadruple, so u^p=u⁻¹. Distinct conjugates rule out λ=0,1,∞. Equal cross ratios for θ and θ′ give a unique projective map T between the ordered quadruples. Its Frobenius conjugate agrees with T on three points, because both send b,c,d to b′,c′,d′. Thus T is defined over F_p. Conversely rational projective maps preserve the cross ratio. The rational action is free on degree-four points: a nonidentity map fixing θ would give a polynomial of degree at most two for θ. There are p⁴−p² degree-four points and p(p²−1) elements in PGL₂(F_p), hence p rational orbits. The norm-one label set also has p elements, proving surjectivity without choosing any quartic polynomials. Inversion has just one fixed point in that set, u=1. The trace labels follow by splitting X²−tX+1: except for the two double roots ±1, a split polynomial gives roots in F_p, which cannot have norm one unless they are ±1; an irreducible one yields a pair exchanged by Frobenius whose product is one.

## One exceptional return coefficient

The exceptional trace 2 is the only rational orbit containing all four Frobenius conjugates. Every other rational orbit contains just two (θ and θ^(p²)); its partner contains the two odd iterates. Therefore at the eight-generator threshold a single detecting relation plane contributes **4(p−1)** ordered bases in the exceptional class and **2(p−1)** in all others. The all-pass gap against a higher-degree palette has twice the common per-plane coefficient at the exceptional label.

For example at p=3 the labels are 2 and 0; at p=5 they are 2 and ±1. Both cases have exactly one marked exceptional class. The involution behind the count is the half-turn of the ordered four points, not a choice of branch of the local Pfaffian.

The archive's [quartic tournament switching](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/05-knowledge/results/ramanujan_schanuel_prime_phases_quartic_tournament_switching_20261212.md) and [Weil boundary Pfaffians](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/05-knowledge/results/tournament_weil_boundary_pfaffians_20261209/README.md) supply related four-slot and alternating-form viewpoints; neither is needed as an assumption in the census. This is finite palette reconstruction, not a result on prime adjacency or on absolute shtukas.
