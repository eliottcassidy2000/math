# Five distinct odd-index tetrahedra for almost all targets

This is a density-one substitute, not a proof of Pollock's universal conjecture. Write T_j=j(j+1)(j+2)/6. For every ε>0 and sufficiently large X, all but O_ε(X^(47/48+ε)) integers N≤X are sums of **five distinct positive odd-index T_j**. The symmetry restriction is literal: on this parity sheet T_(2x−1)=(4x³−x)/3, and the resulting numerator has derivative odd at every binary address. The Petersen/Clebsch charts repackage centered representations; the proof below moves beyond their fixed-index-sum restriction.

## Local factors of the selected solid parity

Put g(x)=4x³−x and K=3N. For q≥1 let S(q,a)=Σ_(x mod q) e(ag(x)/q), where e(t)=exp(2πit), and
```
A_q(K)=q^(−5) sum_(a mod q, (a,q)=1) S(q,a)^5 e(−aK/q).
```
These coefficients are multiplicative by CRT. At p≥5 use the classical [additive Weil bound, stated in this finite-field paper](https://www.math.uci.edu/~dwan/IndexChar.pdf), giving |S(p,a)|≤2√p. For k≥2 split x=u+p^ceil(k/2)v; summation over v vanishes unless g'(u)=12u²−1≡0 mod p^floor(k/2). For p≥5 this derivative has at most two roots modulo any p power because each root mod p is simple. Thus |S(p^k,a)|≤2p^ceil(k/2). At 2 and 3 the derivative is always a unit, so S(p^k,a)=0 for k≥2. At k=1, g mod 2 is bijective and g mod 3 is identically zero. For p≥5 the estimates imply
```
sum_(k≥1) p^(k/8)|A_(p^k)(K)| ≪ p^(−11/8);
```
indeed k=1 gives exponent −11/8, k=3 gives −13/8, and all further powers sum geometrically. Hence Σ_q q^(1/8)|A_q(K)| is uniformly bounded and the singular series has a uniformly O(Q^(−1/8)) tail.

The p factor is the limit of p^(−4k) times the number of solutions of Σg(x_i)=K mod p^k, by orthogonality. At 2 and 3 these factors are 1 and 3 for K=3N. At p≥5 the image of g has size at least ceil(p/3); by Cauchy–Davenport its fourfold sum equals F_p. Choose x_1=0 and the other four to give K mod p; the derivative in x_1 is −1, so for every lift of the other four variables one can lift x_1. Thus this factor is at least p^(−4). At large p it is 1+O(p^(−3/2)), uniformly in K, from the same complete sums. The absolutely convergent Euler product is bounded below by a positive constant independent of N.

## Positive representations, with a power-saving exceptional set

It suffices to treat N∈[Y,2Y]. Set P=ceil((3Y)^(1/3)), Q=P^(1/8),
```
F(α)=sum_(1≤x≤P) e(αg(x)).
```
The representation count is the K-th Fourier coefficient of F^5. Use major arcs |α−a/q|≤QP^(−3) at reduced q≤Q, in the unit torus; they are disjoint for large P. On a major arc α=a/q+β, splitting the sum into residue classes and comparing each arithmetic progression to an integral gives
```
F(α) = q^(−1)S(q,a) v(β) + O(Q²),
v(β)=int_0^P e(4βt³) dt.
```
The progression error is O(q(1+|β|P³)); replacing g(t) by 4t³ in the integral costs O(|β|P²) and does not affect this bound. The total arc measure is O(Q³P^(−3)), so replacing F^5 in the major integrals costs O(P Q^5)=o(P²). The main expression is the product of the truncated series and the truncated integral. The series tail was bounded above. The cubic phase integral satisfies |v(β)|≪P(1+|β|P³)^(−1/3) (rescale and integrate by parts beyond unit cube-root phase), so the absolute integral tail is O(P²Q^(−2/3)). The full singular integral is P² times the density at K/P³ of the sum of five independent values 4U³ with U uniform on [0,1]. That density is continuous and uniformly positive on a compact interval containing [1,2]: each t near that interval has interior choices of five positive summands near t/5. Thus the major arcs give ≫P², uniformly over the target interval.

For the minor arcs apply [Weyl's inequality and Hua's eighth-moment bound](https://assets.cambridge.org/97805216/05830/excerpt/9780521605830_excerpt.pdf) in the usual polynomial form. In Dirichlet approximation for the leading coefficient 4α, use denominator bound floor(P³/Q) and note that a reduced denominator q≤Q/4 would place α in one of the major arcs (after dividing by four and choosing the integer lift). Thus on the minor arcs Q/4<q≤P³/Q, up to harmless rounding, and
```
sup_minor |F| ≪_ε P^(1+ε) Q^(−1/4),
int_0^1 |F|^8 ≪_ε P^(5+ε).
```
Consequently the sum of squares of the minor Fourier coefficients is ≪_ε P^(7+ε)Q^(−1/2), by Bessel's inequality. Only O_ε(P^(3+ε)Q^(−1/2)) targets can have a minor coefficient large enough to reduce their total count below a fixed positive multiple of P². This is O_ε(Y^(47/48+ε)) after relabelling ε.

There are only O(P⁴) ordered index tuples with a repeated index across all targets, so at most O(P²) further targets with ≫P² total representations can fail to have a distinct-index representation. All x≥1 give positive odd-index T_(2x−1), including T_1=1. Dyadic summation proves the claim. This does not exclude individual exceptional targets.

## How the views fit

The [Petersen/Clebsch cancellation planes](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/05-knowledge/results/pollock_zero_cube_clebsch_rational_lines_20261210.md) explain why reflection pairing alone leaves thin norm families. The [adjacent-center local gate](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/05-knowledge/results/pollock_independent_adjacent_centers_exact_local_gate_20261211.md) eliminates congruence obstructions in its own chart, but local existence does not give a uniform positive representation. The [pinned-prime residue threshold](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/05-knowledge/results/shannon_pollock_pinned_prime_residue_threshold_20261210.md) estimates a different distribution inside one fixed-index-sum chart. Here the parity selection is retained and the fixed-sum constraint is released, allowing global analytic control in mean square. No claim of novelty for the underlying circle-method principle is made.
