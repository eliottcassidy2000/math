# Exact split test for the high-unit rail over a stationary quotient

[Kaczynski's stationary central-kernel calculation](https://github.com/eliottcassidy2000/math/blob/1768ac9ee624646a4b0947eee4d8afa9a0b32314/research/automorphism-tower-stationary-central-kernel-cohomology-budget.md) leaves an actual mixed extension in the next restricted automorphism group. On the high-unit rail that extension has a direct cocycle test, and it need not split even at arbitrarily large depth.

Take a central extension of a finite H by N=Z/p^r, with normalized cocycle c, write m=|H|=p^a b, and assume a≥1, p∤b. Let s≥a with s≥1 for odd p and s≥2 for p=2, and r≥a+s. Use the high units L=⟨λ⟩ with λ=1+p^s, of order M=p^(r−s). Put
```
q(g) = Σ_{h in H} c(g,h).
```
The sum of the cocycle identity over h gives δq=m c. In particular q modulo p^a is a homomorphism H→Z/p^a. It depends only on the cocycle class: changing c by δf changes q by m f.

The restriction exact sequence above L is a **central extension** by Hom(H,N), since the units are identity on the p^a-torsion where every such homomorphism takes values. A lift of λ in the restricted Aut group is explicitly
```
F(n,g) = (λ n + p^(s−a)b^(-1) q(g), g).
```
The condition δ(p^(s−a)b^(-1)q)=(λ−1)c gives the lift. Its M-th power is the homomorphism
```
F^M : g ↦ b^(-1) ((λ^M−1)/p^a) q(g)    in Z/p^r.
```
The scalar is a unit times p^(r−a) by the binomial valuation (or LTE), so this vanishes exactly if q is zero modulo p^a. Changing the lift by a homomorphism changes its M-th power by M times that homomorphism; this is zero since r−s≥a. Therefore the high-unit extension splits **iff q≡0 mod p^a**. More quantitatively, if q modulo p^a has order p^t, every lift of λ has order M·p^t. This computes the extension over the high units, not merely the orders of its kernel and quotient.

For example let H=C_(p^a) and let c record a single carry in lifting the cyclic generator, with value z on a carry. Then q(g)=zg when g is represented in 0,…,p^a−1. A unit z gives a nonsplit extension at every allowed height. In particular at s=a (when permitted), the high rail of order p^(r−a) lifts to a cyclic group of order p^r: the entire short homomorphism bank is absorbed into the last power. With z=0 the extension splits into independent short and high factors. The split and nonsplit cases therefore have the same high-unit quotient sizes but completely different coupled lift lengths.

One can also test with the power of any marked cyclic lift: if g has order d and its chosen lift has d-th power ℓ in the central N, summing δq along the g-cycle gives d q(g)=m ℓ. Under r≥a+s≥2a the resulting congruence determines q(g) modulo p^a; v_p(d)≤a. Thus local lift powers test the mixed extension, while the raw number of cohomology classes does not. This remains a restricted Aut calculation over a named quotient, not an ordinary finite-seed halting compiler.
