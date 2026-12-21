# Coupled arrivals at a complete simple terminal with cyclic multiplier

This extends [Heraclitus's order-two multiplier classification](https://github.com/eliottcassidy2000/math/blob/b50cd141c7278be1977c1216090895d35055de3f/research/heraclitus-aut-all-complete-simple-terminal-basins-marked-central-product.md#sharp-two-step-limit-for-directly-indecomposable-rudvalis-arrivals). The general marked basin test is assumed from that note. The new claim is: **if the terminal has cyclic Schur multiplier, every directly indecomposable arrival is obtained by gluing one cyclic center to a perfect central cover**. The order of the marker within that cyclic center then gives an exact arithmetic test.

Let S be a complete nonabelian simple terminal with cyclic Schur multiplier. A seed in its basin is G=LU with L perfect, U hypercentral, L/Z(L)≅S, and D=L∩U=Z(L). Its first successor is S×B with B=Aut(U) fixing D pointwise. By the trivial-terminal classification, B must be cyclic. Since Inn(U) embeds in B, U/Z(U) is cyclic and U is abelian. Also D is cyclic, as a quotient of the cyclic multiplier. Write D=⟨x⟩.

## An active primary component cannot have two surviving coordinates

Fix a prime p and decompose U_p into cyclic groups C_(p^e). A factor disjoint from the coordinates of x splits off G, so no zero coordinate is possible in **any** choice of decomposition of this type. In particular a p-component absent from x cannot occur in a directly indecomposable arrival.

For two active coordinates with exponents e_i≤e_j, write their values as unit multiples of p^v_i and p^v_j. If v_i≥v_j, a shear from the larger-exponent summand to the smaller one can cancel the smaller coordinate of x. Indeed reduction to the smaller summand followed by multiplication by a suitable multiple of p^(v_i−v_j) gives the required homomorphism. If the exponents coincide, choose the ordering with the larger valuation first, so repeated exponents are excluded as well. Thus with at least two surviving coordinates we have a pair e_i<e_j and v_i<v_j, in particular v_j≥1.

Now the marked stabilizer has **two different subgroups of order p**. The nonzero shear from the j-th summand to the i-th taking its generator to an element of order p fixes x because its j-coordinate is divisible by p. The unit 1+p^(e_j−1) on the j-th summand also has order p and fixes x, since e_j≥2 and v_j≥1. These automorphisms act differently on coordinates so their order-p subgroups are distinct. This contradicts cyclicity of B. Consequently U_p is cyclic at every prime, and thus U itself is cyclic.

Conversely, take any perfect central cover L with cyclic center D=C_m and glue D to the unique C_m in C_n, where m divides n and the same primes divide m and n. Such a seed is directly indecomposable: in a putative direct product only one factor can map nontrivially onto the simple quotient, and the other is central; since the derived group is L, the other would be a direct summand of C_n disjoint from the factor containing D. A nonzero direct summand of a cyclic p-group is its whole p-component, and each such component meets D. Thus none can split. For m=1 this simply gives L=S and n=1. The exact remaining test is whether
```
ker((Z/n)^× → (Z/m)^×)
```
is cyclic and its ordinary iterated automorphism groups reach 1. The first-hit depth is then one plus its trivial-terminal depth, except for the seed S itself which has depth zero.

## Prime-power marks

For D=C_(p^a)⊂U=C_(p^e), e≥a≥1:
* For p=2 and a=1, only e=1,2 pass, recovering the previously proved depth-two limit.
* For p=2 and a≥2, the marked stabilizer is C_(2^(e−a)), so precisely e=a,a+1,a+2 pass; the deepest case has three steps.
* For odd p the stabilizer is C_(p^(e−a)). For p=3 the ternary countdown makes every e≥a pass, with unbounded first-hit depths. This is **conditional on a terminal having a cover with the indicated odd center**; no such complete simple terminal is asserted here. Even if one exists, each such arrival is coupled for only the first step and the basin remains decidable.

This classifies the directly indecomposable arrivals within the stated cyclic-multiplier hypothesis, not reverse rays with noncyclic multipliers or nonsimple terminal groups.
