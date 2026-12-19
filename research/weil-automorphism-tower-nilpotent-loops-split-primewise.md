# Nilpotent automorphism-type loops split prime by prime

Suppose a finite sequence of group isomorphism types is cyclic under G↦Aut(G), and at least one phase is nilpotent. Then every phase is nilpotent, the set of Sylow primes is constant, and there is **no flow of prime factors between Sylow components**. For each occurring p, the p-Sylow factors form their own automorphism-type loop of p-groups. Every odd-p factor is nonabelian at every phase. In particular, a finite automorphism-type loop containing an abelian phase must consist entirely of 2-groups (allowing the trivial loop).

This is an obstruction for the proposed Collatz dictionary: one cannot implement changing prime support, or transfer information between coprime Sylow factors, on a nilpotent looping carrier. It neither constructs nor excludes all nonconstant loops.

## Local result on nilpotent automorphism groups

Let P be a finite p-group and assume Aut(P) is nilpotent. If α has prime order q≠p, nilpotence implies that it centralizes the p-subgroup Inn(P), so α induces the identity on P/Z(P). In fact any nontrivial such α must be fixed-point-free on P, and P must be abelian.

Here are details. For each central coset gZ(P), α acts on its p-power number of points with orbits of sizes 1 and q. Since q does not divide its size, it contains a fixed point. Thus P=C_P(α)Z(P); the elementary coset argument is the same one used for [coprime actions in Aschbacher–Kessar–Oliver](https://doi.org/10.1017/CBO9781139003841.006). On the abelian p-group Z(P) write M=(α−1)Z(P). The averaging projection 1/q times (1+α+⋯+α^(q−1)) splits Z(P)=C_Z(α)×M. Indeed its kernel is the image of α−1, using the polynomial identity that q−(1+⋯+T^(q−1)) is divisible by T−1. Consequently P=C_P(α)×M; M is nonzero and has no nontrivial fixed points.

If C_P(α) were nontrivial, it would have a quotient C_p. Choose a nonzero homomorphism φ:C_P(α)→Ω₁(M) using that quotient. The shear (d,m)↦(d,m+φ(d)) has order p. It does not commute with α, which is trivial on its source but has no fixed point on its nonzero image. This contradicts nilpotence of Aut(P). Hence C_P(α)=1, proving the assertion.

It follows that:
* If P is nonabelian, Aut(P) is a p-group, by Cauchy's theorem.
* If p is odd and P is abelian noncyclic, inverting one cyclic direct factor while fixing the others contradicts the assertion. Thus the only nontrivial abelian possibility is cyclic, for which |Aut(C_(p^e))|=p^(e−1)(p−1).
* If p=2 and P is abelian, repeated cyclic factors of equal order cannot occur. On two equal factors the integral matrix with characteristic polynomial X²+X+1 gives an order-three automorphism. If any other summand remains, this automorphism has nontrivial fixed points. If those two factors constitute the whole group, reduction modulo 2 gives a quotient GL₂(F₂)≅S₃, not nilpotent. Conversely, distinct exponents give a 2-group of automorphisms: acting on P/2P gives a triangular matrix with diagonal 1, and its kernel is a 2-group. For the latter, filter the kernel by congruence to identity modulo 2^iP; each quotient is elementary abelian by multiplying automorphisms of the form identity plus a map into 2^iP.

## From local to cyclic

The inner-automorphism map gives the hypercentral quotient injection of the [earlier loop obstruction](https://github.com/eliottcassidy2000/math/blob/ad4a33de3415e9fe1530cc933ff48c0c47592ee0/research/weil-collatz-automorphism-tower-radical-loop-obstructions.md). Hypercenter equals the whole group at the nilpotent phase, and the quotient orders can only increase, hence every phase is nilpotent.

Automorphisms of a finite nilpotent group split across its characteristic Sylow factors. Every Aut(P) is itself nilpotent here. By the local result, the only possible prime transfer is from a cyclic odd p-Sylow to a smaller prime dividing p−1. Take the largest prime occurring anywhere in the loop. It cannot disappear at a phase, since smaller primes cannot regenerate it. If its Sylow is cyclic at any phase, its own p-part thereafter follows C_(p^e)→C_(p^(e−1)) and eventually disappears, a contradiction. So it is nonabelian in every phase and contributes no lower primes. Descending inductively through the remaining odd primes gives the same conclusion for each. Finally the 2-Sylow cannot exchange any prime factors with other components either. This proves the splitting and the claim on abelian phases.
