# Selector cores with arbitrarily late first distinguishing clique count

The [finite clique-readout ladder](https://github.com/eliottcassidy2000/math/blob/64cad8b2f313fbbc01e0b213aaf28999e5819c7d/research/gilbreath-finite-selector-clique-readout-ladder.md) uses the 4×4 rook graph A and Shrikhande graph B. Both have 16 vertices, degree 6, and 32 triangles. The rook graph has eight 4-cliques, Shrikhande none (its neighborhoods induce six-cycles); neither has larger cliques. Direct enumeration gives P_A−P_B=8z^4 for the clique polynomials P_G(z)=Σ_j c_j(G)z^j, with c_0=1.

For each binary word of length t, completely join t blocks, using A on 0 and B on 1. Let G_even and G_odd be disjoint unions of those joins over their respective word parities. Both have K=16t·2^(t−1) vertices and degree 16t−10. Clique polynomials multiply under complete join, and the nonconstant terms add under disjoint union. The equal component counts cancel the constant adjustment. Consequently

    P_even−P_odd=(P_A−P_B)^t=8^t z^(4t).

For r uniform omissions out of N physical reads (N−K sites impose no constraints), the finite difference in rebuild probability is exactly

    8^t C(N−K,r−4t)/C(N,r).

This is positive precisely when 4t≤r≤N−K+4t. There is no bounded global clique order sufficient for all cores. This extends pair- and triangle-order cancellation, not prime adjacency.

Adjoining a common universal vertex makes its designated rooted clique polynomial zP_G, with the first difference at order 4t+1. This concerns one root, not every named neighborhood.

The critical-window effect survives if each vertex is replaced by b mutually compatible replicas, with complete cross-relations exactly at original adjacent pairs. This substitutes (1+z)^b−1 into the polynomials, preserving first order 4t. In the critical regime r,Kb proportional to √N, with rKb/N→μ, omitted core occupancy tends to Poisson(μ); splitting uniformly among the K original names makes these counts independent Poisson(μ/K). Survival checks whether the occupied support is a clique. The positive limiting difference is therefore

    8^t exp(−μ) (exp(μ/K)−1)^(4t).
