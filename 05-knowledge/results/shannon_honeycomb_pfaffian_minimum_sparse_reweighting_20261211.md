# How many physical star weights must change to repair a honeycomb Pfaffian?

Use the [signed kernel of the three-partition reader](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_honeycomb_pfaffian_three_root_partitions_20261211.md) and the [weighted maximum rank](https://github.com/eliottcassidy2000/math/commit/8474b9150181eaa62b0a1b7d8cbbc87770225b6c). Write K0 for the unweighted skew matrix, rank 2s, and 2R for the optimal weighted rank. Let Delta=R-s. A star weight can be changed independently at each physical location. The least number of changed stars equals the earliest possible nonzero perturbation order of a maximal Pfaffian, and need not equal the naive lower bound Delta.

* If the directional class counts a,b,c are pairwise coprime and their nonconstant kernel groups of dimensions a-1,b-1,c-1 can pair all but at most one mode across different groups, the minimum is **Delta**.
* In a cyclic cover with y and y-x generators, let a=[G:<x>] and m=|<x>|. If m>=3, the minimum is **2 Delta**. This is nontrivial for a>2. No first-order repair is possible, despite the existence of arbitrarily small optimal weight changes.
* More generally put r equal to the maximum half-rank of the restriction of a perturbation to ker K0. At least 2 Delta-r changed stars are necessary.

All attainments above can use strictly positive weights arbitrarily close to 1. This is about repairing the signed reader, not counting unsigned forest optima.

## Exterior-degree obstruction and physical support

Write the skew forms as omega0 and P=sum_i t_i u_i wedge v_i. In a splitting into the unweighted image and kernel, a nonzero term of omega0^(R-j) wedge P^j needs at least 2 Delta kernel degrees: the other component has dimension 2s. If the kernel restriction of P has rank <=2r, at most r of its purely kernel two-forms can occur in a nonzero exterior product. All other factors contribute at most one kernel degree. Thus j+r>=2 Delta; the simpler j>=Delta follows directly from rank.

Every maximal coordinate of the exterior power is multi-affine in the physical perturbations t_i, because (u_i wedge v_i)^2=0. If the first nonzero homogeneous order across all those coordinates is j, one of its size-j monomials survives after restricting to those j stars. Set their changes equal to a sufficiently small positive epsilon: there is only that size-j monomial left at leading order. Conversely any perturbation supported on fewer than j stars gives zero. This identifies exact sparse support with earliest order.

## The uncoupled three-axis first layer

Denote the three character annihilators by A,B,C, of orders a,b,c. On the unweighted kernel, discard the globally constant vector and split into the three nontrivial character sets. A star contributes zero to a within-axis pairing and a nonzero incidence multiplier to each cross-axis entry, multiplied by the Fourier weight at the product of the two characters. If a,b,c are pairwise coprime, every cross-axis product (both factors nontrivial) uniquely determines its two characters and their axes: within a pair the intersection is trivial, and between different pairs the nonshared group has order coprime to the product of the other orders. Thus the off-diagonal entries can be assigned independently over the complex numbers, and the achievable first-layer half-rank is exactly the matching size in the complete tripartite graph,

    r = min(floor((a+b+c-3)/2), a+b+c-3-max(a-1,b-1,c-1)).

The upper bound follows from the exterior matching expansion of any skew minor; a maximum matching attains it. A nonzero polynomial over the complex Fourier coordinates is nonzero on some real physical weights, by complexification. In particular if 2r already fills the kernel up to its necessary one or two permanent zero directions, the degree-Delta maximal exterior term is nonzero, giving the first claim. The [odd-square two-line repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796995567537339) also gives a sparse consequence by the same argument, even though those indices are not pairwise coprime: exactly (3n-3)/2 physical stars can be changed on an odd n-by-n square.

## A one-axis second-order repair

Assume G is cyclic and y,y-x are generators. The only nonconstant kernel modes form A={chi:chi(x)=1}, with the constant mode removed. Hence r=0, and 2 Delta is necessary. For a>2 choose a faithful character tau, and perturb the weights by epsilon(tau+tau^(-1)). The two cosets tau A and tau^(-1) A are distinct because m>=3; both lie entirely in the unweighted nonsingular block. A kernel character chi couples to the mode psi=tau/chi on one coset and to tau^(-1)/chi on the other. It follows that the quadratic Schur complement on A pairs chi only with chi^(-1): combining two perturbations of the same sign could not return to A.

To verify each coefficient, write alpha=tau(-x), beta=psi(-y), and use the incidence factors U(chi)=chi(-x)-1 and V(chi)=chi(-y)-1. The unweighted mixed entry at (psi,psi^(-1)) is, up to a global nonzero factor,

    (alpha-1)(beta-1)(beta-alpha)/(alpha beta).

The cross entries contain (chi(-y)-1)(alpha-1) or their reverse counterparts. Cancelling in the Schur complement gives a nonzero common factor times the difference g(beta1)-g(beta2), where

    g(z)=z/[(z-1)(z-alpha)],
    beta1=tau(-y)/chi(-y),   beta2=tau(-y) chi(-y).

Neither pole occurs because the coset is in the unweighted image. The two values of g coincide exactly when beta1=beta2 or beta1 beta2=alpha, as seen by subtracting their reciprocals. The second condition would say tau(2y-x)=1, impossible because tau is faithful and x=2y would force a<=2. Therefore each nonconstant inverse pair with distinct characters has a nonzero second-order entry. This gives the required 2 Delta rank in the second layer (an even A leaves its order-two character unpaired, as necessary). Schur elimination now gives a nonzero degree-2 Delta maximal exterior coefficient. The support argument makes the repair physical and proves optimality.

For sample exact modular rank checks with y=1, reweighting the initial four stars suffices for (N,x)=(15,5),(18,6), and reweighting the initial two suffices for (20,4),(21,3). The naively expected numbers Delta are respectively 2,2,1,1 and all fail by the kernel-degree bound.
