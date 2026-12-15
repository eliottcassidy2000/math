# Common free gluing is pairwise Helly; lower-rank gluing is not

Use the [joint mask–shadow classification](https://github.com/eliottcassidy2000/math/blob/a075b4893d09eb4a0cde27f5e82bf5ac78dbad07/research/bott-joint-diagonal-gluing-marked-shadow-radical.md). Fix low-two-bit labels in a phase-cancelled quartet or longer packet. Chart changes add 4 on named even-weight masks. After passing to the binary quadratic quotient V=1^perp/<1>, write a chart's mask as u in V. Assume the base quadratic space is split (otherwise no chart has a free gluing). This is a result about physical common subgroups of the finite quadratic forms, not the classification of tournaments and not stable topological Bott periodicity.

## Compare every pair, not just pairs against the base

Two chart masks u,v have a common free gluing exactly when q(u+v)=0. Indeed their difference imposes (u+v)·c=0 on the same singular Lagrangian shadow c, and a singular vector can be extended to such a Lagrangian. Free lift equations for the two charts then agree on that shadow.

For a family u_0,...,u_k, put w_i=u_i+u_0. If every pair admits a common free gluing, then q(w_i)=0 and q(w_i+w_j)=0 for every i,j, so B(w_i,w_j)=0. Their span is totally singular. Extend that span to a Lagrangian; the lift equations agree for the entire family. **Thus pairwise common free gluing implies joint common free gluing**, even though no single pair need have supplied the universal witness. More concretely, the maximal compatible sets in the full set of chart masks are exactly the affine translates of singular Lagrangians. This is the counterpart of the CRT signed wedge's pairwise intersection rule for nonempty subsets of {+,-}, but the reasons differ: polarity of a binary quadratic form here, and a two-element choice there.

The limited version “each chart is compatible with the base” is insufficient. In a four-label split packet p=(1,1,7,7), use the two opposite-sign masks 1010 and 1001. Each is singular and therefore separately compatible with the base. They have polar product one, so their two nonbase charts cannot share a free lift.

## First three-chart trap at rank two

At lower rank the pairwise rule is genuinely false. Use six labels in three neutral (1,7) pairs, so the quotient is a split 4-space with coordinates (a,b,c,d) and q=ab+cd. Compare the three charts with masks 0, u=(1,1,0,0), v=(1,0,1,1). Their three nonzero pair differences u, v and u+v all have q=1. Each pair admits a rank-two shadow: for its anisotropic difference vector w, w^perp has a one-dimensional radical of q-value 1 and a two-dimensional symplectic quotient, so the common-shadow rank reaches two by the marked-shadow classification.

Jointly U=span(u,v) has orthogonal complement a=b=c+d. Its quadratic form is c+d+cd, which is nonzero at all three nonzero points. Thus no singular line survives jointly: all three charts share only the rank-one shadow, with exactly the two physical lifts Z/4 × (Z/2)^4. Six labels is the first possible length of a rank-two trap of this kind: at four labels rank two is already free, and at two labels it does not exist.

## No count-only classifier for retaining a compatible subset

Any finite simple graph appears as the incompatibility graph of marked masks in some split quadratic space. Anchor a vertex 0 with mask zero; let a_ij denote adjacency bits. For the remaining vertices i=1,...,r use a hyperbolic space F2^r direct_sum F2^r with q(x,y)=x·y. Set u_i=(e_i,f_i). Prescribe f_i(i)=a_0i and, for i<j, f_i(j)=a_ij+a_0i+a_0j and f_j(i)=0. Then q(u_i+u_j)=a_ij for every pair, including the anchor. These masks are distinct and can be represented by even high-bit changes of a neutral-pair label packet with 2(r+1) labels. Hence keeping the largest jointly free-gluable subfamily is exactly the independent-set problem for the incompatibility graph, not an optimization of chart counts or phases alone.

The [quartet tensor incidence](https://github.com/eliottcassidy2000/math/blob/ed724e4af617976f5430033ebc2c024f46a40d97/research/fermat-dyadic-offset-no-go-and-quartet-gluing-incidence.md) supplies the special four-label case, where the cuff matching is retained. The passage from separate pairings to one common singular plane is a real additional constraint at intermediate rank; no scalar 9/4 exponent or unrooted tiling statistic is being inferred.
