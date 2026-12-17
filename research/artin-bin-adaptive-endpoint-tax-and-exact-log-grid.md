# Adaptive Artin bin envelopes have a sharp endpoint correction

**PROVED for the scalar envelope.** This is an extension of [the finite-bin mesh-factor calculation](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md), not a replacement of the verified uniform-grid hypotheses in [M53280](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M53280.lean#L12-L21) or [M14861](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L137-L177). No new Artin, prime, or shtuka consequence follows.

## The sharp second term

Let f be positive, nonincreasing, and C² on fixed [0,X], X>0. On a partition 0=x_0<...<x_R=X charge the old left-endpoint envelope at local cell width h_i=x_{i+1}-x_i:
    
    E = sum_i h_i² f(x_i).
    
With g=√f and L=integral_0^X g, the exact asymptotic minimum is

    min E = L²/R + (L²/R²) log(g(0)/g(X)) + O_f,X(R^-3).

The partition equidistributing g attains both displayed terms. Thus adapting cell widths removes the leading loss due to unequal bin density, but **cannot remove the positive endpoint correction** unless f is constant. This is a quantitative version of the atlas distinction [geometric address versus the mark retained on it](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): choosing local addresses by a scalar mass coordinate does not discard the actual left-endpoint mark. No result about unsigned prime differences is transferred by that comparison.

**Proof.** A minimizing partition exists on the closed simplex of h_i≥0 and has no zero cell: split any positive cell to obtain a strictly lower cost, by monotonicity and positivity. The largest cell of a minimizer is O(1/R). Indeed splitting it in half saves at least min(f) h_max²/2. Among the remaining cells take disjoint consecutive pairs not touching that largest cell. Some pair has total length O(X/R), and merging it costs at most max(f) times the square of that length. Otherwise split-and-merge would improve the optimum. The comparison requires R large; that suffices for the asymptotic.

Pass to the mass coordinate y_i=integral_0^{x_i} g and s_i=y_{i+1}-y_i. Taylor expansion gives, uniformly over the compact interval,
    
    h_i² f(x_i) = s_i² + c(y_i)s_i³ + O(s_i⁴),
    c(y) = -d/dy log(g(x(y))).
    
Specifically s=g h + g' h²/2 + O(h³) and inversion yields the cubic coefficient -g'/g². Since s_i=O(1/R), the sum of remainders is O(R^-3). Let μ=L/R and Q=sum_i(s_i-μ)², so the sum of squares is L²/R+Q. The cubic sum differs from μ² sum_i c(y_i)s_i by at most O(R^-3/2 √Q): factor s_i³-μ²s_i=s_i(s_i+μ)(s_i-μ) and use Cauchy–Schwarz. The sum of c(y_i)s_i approximates its integral to O(R^-1), as c is Lipschitz and max s_i=O(R^-1). Since Q-O(R^-3/2 √Q)≥-O(R^-3), the displayed expansion is a lower bound to the claimed order. Equal s_i gives the upper bound, and the integral of c is the displayed logarithm. No optimal partition has been assumed to have equal increments.

## An exact component: the log grid and its nonuniform limit obstruction

The isolated inverse-square term in M53280's scalar envelope has form f(x)=D u²/(u+x)², D,u>0. In this case set z_i=log((u+x_i)/u) and W=log(1+X/u). The scalar cost is exactly

    E = D u² sum_i (exp(z_{i+1}-z_i)-1)².

Since (exp(t)-1)² is strictly convex for t≥0, Jensen gives the unique exact optimal partition and cost for **every** R:
    
    x_i = u (exp(i W/R)-1),
    E_min = D u² R (exp(W/R)-1)².
    
For u=D=1, X=15: two cells optimally split at x=3 with cost 18; four at x=1,3,7 with cost 4; the one-cell cost is 225. These are exact rational checks, not approximate optimizer outputs. Normalize E_min by its leading term D u²W²/R. The ratio is ((exp(W/R)-1)/(W/R))². Hence even this isolated positive term has asymptotic relative ratio 1 **iff** W/R→0 along a family with moving X/u. For instance X/u=2^R-1 gives constant ratio 1/(log 2)², not 1. An estimate on a fixed compact interval does not pass to a growing horizon for free.

## Scope at the formal interface

The original proof's common normalization B and same-bin rule are tied to a single grid. Even demanding every adaptive cell be contained in a source cell cannot retain any freedom at the same budget: with R uniform source cells and R adaptive cells covering the same interval, each source cell needs at least one adaptive cell, hence the meshes must coincide. Unequal bins would need a new local normalization or a proof that the bin membership comparisons still compose. The scalar gain above does not establish either requirement, and the inverse-square term alone must not be substituted for the rest of the positive envelope.
