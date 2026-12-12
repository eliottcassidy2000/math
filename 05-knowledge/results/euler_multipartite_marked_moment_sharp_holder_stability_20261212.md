# Sharp uniform Hölder stability for the multipartite marked-moment reading

[Kaczynski's global arbitrary-cut theorem](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899) reconstructs k part sizes from h marked partial sums and the first q=k−h clique moments. This note quantifies the stability when the marked cut sums are exact but the ordinary moments are approximate.

**Theorem.** Normalize the two lists a,b of k nonnegative part sizes into [0,1]. Suppose they have the same total mass and agree at the same h proper rank-cut sums. Write q=k−h≥2 and let

    Δ = max_i |a_i−b_i|,    ε = max_{2≤m≤q} |sum a_i^m−sum b_i^m|.

Then

    ε ≥ Δ^q/(16k)^(q−1).

Consequently the inverse is uniformly Hölder with exponent 1/q. The exponent is best possible uniformly over choices of cuts, even with positive lists of fixed total mass and no ties. For q=1 the marked cuts already give the lists exactly. Standard Newton identities transfer the bound to approximate low clique counts with a k-dependent constant on the normalized compact box.

## A sign-matching test has a definite integral

Let v(t)=Σ(1[a_i≤t]−1[b_i≤t]), and F its primitive from −infinity. The global cut theorem's sign-count argument gives at most q−2 sign changes of F for the exact cuts, including overlap between adjacent blocks. The function has support in [0,1], is k-Lipschitz, and vanishes at both ends. Every positively oriented individual displacement interval has disjoint interior from every negatively oriented one, *even across blocks*: for i<j this follows from b_i≤b_j if a_i<b_i and b_j<a_j, or from a_i≤a_j in the reverse sign order. Thus on the displacement interval of an index achieving Δ, the primitive changes by at least Δ. Its peak absolute value is at least Δ/2.

At a peak t₀, the interval of radius Δ/(4k) has |F|≥Δ/4 and lies in [0,1]. Put a simple polynomial root at each actual sign transition (in a zero gap if needed), and choose overall sign so F times that polynomial P is nonnegative. Every root lies outside the peak interval. On the central subinterval of radius Δ/(8k), every root is at least Δ/(8k) away. Writing L≤q−2 for the number of roots and using Δ/(8k)≤1 gives

    ∫ F P ≥ [Δ²/(16k)] · [Δ/(8k)]^(q−2).

On the other side, coefficients of P have absolute sum at most 2^L≤2^(q−2), since its roots lie in [0,1]. Integration by parts gives, for 0≤j≤q−2,

    ∫ t^j F(t) dt = [sum a_i^(j+2)−sum b_i^(j+2)]/[(j+1)(j+2)].

So |∫ F P|≤2^(q−2)ε. Combining proves the displayed bound. No lower bound on spacing between the parts is used.

## Sharpness of the exponent, not the constant

Take h singleton blocks above a bottom block of q roots. Choose two distinct monic q-root polynomials with real simple roots by starting with distinct bounded roots and changing only its constant by a small nonzero amount. Their root lists have the same power sums through degree q−1 and different degree-q sums. Scale both bottom lists by δ and translate them by the same fixed positive center; keep the h singleton roots the same and above that center. For δ small this gives strictly ordered positive lists. Their total mass and every marked block sum agree exactly, their sup root gap is proportional to δ, and their moment discrepancy is proportional to δ^q. The same construction can fix the total at one by starting with centered bottom lists and assigning fixed positive mass to the top singleton parts. No uniform exponent greater than 1/q is possible in this family.

This is a stability theorem for the multipartite dictionary. It assumes exact rank cuts and makes no claim about the fixed-cap Erdős #600 limits.
