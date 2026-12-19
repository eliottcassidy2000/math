# Exact fixed-edge defect histogram for any totally ramified Galois extension

This extends [the prime-degree fixed tube](https://github.com/eliottcassidy2000/math/blob/6e733df161db36086fcd39b54965b271aa301b26/research/prime-degree-wild-projective-descent-break-sharp-tree-defect.md) and [Euler's split phase/depth histogram](https://github.com/eliottcassidy2000/absolute-shtuka/blob/52c679e6df9fe0029ff5fa99e188d33bf241a361/research/euler-prime-degree-wild-defect-edge-enumerator.md). Let F/K be totally ramified Galois of degree e>1, with residue size q, different exponent d, normalized F-valuation, and uniformizer π. Count actual vertices of the rank-two lattice tree projecting to the interior of one specified base edge. The output counts Galois-fixed lattice classes by their distance to the nearest actual base vertex, not a global height or permutation-descent law.

## Finite exact formula

In the ball chart, take the base edge to join O_K and ϖ_K O_K. Its subdivision sites are the balls π^a O_F, 0<a<e. For b>0, the vertices at off-edge depth b over site a are balls z+π^(a+b) O_F with v_F(z)=a, counted once modulo π^(a+b). Their defect is b+min(a,e−a).

Write k=a+b, choose generators σ₁,…,σ_g of the Galois group, and put

    C(u,k) = length over O_K of coker[π^u O_F → (O_F/π^k O_F)^g],
    where the map is z ↦ ((σ_i−1)z)_i.

The exact number of fixed vertices at (a,b) is

    N(a,b) = q^(k−a−gk+C(a,k)) − q^(k−a−1−gk+C(a+1,k)).

Thus the defect polynomial is

    Σ_{a=1}^{e−1} X^min(a,e−a) [1 + Σ_{b=1}^{d−e+1} N(a,b) X^b].

This is a finite integral Smith computation, including for noncyclic Galois groups. Use integral O_K-bases, append the columns for the target relations (π^k O_F)^g, and take the Smith length of that full-row-rank rectangular matrix. Total ramification implies that O_F/π^k O_F has length k over O_K.

The fixed-ball conditions are (σ_i−1)z ∈ π^k O_F for all i; checking generators suffices since each preserves the ideal. Its kernel modulo π^k has size q^(k−u−gk+C(u,k)). Subtract the u=a+1 kernel to enforce v_F(z)=a. This subtraction isolates a named subdivision phase from the surrounding congruence ball. In cyclic prime degree, the lower-break calculation gives N(a,b)=(q−1)q^(b−1) for 1≤b≤t and zero above, recovering Euler's polynomial. For tame extensions there are no off-edge summands.

## Finite horizon from the trace

The codifferent characterization gives Tr(π^m O_F)=ϖ_K^floor((m+d)/e) O_K. Indeed, trace containment in ϖ_K^j O_K is equivalent to containment of the ideal ϖ_K^(−j)π^m O_F in the codifferent, by closure of that ideal under multiplication by O_F. Choose α of trace 1 with v_F(α)≥e−1−d. If the ball is fixed and b>d−e+1, then

    z − Tr(αz) = Σ_σ σ(α)(z−σz)

has valuation at least a+b+e−1−d>a. But no element of K lies that close to z: such an element would itself have valuation a, not divisible by e. This proves the cutoff. There are no branches at actual base vertices, since the base and extension trees have the same valency there. Consequently the rank-two stable defect is at most d−e+1+floor(e/2), improving the different-only bound for e≥3. The trace bounds the support; the finite Smith bank counts what survives inside it.

Scope: after fixing a common rational generic frame, on one local edge, pointwise. No global absolute shtuka or arithmetic conjecture is asserted.
