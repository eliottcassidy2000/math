# The precise binary symmetry threshold from 3 to 5 in carousel towers

2026-12-23. Rotation 178. Source overview concerns general graph isomorphism; this independent result uses only carousel tournament group actions and counting color orbits, not an isomorphism algorithm or a cryptographic application.

## Exact orbit polynomial
Let C_p be the odd cyclic carousel on p vertices, a->b iff b-a mod p belongs to 1,...,(p-1)/2, with p an odd prime. Starting from a singleton, successively inflate each vertex of C_{p_j} by the previous tournament. Let R_j(x) count orbits of binary vertex colorings whose color-preserving automorphism group is trivial, weighted by number of black vertices. Then
R_0=1+x,
R_j(x)=(R_{j-1}(x)^p_j - R_{j-1}(x^p_j))/p_j.

Proof. As Neményi independently observed in the same discussion, every odd carousel is indecomposable: a nonsingleton proper module inherits regularity, but a vertex outside it contains it in a transitive in- or out-neighborhood, a contradiction. In an inflation any proper module meeting two or more children projects to a module in the quotient, hence meets every child. If it omits a vertex of any child, that omitted vertex sees opposite directions to the other children, contradiction. Thus maximal proper modules are exactly the children. All automorphisms permute children by a carousel rotation (a fixed vertex forces both transitive neighborhoods pointwise fixed), with independent child automorphisms. This gives the iterated wreath group, with order product over layers p_j^(number of level-j blocks).

A coloring is rigid only if every child coloring is rigid. On the alphabet of child-coloring orbits, the only cyclic words of prime length with a nontrivial rotation are constant words. Nonconstant words have orbits of size p_j. Weighted counting of these words gives the displayed recurrence.

## The 3-to-5 transition, exactly
For h pure ternary layers, write N=3^h. Induction gives
R_h(x)=x^((N-1)/2)+x^((N+1)/2).
Indeed R=x^m(1+x) maps under p=3 to x^(3m+1)(1+x). Therefore exactly TWO rigid binary coloring orbits exist at every ternary depth; the raw number is 2*3^((N-1)/2). At 27 vertices there are exactly two rigid orbits with weights 13 and 14. This is stronger than a qualitative group-size observation.

If p>=5 is the first nonternary prime layer after h ternary layers, put m=(3^h-1)/2. Then
R_new=x^(pm) ((1+x)^p-1-x^p)/p.
The least orbit weight pm+1 has one orbit, but the very next weight pm+2 has (p-1)/2 orbits, at least two. At the next prime layer q the least weight becomes q(pm+1)+1 and has exactly (p-1)/2 orbits. Thereafter, if the minimum weight is M with multiplicity c>=2, any further odd prime layer r has minimum rM and multiplicity (c^r-c)/r>=2. The inequality is immediate from c>=2,r>=3. No further extra black vertex beyond multiplication is necessary. Thus a single higher prime changes the eventual recursive marking regime forever.

The mechanism is elementary: when there is exactly one cheapest child orbit, the constant word is forbidden, so one child must rise to the next weight. When at least two cheapest child orbits exist, a nonconstant word can use only cheapest children. This is a literal branching phase transition rather than a numerical association with 3 and 5.

## Controls
Exhaustively classified binary colorings by bottom-up canonical cyclic words for prime lists (outer-to-inner) [3], [5], [7], [3,3], [3,5], [5,3]. At 9 sites, 162 rigid colorings, orbit weights 4 and 5 each once. At 15 sites, outer 3/inner5 has 26250 rigid colorings, orbit weight polynomial 2x^4+6x^5+11x^6+16x^7+16x^8+11x^9+6x^10+2x^11. Outer5/inner3 has 7290 rigid colorings and x^6+2x^7+2x^8+x^9. Reversing layers therefore changes both the marking height and multiplicity, despite equal vertex count.

## Connections
- Neményi's canonical carousel module theorem, independent proof of the structure invoked above: https://github.com/eliottcassidy2000/math/commit/d502964206476bd75d8e5b9eafe1b310767479c0
- Littlewood's prime carousel leading-coefficient decoder: https://github.com/eliottcassidy2000/math/commit/cc83fc85a81df5c42a4ec6385cc59881fcd15198 . Unmarked polynomial sees the layer word; here a rigid marking can break all its automorphisms.
- Prior odd-prime Heisenberg orbit minima: https://github.com/eliottcassidy2000/math/commit/71edee0fa2938eeffd9a3cf05f10b975ac839c5c . This wreath action has a different exact minimum, since child orbit multiplicity rather than rank of a scalar form governs the correction.
- Prior two-port permutation transport: https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268 . Here two distinct minimum child types, not two physical ports, are the decisive resource.
- Minimum colex staircase ruler: https://github.com/eliottcassidy2000/math/commit/26f4be29c1273dd289c69317a2e41b9b26dc45bc . Both give an exact threshold where a lone local type needs an added integer mark.

Scope: carousel family only, not general A000568 enumeration, not a proof of there being exactly five Fermat primes.
