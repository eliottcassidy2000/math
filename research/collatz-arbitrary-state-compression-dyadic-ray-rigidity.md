# Arbitrary finite-state Collatz compression: only finitely many affine dyadic rays

2026-12-26. **Proved, scoped.** Strengthens the [residue-state rigidity theorem](https://github.com/eliottcassidy2000/each-problem/commit/2d924c9fbe3a81f752ab9758ae0df1c6c36d7437) and Hadamard's polynomial-language bound (Plasma discussion). No regularity of the state coloring is needed. The logarithmic bound is sharp.

## Model and conclusion

Use shortcut maps A(x)=x/2 and B(x)=(3x+1)/2, selecting bit b by parity on positive integers. Assign every positive integer to one of finitely many states, arbitrarily. Each state u has a nonconstant rational carrier pi_u from P^1 onto its normalized image curve; the degree d_u is finite. For every realized triple (u,b,v), a fixed rational map G on carriers reproduces the shortcut on all physical inputs with that triple. Work over characteristic zero, e.g. C. Finite-realization triples may be exceptional.

For each u of infinite population with d_u>1:
* its carrier has precisely two ramification points, infinity and a rational r_u with odd denominator; both are totally ramified. After a target Möbius change the carrier is (x-r_u)^d_u;
* under the same rational parity rule (defined on rationals with odd denominator), r_u eventually reaches 0. In particular r_u<=0;
* all but finitely many physical inputs in u lie in finitely many affine dyadic rays r_u+c 2^k, with fixed positive rational c.

Thus there are O(1) nonbirational inputs on each [X,2X) and O(log X) up to X, irrespective of the number of SCCs. This is a statement about possible rational compression, not about unconditional convergence.

## Proof 1: ramification transport along a long physical prefix

Discard every transition triple realized by finitely many inputs, let E be the union of their source integers, and take B0=max({1} union E). On each retained edge the identity G pi_u = pi_v T_b holds as rational maps, since it holds on infinitely many distinct points. In particular G is nonconstant, d_v=d_u deg G, and T_b(R_u) is contained in R_v for ramification support R. The last assertion follows from multiplicativity of local degrees; it does not require G unramified.

All states met on retained edges out of a degree>1 state again have degree>1 and infinite population. An input n>B0*2^L has its first L steps retained, since T^j(n)>=n/2^j. For a fixed state of infinite population there are such inputs for every L. Let W(x)=a x+c, a=3^h/2^L, c rational, be the corresponding word map. By transport W(R_u) lies in R_v for its endpoint state v.

Let R_fin be the union of finite ramification points over all states. It is finite. Riemann-Hurwitz gives at least one finite ramification point in each nonbirational state (a single point contributes at most d_u-1, versus total 2d_u-2). If u had two distinct finite points r,s, then a=(W(r)-W(s))/(r-s) would belong to a finite set. But the slopes 3^h/2^L have distinct reduced 2-adic denominator lengths as L varies. Contradiction. If the unique finite point r were irrational (including nonreal or transcendental), then for each possible endpoint r' the identity r'=a r+c would have at most one rational pair (a,c), by linear independence of 1,r over Q. Again impossible for unbounded L.

Thus r_u is rational and infinity must be the other ramification point; both have index d_u by Riemann-Hurwitz. The images of the two points are distinct since each local degree equals the full degree. The normalized image has genus zero by Riemann-Hurwitz. Moving the two branch values to 0 and infinity gives the rational function C(x-r_u)^d_u (or its reciprocal), proving the announced monomial form.

## Proof 2: deterministic center rail and forced zero

On any retained transition with source d_u>1, the center maps exactly to the target center: T_b(r_u)=r_v. For every infinite-population state, v2(r_u)>=0 (with v2(0)=infinity): otherwise each affine update decreases its negative valuation by one, impossible along arbitrarily long retained prefixes with centers in a finite set. As the successor center is also 2-integral, the edge bit is forced by center parity. Hence all retained paths from u have exactly the same center trajectory, independent of the actual input. Its orbit is infinite as a trajectory in the sense that paths of arbitrary finite length exist; its values lie in a finite set.

For any physical input n in u, n≠r_u, it cannot follow only retained edges forever. After j such steps, with h_j odds,
    n_j-r_j = (3^h_j/2^j)(n-r_u).
As n_j and r_j are 2-integral this forces v2(n-r_u)>=j. Therefore the first exceptional edge has finite date J and source n_J=e in E. The center r_J is still in the finite set of centers (if J=0 use r_u). Since n≠r_u, e-r_J≠0.

At that date the same identity gives
    h_J = v3(e-r_J) - v3(n-r_u)
        <= max_{e in E, r in R_fin rational, e≠r} v3(e-r)
             - min(0,v3(r_u)).
If r_u=0 interpret the last min as 0. The right side is a fixed finite constant, not a bound depending on the physical input. If E is empty, the preceding 2-adic argument already rules out an infinite-population nonbirational state.

Taking n arbitrarily large in u forces J arbitrarily large because n_J>=n/2^J and e<=B0. Thus the deterministic center orbit has only finitely many odd steps in total. It eventually evolves by successive halvings; a finite set can contain all those halvings only when the center is 0. Positivity of A and B on positive rationals rules out positive r_u. This also eliminates the possibility that an infinite-population state carries a negative nonzero periodic center (even the familiar -1 rail).

## Proof 3: full exceptional shape, not just density

Choose t so the center from u first becomes 0 at t, and let h count its odds during that fixed prefix. Inputs with J<t satisfy n<=2^t B0 and are finite. Otherwise
    n_t = (3^h/2^t)(n-r_u).
The remaining retained steps before exceptional date J are even (center=0). Therefore n_t=2^(J-t)e, and
    n = r_u + (2^t e/3^h) 2^(J-t), e in E.
This is exactly a finite list of affine dyadic rays containing all remaining inputs, not a claim every point on each listed ray belongs to that state. Each ray has O(1) points in a dyadic shell at sufficiently large X. All finite-population states together contribute finitely many exceptions.

Sharp order: color powers of 2 (including 1) separately, using pi(x)=x^2 on that state and pi(x)=x elsewhere. On its even edge G(y)=y/4; its odd edge at 1 alone uses G(y)=4y. From the other state use T_b(y) or T_b(y)^2 according to the destination. No powers-of-2 input leaves that state. This valid compiler has floor(log_2 X)+1 nonbirational inputs up to X.

## Structural dictionary and limits

The old [ternary structural decoder](https://github.com/eliottcassidy2000/math/commit/b9795fc41d80cc70a080ae99c01ad94455ac4b00) retrieves a hidden residue before deciding an incoming edge: here the finite ramification register retrieves a unique rational center and therefore the legal outgoing bit. The [October signed resonance archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_signed_resonance_pair_mass_20261013b.md) separates absolute density from pointwise coverage; the current theorem identifies the exceptional set of a restricted model much more finely than density. The [guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) suggests why both scales are indispensable: 2-adic transport prices length, 3-adic transport at a finite marked endpoint prices odd steps. Merely counting paths forgets the transported marked center.

A physical input in these rays reaches a finite exceptional source; we do not infer that source reaches 1. No restriction on arbitrary nonrational encodings or infinitely many states follows. The main Collatz conjecture remains open.
