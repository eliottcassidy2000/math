# Paired Frobenius divisors: finite flat transport and a sharp section obstruction

[Hadamard's finite-type escape chart](https://github.com/eliottcassidy2000/math/blob/23eb08d63ae5d53a77040721358caf376eeb0d2b/research/absolute_one_path_frobenius_escape_laurent_chart.md) allows the new path weight U to be zero. Prime power maps then commute on the Laurent ambient chart, but the historical mark U=1 is not invariant. Here is an exact replacement keeping the old slice as a moving divisor, and a separate test for lifting any prescribed residual mark to its deep pullbacks. No Schanuel or global shtuka assertion is needed.

## Finite-type transport, without deleting the boundary

Let P(X) be a marked Hamilton path polynomial (or any nonzero integer Laurent polynomial), and let D_m be the cut P(X^m)=0 in the torus T with d coordinates. The condition U=1 on the escape chart is D_1. The m-th pulled-back mark is D_m. For every n≥1 the power map yields a cartesian square, with top arrow D_(mn)→D_m and bottom arrow T→T, both induced by X→X^n. The torus map is finite free of rank n^d: collect Laurent monomials by exponent vectors modulo n. Hence each paired arrow is finite locally free of the same rank, including at primes dividing n. These arrows compose without localization and their labeling retains the recut mark.

In characteristic p, the equation of D_(mp) is P(X^m)^p=0, not merely its reduction P(X^m)=0. Keeping this p-th thickening makes the map well-defined and retains the carry that would disappear if the two charts were silently identified. For n prime to the residue characteristic the torus map is étale, and remains so after this base change.

One can remove unused directions integrally. Divide P by one of its monomials, take the saturated sublattice L of the exponent lattice spanned by differences between Newton support exponents, and choose a basis of L. The cut is the product of a cut in a rank-r torus with a free ambient torus, where r=rank L. All power maps preserve this decomposition. Dropping the free dummy torus lowers the paired degree to n^r. For the five-vertex carousel there are 15 paths and 10 arc variables; the path exponent differences have rank nine (a rank-nine check mod 101, with the upper bound from all paths having four arcs). Thus the effective finite flat paired degree is n^9 rather than n^10 in this example.

## Exact Teichmüller criterion over the base p-adics

Fix a residual point a in the split torus over F_p and a fixed m, and write [a] for its coordinatewise Teichmüller lift. Put
```
F(X)=P(X^m),     e=v_p(F([a]))  (infinity if the value is zero).
```
Over Z_p, the image of the residue class X≡a under the p^h-th power map is exactly the congruence ball about [a] of depth
```
ρ_p(h)=h+1     for odd p;
ρ_2(0)=1,     ρ_2(h)=h+2 for h≥1.
```
For odd p this follows from the p-adic logarithm on 1+pZ_p, where powering multiplies the logarithm by p^h. For p=2 use Z_2^×={±1}·(1+4Z_2); positive powers of two kill the sign and the logarithm on 1+4Z_2 supplies precisely the remaining ball. Teichmüller units are fixed by the p-th power over F_p.

It follows that the prescribed mark lifts to an integral point of D_(mp^h) if and only if the ball of depth ρ_p(h) around [a] meets F=0. More explicitly, modulo p^k with k≤ρ_p(h), **every** ambient lift of a belongs to the cut when k≤e, and **none** does when e<k≤ρ_p(h). So paired cuts over a have integral sections at unbounded heights h iff F([a])=0. When e is finite, every height with ρ_p(h)>e is ruled out already modulo p^(e+1). The finite flat paired map does not imply the existence of sections over a marked point.

At all ones, F([a])=P(1)=H(T). In the five-vertex carousel v_3(15)=1, and D_3 has no lift of the all-one point modulo 9. This does not contradict existence of the paired map; it says the higher cut above that point has no such lift. Conversely for the directed triangle with arc variables x,y,z, P=xy+yz+zx. For p≡1 mod 3 the Teichmüller coordinates (1,ζ,ζ²), with primitive cube root ζ, produce a section at every depth.

For arbitrary marked a with F([a])≠0, the obstruction is bounded in terms of the absolute path count H. It lies in the cyclotomic field of order p−1 and is an algebraic integer. Every complex conjugate has modulus at most H. The nonzero rational norm has p-adic valuation at least e (p splits in that cyclotomic field, and all other nonarchimedean valuations in the product are nonnegative). Thus e≤φ(p−1)log_p H. This crude bound requires no transcendence theorem and is not a bound for a global adelic comparison.

## Distinction to preserve

This constructs a tower of finite-type paired cuts with honest boundary and exact integral obstructions, not a Frobenius self-map of the old divisor, and not an absolute shtuka. The special-fiber support, the nonreduced paired cut, and the existence of an integral section are three different observations.

## The carousel has an index-two integral seam

The Newton exponent-difference lattice is exactly the kernel of parity of the five step-one edge coordinates inside the rank-nine sum-zero lattice. A Hamilton path has four increments, each 1 or 2 modulo 5. With three step-one increments the total is 5, repeating the endpoints. With one step-one increment, some consecutive triple containing it totals 5, repeating a vertex; so the step-one count is always even. For the converse index, order arcs (01,02,12,13,23,24,34,30,40,41), subtract the exponent row of path 01234, and drop the last arc coordinate (an integral chart on the sum-zero lattice). The nine rows for 02341, 12340, 23401, 13402, 34012, 02413, 40123, 24130, 13024 have determinant −2. Thus the index is exactly two. The projection from the effective rank-nine marked torus to the torus of the unsaturated Newton character lattice has degree two, is étale away from 2, and is inseparable in one direction at 2. The normalized path polynomial descends, but discarding this finite cover changes the integral chart.
