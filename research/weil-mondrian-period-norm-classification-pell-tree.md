# Pell matching, norm parity, and the three planar period lattices

The [four-translation square–hexagon dissection](https://github.com/kanicoro0/regular-polygon-four-translations) is a finite cut; the [perfect Mondrian hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) uses equal-area, noncongruent parallelograms on three affine shores. Neither asks two infinite marked lattices to share a period. [The equal-area nonperiodicity result](https://github.com/eliottcassidy2000/abstract-structures/blob/cceaab5b80ddd0a345f003e754620c3c6704fbd3/concepts/tiling-geometry/equal-area-three-tilings-no-common-period.md) shows that this stronger condition fails. Here are the full scale tests and a sharp approximate substitute on the triangle–hexagon side.

## Which scales admit any common period?

Use periods of the square, triangle, and hexagon tilings, or differences within a single orbit of marks. The square lattice is Gaussian; the other two are Eisenstein. Let s,t be their shortest period lengths and q=t²/s². A period on both sides after some relative rotation is exactly an equality of the two squared lengths, so q must be a ratio of the two lattice norms.

* Two Eisenstein lattices have a shared period iff q is a positive rational and every prime p≡2 mod 3 has even valuation in q. Once one period exists, rotating it by 60° gives a second independent one, so the intersection has rank two.
* A square and an Eisenstein lattice share a period iff q is a positive rational and every prime p≡11 mod 12 has even valuation in q. A shared period never extends to rank two: the ratio of two independent common vectors would be nonreal and in both Q(i) and Q(√−3), whose intersection is Q.

To justify the prime tests, use the Euclidean Gaussian and Eisenstein integer rings. Split and ramified primes occur as norms of elements, while an inert rational prime only occurs with even exponent in a norm; negative exponents are allowed for ratios. The inert classes are 3 mod 4 for Gaussian and 2 mod 3 for Eisenstein, with 2 and 3 respectively ramified. In the mixed ratio a prime imposes a parity restriction exactly when it is inert in *both* rings. Clearing denominators converts any rational norm-ratio witness to lattice vectors; then rotate one vector onto the other.

If the triangle and hexagon have areas A_T and A_H, then q=A_H/(2A_T). In particular an integer area multiplier is allowed iff its 2-adic valuation is odd and every other prime 2 mod 3 has even valuation. The Fermat form 2^(2^n)+1 is 5 mod 12 for n>=1. Whenever prime it obstructs the Eisenstein ratio at odd valuation, but it is split on the Gaussian side and imposes no mixed parity restriction. This holds equally for a hypothetical further Fermat prime and cannot count them.

## Sharp Pell near-match at equal tile area

Normalize the tile area to one. The squared lengths of periods are a in the square lattice, 4b/√3 in the triangular lattice, and 2c/√3 in the hexagonal-center lattice, with a a nonzero Gaussian norm and b,c nonzero Eisenstein norms. For triangle vs. hexagon, 2b=c is impossible. Thus for any relative rotation, whenever both period lengths are at most R,

    |u−v| >= ||u|−|v|| >= 1/(√3 R).

This constant is sharp asymptotically. Set b=v₀² and c=u₀² along corresponding period axes, with positive Pell solutions u₀²−2v₀²=1. The squared lengths then differ by exactly 2/√3 and their ratio tends to one. If R is their maximum length, R times the gap tends to 1/√3.

There is a literal Pythagorean-tree address for the sharp witnesses. Use the primitive Euclid parameters (u₀,v₀) and the two child operations A(u,v)=(2u−v,u), C(u,v)=(u+2v,v). Starting from (3,2), which gives (5,12,13), every Pell successor is the same three-child word: first C, then A twice. Indeed A²C has matrix [[3,4],[2,3]], multiplication by 3+2√2 on u+v√2. Thus (17,12), (99,70), and so on lie on a single recurring ternary-tree address, while their planar seam gets arbitrarily close but never exact.

For square vs. either sixty-degree lattice, rationalizing the squared-length gap gives a uniform but not claimed sharp bound 1/(12R³): if the lengths squared are a and k b/√3 for k=2 or 4, the integer |3a²−k²b²| is nonzero, and the denominator on passing to lengths is at most 12R³. Consequently in patches of diameter R, a single translation cannot match two distinct marks to errors less than half the respective gap bound. This is a quantitative statement about preserving marked grids, not an obstruction to cutting and translating the four polygon pieces.

The [dodecahedron-to-Petersen quotient](https://github.com/eliottcassidy2000/math/blob/d7eaa6cbcf4ad0eb18b0f2c829547bcc7955746b/research/euler-mondrian-four-translations-petersen-curvature.md) fails to be flat for a different reason: angular defect survives the antipodal identification. The Pell word here improves a near-period without producing any defect. The three-child address and the cubic Petersen geometry are therefore related through concrete but separate invariants, not by identifying translation mismatch with curvature.

```js
let u=3n,v=2n;
const A=([x,y])=>[2n*x-y,x],C=([x,y])=>[x+2n*y,y];
for(let i=0;i<50;i++){
 if(u*u-2n*v*v!==1n||u%2n!==1n||v%2n!==0n)throw Error("Pell");
 const [a,b,c]=[u*u-v*v,2n*u*v,u*u+v*v];
 if(a*a+b*b!==c*c)throw Error("triple");
 const [x,y]=A(A(C([u,v])));
 if(x!==3n*u+4n*v||y!==2n*u+3n*v)throw Error("address");
 [u,v]=[x,y];
}
```
