# One Pell parameter joins the chorded octant, the Young cap, and a marked poset

Let R be a positive integer and S=floor(R/sqrt(2)). In the octant 0≤y≤x draw the chord d from (R,0) to (S,S). This chooses integer endpoints on the two radii; the endpoints cannot both lie on the same positive integral-radius circle. Let C count the lattice points of the closed disk in that octant strictly beyond d, and N count all lattice points of the disk. Then, with G=gcd(R,S),
```
N = 8C + 4RS + 4G + 1.
```
The total octant count is (N+4R+4S+7)/8 by the four-element boundary orbits and the origin. The closed triangle inside d has area RS/2 and R+S+G boundary points, so by Pick it contains (RS+R+S+G+2)/2 points. Their difference gives the formula; R=1 follows directly.

The unimodular shear (a,b)=(x−y,y) makes the full disk-octant diagram (a+b)²+b²≤R² and the inner chord diagram Sa+Rb≤RS, both order ideals in the nonnegative integer grid. Thus C counts their skew Young diagram, with cells indexed by lower-left corners. It can also be read by subtracting the two row floors:
```
C = sum_(b=0)^S [floor sqrt(R²−b²) − floor((RS−(R−S)b)/S)]   (S>0).
```
Cap area is πR²/8−RS/2. Hence the cap lattice discrepancy is (N−πR²)/8+G/2+1/8 exactly. Any bound for the shifted cap discrepancy transfers in both directions to the ordinary Gauss problem; this identity is not itself an improved estimate.

## The primitive Pell seam and the 144 rung

Take R+S sqrt(2)=(3+2 sqrt(2))^j, j≥1. Then R²−2S²=1, the least possible positive squared-radius mismatch, and gcd(R,S)=1, so d has no intervening lattice point. At j=2 the endpoints are (17,0) and (12,12), the squared radii are 289 and 288, and N=901. The closed triangle has 118 points and the whole octant 128, so C=10. The very same S²=144 is the drop in the [previous signed Collatz/frieze bridge](https://github.com/eliottcassidy2000/math/blob/3b4fb21f6583bc5e8b6de895555f10c8f6b79d0f/research/littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md): 4S²+1 → 3S²+1, here 577→433 in two halvings after the odd operation. The analogous cap counts at R=3 and R=99 are 0 and 379; 10 is not a constant cap law.

The two endpoint integers also give a named poset count. S/R=[0;1,2,…,2] with 2j−1 twos. [Chan–Pak, Theorem 1.6](https://www.math.ucla.edu/~pak/papers/CF8.pdf#page=2) gives a width-two poset P on 4j−1 elements with e(P)=R and e(P−z)=S at a named minimal z. At j=2, an explicit realization has chains a₁<a₂ and b₁<⋯<b₅ with just the extra generators b₁<a₂ and a₁<b₄. Of the 21 interleavings, one violates the first relation and three violate the second; those sets are disjoint, giving 17. Delete z=b₁: now 15 interleavings minus three violating a₁<b₄ give 12. This independently checks the endpoint construction.

Ordinal sums multiply counts, with width still at most two. P⊕(P−z) has RS extensions, twice the triangular chord area. Two copies of P−z have S² extensions on 8j−4 vertices, exactly the Collatz drop. At j=2 this gives 144 extensions on 12 vertices. Adjoin by ordinal sum a five-element poset consisting of two disjoint chains of lengths 2 and 3 to multiply by binom(5,2)=10: 1,440 extensions on 17 vertices. The cap also happens to have ten cells on this rung, but its count is not needed by the poset construction. The result concerns this Pell family, not the universal logarithmic realization conjecture or the number of Hamilton paths of a tournament.

## Integer replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let R=1;R<=600;R++){
 let S=Math.floor(Math.sqrt(Math.floor(R*R/2))),C=0,N=1+4*R;
 for(let b=1;b<=R;b++)N+=4*Math.floor(Math.sqrt(R*R-b*b));
 for(let b=0;b<=S;b++)for(let x=b;x*x+b*b<=R*R;x++)
   if(S*(x-b)+R*b>R*S)C++;
 if(N!==8*C+4*R*S+4*gcd(R,S)+1)throw Error(R);
 if(R===17 && (C!==10 || N!==901))throw Error('Pell rung');
}
```
