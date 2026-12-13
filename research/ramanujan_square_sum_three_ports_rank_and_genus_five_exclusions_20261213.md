# Three square-sum contacts: the rank test survives every finite exclusion

Starting from the atlas's [seeded forest graft](https://github.com/eliottcassidy2000/abstract-structures/commit/c29be59bf9b29b720e957b29d6b67fbf41ccc690), its [contraction ports](https://github.com/eliottcassidy2000/abstract-structures/blob/649bd118fda70aa9f04a5eb55f52fdf357070266/concepts/square-sum-endpoints/metagraph-contraction-ports.md), and the [conditional contacts in the October connection board](https://github.com/eliottcassidy2000/math/blob/fd3c33c9a478c055e3c6a2ebf2d05cb274dee851/05-knowledge/results/liouville_20261019_connection_board.md), ask when an insertion can meet **three** older labels *and no other older label*, inside an arbitrarily specified positive interval. The [two-contact conic and three-contact counterexample](https://github.com/eliottcassidy2000/abstract-structures/commit/88f0564746c068be5802d40a5d783f6079d2372a) show why the one-contact forest proof alone cannot decide this. The new step is that a fourth contact costs genus five. That turns every unwanted older contact into a finite exceptional set.

## Exact criterion for an unrestricted rank window

Let a,b,c be distinct positive rational labels and let D be any finite set of other distinct positive rational labels. For every nonempty open interval I inside the positive reals, there exist infinitely many rational t in I with

- t+a, t+b, t+c rational squares;
- t+d not a rational square for every d in D;
- t distinct from all old labels;

**if and only if** the elliptic curve E: y²=(x+a)(x+b)(x+c) has positive rational rank. Thus positive rank is precisely the criterion for filling *every* rank window, not for the existence of a single exceptional placement at rank zero. The rejection list may have arbitrary finite size. Clearing all denominators by one common square afterward gives actual integer labels and preserves both edges and nonedges of the old core. There is no claim of a uniform height bound or a theorem about all graphs of degeneracy three.

### Why positive rank supplies infinitely many candidate labels in every window

For any rational point P with y≠0, the standard tangent duplication formula shows x(2P)+a is a square; likewise for b and c. Explicitly translate the root −a to zero, set U=x(P)+a and B=(b−a)(c−a), and the formula is `x(2P)+a = ((U²−B)/(2y(P)))²`. This also follows by evaluating the tangent-line intersection identity at the root −a. The [November rank-three carrier](https://github.com/eliottcassidy2000/math/blob/fd3c33c9a478c055e3c6a2ebf2d05cb274dee851/05-knowledge/results/cullen_woodall_rank_three_20261130/CARRIER.md) uses the same duplication in the arithmetic progression model; the present statement allows arbitrary distinct anchors.

For a nontorsion P, all even multiples lie on the identity component of E(R) and are dense there, since this component is a circle and an element of infinite order generates a dense subgroup. The unbounded component contains points above every positive real x (all three roots of the cubic are negative). Thus even multiples give infinitely many distinct abscissae in every positive window. If rank is zero, infinitely many distinct contacts are impossible because any such t gives a rational point of E by multiplying the three square roots and E(Q) is finite.

### Why forbidding extra contacts does not cost density

For distinct offsets a₁,…,a_r, normalize and compactify the simultaneous square-root cover with function field
```
Q(x)(sqrt(x+a₁), …, sqrt(x+a_r)).
```
It is geometrically connected of degree 2^r: any nonempty subproduct of the linear polynomials has an odd valuation at one of its distinct zeros. Over the complex numbers there is inertia two at each finite branch point −a_i, and also inertia two at infinity (all the square roots have the same ramified uniformizer there; their ratios are square roots of local units with constant coefficient one). There is no other ramification. Riemann–Hurwitz gives 2g−2 = 2^(r−1)(r−3), so g is 0, 0, 1, 5 for one through four contacts. By [Faltings’ finiteness theorem](https://doi.org/10.1007/BF01388432), for each fixed d the four conditions at a,b,c,d hold for only finitely many rational labels t. The finite union of these sets does not exhaust any positive-rank window. The same proof gives a terminating search (without an effective stopping bound) by enumerating even multiples of a supplied nontorsion point and checking the rational square tests exactly. Distinct edge square roots can also be enforced against finitely many already used roots, which just excludes a finite set of t.

## An integer replay of one placement and the sharp boundary

Take required older labels 1,7,13 and unwanted labels 2,4. The curve after shifting x by 7 is Y²=X³−36X. The point (12,36) is nontorsion since its double has x=25/4, impossible for torsion on this integral short model by Nagell–Lutz. Its quadruple has X=1442401/19600. Thus t=1305201/19600 is in the window (66,67), has the three specified contacts and avoids the other two. Here the common scaling 19600=140² gives an exact induced placement.

By contrast, with fixed parents 1,2,3 no positive rational t works. Three rational squares in arithmetic progression of step one would give a rational right triangle of area one (legs w−u,w+u and hypotenuse 2v for square roots u,v,w). Fermat descent excludes it, and a square scaling does not change this obstruction. Thus the unconditional two-contact compiler cannot be extended to three merely by taking larger labels. The atlas's arithmetic-progression contact theorem is retained; the new features are arbitrary third-parent geometry, the exact rank-window criterion, and avoiding *all* unintended old neighbors.

## Replay of the displayed placement
```js
const sq=x=>{if(x<0n)return false;let a=0n,b=x+1n;while(b-a>1n){const m=(a+b)>>1n;if(m*m<=x)a=m;else b=m;}return a*a===x;};
const den=19600n, x=1305201n, old=[1n,2n,4n,7n,13n], yes=[1n,7n,13n];
for(const a of old)if(sq(x+a*den)!==yes.includes(a))throw Error('wrong contact '+a);
for(const a of yes)if(!sq(x+a*den))throw Error('not square');
if(!(66n*den<x&&x<67n*den))throw Error('wrong interval');
if(1201n**2n-7n*den!==x)throw Error('doubling');
for(const [r,g] of [[1,0],[2,0],[3,1],[4,5],[5,17]])if(2*g-2!==2**(r-1)*(r-3))throw Error('genus table');
console.log({scaledNew:x.toString(),contacts:yes.map(a=>(x+a*den).toString()),requiredRankWindow:'(66,67)'});
```
