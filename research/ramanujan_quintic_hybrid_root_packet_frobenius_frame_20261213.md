# One quintic packet plus two roots is a canonical Frobenius frame

[The archived golden trace quintic](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/golden_quintic_recursive_colors_20261203/PACKET.md) uses one designated packet of four regular five-vertex orientations. A marked board and a root suffice there because its actual root group is affine. [Kaczynski's cubic observer](https://github.com/eliottcassidy2000/math/commit/a28be70892c977f8eff719eefa7a591f6435bfd3) and [Euler's projective comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0) instead use three distinct packets and work for the full root group S₅. Here is a mixed-format inverse: **one packet and two distinct roots determine the same frame**, canonically, for all five irreducible quintic group types.

## Frame translation, without choosing a golden slope

Let X be the five roots and Y the six Sylow-5 subgroups of S₅, or equivalently the unordered pairs of complementary undirected pentagons. Distinguish P in Y. Its stabilizer is the affine normalizer N(P) = C₅ ⋊ C₄, sharply 2-transitive on the roots. This is the standard sextic setting of [Dummit, *Solving solvable quintics*](https://site.uvm.edu/ddummit/files/2021/04/Solving_Solvable_Quintics__Math_Comp_57_no195_1991__pp_387_401.pdf). The translation subgroup P acts freely on the other five packets: a nonidentity element fixing Q would be in the unique Sylow-5 subgroup Q of N(Q), hence P = Q. Thus N(P) acts transitively on the five earlier unlabelled alternatives.

For Q ≠ P, the intersection N(P) ∩ N(Q) has order four. In affine coordinates, the projection of this group to the multiplier group is an isomorphism (the kernel would be a translation). A generator has multiplier of order four and fixes exactly one root x. All powers fix x as well, and the intersection is exactly the full order-four stabilizer of x in N(P). This defines a canonical label Q ↦ x relative to P. It is equivariant and surjective, because N(P) is transitive on the roots, so it is a bijection of five-element sets. No arbitrary labelling or scalar eigenbasis enters the map.

The map sends the ordered packet triple (P,Q₁,Q₂) to (P,x₁,x₂), and its inverse takes the unique two alternative packets labelled by x₁ and x₂. Sending one such hybrid frame to another specifies the entire root permutation. An explicit coordinate inverse: choose arbitrary translation coordinates on the two marked packets and solve the two affine interpolation equations for slope and offset. Changing either coordinate choice yields the same actual permutation. An unmarked packet alone loses the 20 affine permutations. Adding only one root leaves the four multipliers. Adding two distinct roots leaves none.

## Scalar and Euler consequences

Write F(g) for the fixed-packet count and R(g) for the fixed-root count. The canonical conversion gives the pointwise identity
```
F(g)(F(g)−1)(F(g)−2) = F(g) R(g)(R(g)−1) = 120 · 1[g = identity].
```
At good primes the last condition means complete splitting. Averaged over primes by Chebotarev, both sides are 120 / |G|; the new presentation needs only one packet, at the price of two root reads. All five group types remain separated. It is still degree three, and the degree cannot be lowered by mixing these two scalar counts: for A₅ and S₅ the five first/second moments of R and F are 1, 1, 2, 2, 1 (the mixed moment is last). Both actions are 2-transitive on each set separately, and transitive on X × Y because each packet stabilizer is transitive on X. For the A₅ packet action, the translation group in its stabilizer is already transitive on the five alternatives. Burnside counting gives the stated moments.

The equivalence also matches all cycle lengths of every individual permutation, not merely fixed-point counts. In any root subgroup G the hybrid carrier is a disjoint union of 120/|G| copies of its regular action. Therefore it gives the same unramified Frobenius Euler polynomial, including prime-power coefficients, as the three-packet carrier. This has no new zero estimate, does not remove the integral 5-adic carry in the polarized golden model, and has no implication for the Hamilton-path count of a Chan–Pak witness.

## Exact replay
```js
const roots=[0,1,2,3,4], perms=L=>L.length?L.flatMap(x=>perms(L.filter(y=>y!==x)).map(p=>[x,...p])):[[]];
const all=perms(roots), mul=(a,b)=>b.map(i=>a[i]), inv=a=>roots.map(x=>a.indexOf(x)), k=a=>a.join(''), c=(a,b)=>mul(mul(a,b),inv(a));
const t=[1,2,3,4,0], power=[t];for(let i=1;i<4;i++)power.push(mul(t,power[i-1]));
const conjugate=(a,P)=>P.map(x=>c(a,x));
const key=P=>P.map(k).sort().join('|'), pack=[...new Map(all.map(a=>{const P=conjugate(a,power);return[key(P),P]})).values()];
const fixes=(g,P)=>key(conjugate(g,P))===key(P);
const action=(g,P)=>pack.findIndex(Q=>key(Q)===key(conjugate(g,P)));
const a=(x,m)=>{if(!x)throw Error(m)};
a(pack.length===6,'six packets');
const bij=pack.map((P,i)=>pack.map((Q,j)=>{
 if(i===j)return -1;
 const H=all.filter(g=>fixes(g,P)&&fixes(g,Q));
 const X=roots.filter(x=>H.every(h=>h[x]===x));a(H.length===4&&X.length===1,'unique root');
 return X[0];
}));
let checks=0;for(const g of all){
 const R=roots.filter(i=>i===g[i]).length,F=pack.filter(P=>fixes(g,P)).length;
 a(F*(F-1)*(F-2)===F*R*(R-1),'hybrid character');
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j){
   a(bij[action(g,pack[i])][action(g,pack[j])]===g[bij[i][j]],'equivariance');checks++;
 }
}
a(bij.every(b=>new Set(b).size===6),'every root');
console.log({equivariance:checks,characters:all.length});
```
