# Mixed-exponent socle reserves and marked tournament flips

23 December 2026. Reading note 000213, [A Proof of the Additive Basis Conjecture](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof), especially its [linear-form full-product theorem](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/tex/forms.tex), [group-ring criterion](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/tex/groups.tex), and the actual [factor-borrowing proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/tex/levels.tex). The source proves 2(p−1) bases suffice for a full product in the uniform characteristic-p truncated algebra. Here the additional higher p-power depth is paid by **coordinate-specific reserves rather than by repeating all bases**. This is pure finite group algebra, with an application to tournament orientations that retains the total number of physically changed arcs.

## 1. The exact mixed reserve theorem

Let G=direct sum_i C_(q_i) with q_i powers of p at least p, i=1,...,d. Choose named cyclic generators g_i and put D=sum_i(q_i−1). A multiset contains:
- r=2(p−1) labelled generating sets of G;
- q_i−p further copies of g_i for each i.

Then it contains a subset of exactly D labelled elements whose product of differences in F_p[G] is a nonzero multiple of sum_(g in G) X^g. Consequently the chosen D elements themselves are an additive basis, and all coordinates can be realized simultaneously by one subset of this fixed bank. For p=2 only ONE generating set is needed. The total input size when each generating set has d elements is D+(p−1)d for odd p, or D for p=2.

Proof. Write x_i=X^(g_i)−1. The group ring is the truncated polynomial ring A=F_p[x_1,...,x_d]/(x_i^(q_i)). Its largest surviving total degree is D. For any vector v with coordinates b_i, the initial degree-one part of X^v−1 is sum (b_i mod p)x_i. Each generating set projects onto G/pG and contains d elements giving a basis. Apply the source linear-form theorem at exponent p to the resulting 2(p−1) bases of linear forms. It selects precisely (p−1)d forms such that the coefficient of product x_i^(p−1) in their product is nonzero. At p=2 one basis already works: this coefficient is the permanent, equal to the nonzero determinant in characteristic two.

Multiply the true group-ring factors of these selected elements and the q_i−p copies of x_i. The total lowest possible degree is D, so all higher terms vanish. A degree-(p−1)d monomial in the initial-form product survives the reserves iff each exponent is at most p−1, hence iff every exponent is exactly p−1. The only surviving term is a nonzero multiple of product x_i^(q_i−1), which equals sum_(g in G) X^g by the geometric-series identity at q_i a p-power. Its entire support consists of subset sums. No change-of-basis is asserted for the mixed-exponent truncated ring. The low-degree basis change is inside the uniform exponent-p quotient only; the named deeper variables stay fixed.

The reserve size is sharp in the equal-frame example, where an additive basis must contain q_i−1 copies of each coordinate generator. Compared to taking 2(max q_i−1) bases, the theorem does not charge every low-exponent coordinate for the most expensive high coordinate.

## 2. Robust deletion

For t>=0 deletions and odd p, take r=2(p−1)+max(0,t−1) generating sets and reserve q_i−p+t copies for each i with q_i>p, zero reserve for q_i=p. After deleting at most t marked elements, the remaining base projection has at least
```
r*codim(W)−t >= 2(p−1)*codim(W)−1
```
outside each proper subspace W (the t=0 case is immediate). The source theorem has exactly this slack, so a full exponent-p product still exists. The remaining high reserves suffice. At p=2 use r=t+1, so at least one full basis remains. After any such deletion the D-element socle certificate is reconstructed from the surviving bank. This is a deletion-aware subset-sum existence theorem, not a cryptographic attack or claim about implementation security.

The source group-criterion threshold by itself does NOT force a full-length degree-D product. For instance G=C4, E={1,2,2,2,2}: outside the zero subgroup are five elements =2D(G)−1; outside C2 is one =2D(C2)−1. It is an additive basis but every product of three difference factors is zero (only one has degree one, all the others degree two). The named reserve distinguishes covering all residues from realizing a full-length socle product. The group's actual shorter product (X−1)(X²−1)=x³ does equal the socle. This is why mixed-depth product selection cannot simply infer uniform full length from all-quotient cover criteria.

## 3. Tournament application: all degree residues plus a flip-count modulus

Fix p prime, q=p^a, t>=0. Let n be odd, p not dividing n, and let
```
r=2(p−1)+max(0,t−1) for odd p, or t+1 for p=2,
R=q−p+t if q>p, otherwise 0.
(n−1)/2 >= r+R.
```
There is a labelled tournament T0 on n vertices such that, even after forbidding any t individual arcs from being reversed, every prescribed outdegree residue vector mod p with the correct total and every prescribed number of reversed arcs mod q are attained simultaneously by some tournament obtained from T0.

Proof by a literal decomposition of K_n. Put n=2s+1, vertices infinity and Z_(2s). For i=0,...,s−1 take the Hamilton cycle
```
infinity, i, i−1, i+1, i−2, i+2, ..., i−(s−1), i+(s−1), i−s, infinity.
```
These edge-disjoint cycles cover K_n: the consecutive finite pairs have sums 2i−1 or 2i mod 2s, accounting for all s pairs with odd sum and s−1 nonloop pairs with even sum; the two infinity edges cover each remaining vertex once. Orient each cycle consistently around itself. Use r cycles as generating frames and R further cycles as reserves.

The relevant group is V⊕C_q, where V is the sum-zero hyperplane of F_p^n. A single arc reversal i→j has mark (e_j−e_i,1), measuring actual degree changes and physical reversal count. The n marks of any chosen Hamilton cycle generate: modulo p their incidence part spans V by the tree edges, and the sum of all marks is (0,n), nonzero in the last coordinate because p does not divide n. Thus they form a basis of the quotient by p, and a generating set of the full group. In a reserve cycle reverse either the entire cycle or none: its degree change is exactly zero, physical flip count n. Since n is a unit modulo q, this is a named cyclic generator of the high-order coordinate. The r generating cycles and R reserve cycles are edge-disjoint, so choosing any subset of atomic actions reverses each physical arc at most once. A forbidden arc deletes at most one generating item or one reserve-cycle action. Apply §2 and decode the desired degree difference relative to T0 and the desired flip-count residue.

The selected certificate has at most D=(p−1)(n−1)+q−1 atomic actions; before deletion, the fixed full socle product selects (p−1)n single-edge items and q−p entire reserve cycles (or p=2's corresponding count), so physical reversals never exceed n(q−1) when using that certificate. The theorem is a joint modular control result for one baseline, not a claim about Hamilton path count or exact minimal order. It is distinct from the companion network note's outdegree-only orientation theorem and from the peer's sharp complete-graph score threshold.

## 4. Exact replay

For p=2, q=4,n=7 the one-frame/two-reserve construction realizes all 256 states. For q=4,n=11, two frames and three reserves realize all 4096 states even under any one of the 55 individual physical edge forbiddances; checked all 56 cases including no forbidden edge. At q=8,n=15 one frame and six reserves give all 131072 states. Bitset subset-sum replay:
```js
function cycles(n){let s=(n-1)/2,a=[];for(let i=0;i<s;i++){let v=[n-1,i];for(let j=1;j<s;j++)v.push((i-j+2*s)%(2*s),(i+j)%(2*s));v.push((i-s+2*s)%(2*s));a.push(v.map((x,j)=>[x,v[(j+1)%n]]))}return a}
function test(n,q,r,R,robust){let C=cycles(n),all=C.flat().map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(","));if(new Set(all).size!==n*(n-1)/2)throw "Walecki";let actions=[];
for(let t=0;t<r;t++)for(let [i,j] of C[t])actions.push([(i===n-1?0:1<<i)^(j===n-1?0:1<<j),1,[[i,j].sort((a,b)=>a-b).join(",")]]);
for(let t=r;t<r+R;t++)actions.push([0,n%q,C[t].map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(","))]);
let M=1<<(n-1),checked=0;
for(let bad of robust?[null,...all]:[null]){let set=new Uint8Array(M*q);set[0]=1;for(let [a,b,e] of actions){if(e.includes(bad))continue;let next=set.slice();for(let i=0;i<M*q;i++)if(set[i])next[(((i%M)^a)+((Math.floor(i/M)+b)%q)*M)]=1;set=next;}if(set.some(x=>!x))throw "coverage "+bad;checked++}return {n,q,states:M*q,checked}}
console.log(test(7,4,1,2,false),test(11,4,2,3,true),test(15,8,1,6,false));
```

## 5. Three archive links and reading scope

- [Cubic weighted torsion, tetrahedron and Fermat prism](https://github.com/eliottcassidy2000/math/blob/034074ccefdce53ebd56c188afbbe7c2e31eeada/research/shannon-gilbreath-cubic-weighted-torsion-fermat-prism.md) distinguishes a single high-order Smith direction from ordinary unit directions. Here it receives its own reserve, instead of inflating every generating frame.
- [Signed cycle-gain gcd and vertical torsion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/comparison-graph-gcd-holonomy-and-vertical-torsion.md): the Hamilton cycle is a pure vertical marked direction when degree flux cancels; in the present model n is invertible on that direction.
- [Abelian Frobenius character-path gluing](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f3f77e3d981a2a6bf350ce979349d78f48abf6fa/sources/abelian-clocks-maximal-frobenius-order-cyclic-character-paths.md) keeps the actual depth of each local cyclic factor, as the mixed reserve does here. This is a finite group-ring model, not global arithmetic Frobenius descent.

Reading coverage: the source note's mathematical exposition, introduction, open cases, factor climbing and abstract two-level chain lemma, p-group criterion, full-product theorem and consequences were read in TeX. We have not run its Lean formalization or independently checked every cited prior result. The mixed reserve theorem uses the cited linear-form theorem; all new deductions above are explicit, and the finite replay is separate corroboration.
