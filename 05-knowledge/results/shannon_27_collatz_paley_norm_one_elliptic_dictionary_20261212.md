# Four distinct meanings of 27, with an exact Paley–elliptic bridge

December 12, 2026. This compares actual operations, not just cardinalities. The Collatz statements here do not prove a height or descent bound for other seeds.

## 1. Collatz: a three-step erasure clock, not a finite dynamical system

For the accelerated odd map with marked valuation word (a,b,c),
```
2^(a+b+c) T^3(n) = 27n + 9 + 3·2^a + 2^(a+b).
```
Subtracting two inputs in the same marked branch gives exactly three more factors of 3, since the denominator is a power of two. Thus three odd steps erase the input modulo 27 *conditional on knowing the same valuation word*. More generally r marked odd steps add r to the 3-adic valuation of a seed difference. There is no autonomous map on the residue classes mod 27: 27 and 81 agree mod 27, but their next odd values are 41 and 61.

The seed 27 starts 27,41,31,47 on the odd rail, so (a,b,c)=(1,2,1) and the map is (27n+23)/16 on its dyadic cylinder. Every n=27 mod 32 lies in this branch and returns to 20 mod 27 after those three odd steps. In single elementary steps, its own trajectory first goes below 27 at tick 96, peaks at 9,232, and reaches 1 at tick 111. Those real-size facts are not consequences of the modular erasure. See [Lagarias on the distinction between stopping times and the behavior of iterates](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/html/paper.html).

## 2. Odd-cycle geometry and the Pythagorean circle

The odd cycle C27 is an extremal degree-two graph at its diameter 13: there are two new vertices at each radius until all 27 are exhausted. The successor on Z/27 has order 27. On the additive group of F27, every nonzero translation has order three, so its successor graph is nine triangles, never the same 27-cycle. Both are ternary, but the cyclic tower has carries and the additive field tower does not.

For Pythagorean rotations over Z/(3^k), adjoining i with i²=−1 gives a norm-one group of size 4·3^(k−1): there are four points on the unit circle mod 3 and every point has exactly three lifts per step by the nonzero linearized equation. With t=6, the Cayley rotation z=(1+6i)/(1−6i)=(-35+12i)/37 comes from the primitive triple (12,35,37). It has v3(z−1)=1 and v3(z^(3^j)−1)=j+1 by the binomial expansion. It therefore has order 9 mod 27 and order 27 mod **81**. The 27-clock here sits one level higher than the Collatz erasure at mod 27.

## 3. Paley 27: what a binary adjacency block retains

Work in F=F3[α]/(α³−α−1). The defining cubic has no root over F3, hence F has 27 elements. Write L(x)=x³−x and Tr(x)=x+x³+x⁹. Then L has kernel F3 and image the trace-zero plane. The Paley adjacency matrix reads whether a difference from the additive table is a nonzero square, equivalently whether its multiplicative norm to F3 equals 1. It is a binary matrix with complementary off-diagonal entries, not an arbitrary binary matrix or a multiplication table.

Split the vertices into nine F3-cosets. Each diagonal block is a directed triangle. A block between two different cosets is a 3-by-3 circulant binary matrix from the three comparison signs χ(δ+a), a in F3. There are two unanimous nonzero coset differences and six split differences:
- If Tr(δ)=0, N(δ+a) is constant and equals L(δ) in F3. One coset difference is all positive, the reverse all negative.
- If Tr(δ)≠0, the signed norm row is split. The norm polynomial in a has quadratic coefficient Tr(δ), so its three entries sum in F3 to −Tr(δ). As the entries are ±1 and cannot all coincide, this identifies the majority: −Tr(δ).

The product of the three signs is χ(L(δ)), by multiplying δ+a. On unanimous blocks product and majority agree; on split blocks they are opposite. Thus either collapse gives the nine-vertex lexicographic tournament C3[C3], but the two collapses reverse every edge between distinct trace groups and leave the three internal triangles alone. A unanimous binary block has determinant zero; a split block has determinant 1 or 2 according to whether its circulant rows have one or two ones. The quotient forgets that integral distinction unless the marked comparison rule is saved.

## 4. The elliptic bridge: same three-cycle action and same 7-clock

Over F consider the nonsingular elliptic curve E: y²=x³−x−1. For each y in the null cone Tr(y²)=0, there are three x values, forming one F3-coset by the Artin–Schreier equation. The trace of 1 is zero. The null cone has nine elements (exact replay below), hence E has 27 affine points and one point at infinity. The automorphism τ(x,y)=(x+1,y) fixes infinity and freely cycles each of those nine triples, exactly as the unit translation on the Paley board. An equivariant matching of these triples exists as sets; it is not an identification of the elliptic group law with field addition. In particular E(F) has order 28 and no rational 3-torsion, so τ is not translation by an elliptic point.

More precisely the three nonzero rational 2-torsion points are (α+a,0), a in F3, and τ cycles them. On the order-seven point P=(2+2α,1) (numeric code [8,1] in the replay). The chord law gives τP=2P. Thus E(F) is C2²×C7 with τ rotating the nonzero 2-torsion and doubling the 7-part. Its nine affine orbits split as **1+2+6** according as only the 2-part, only the 7-part, or both parts are nonzero.

The Pythagorean circle over the *field* F is the norm-one circle in F_(27²) and is cyclic of order 28, also the size of E(F). The groups are not isomorphic: the circle has one nontrivial involution, E(F) has three. Yet the map z→z^9 on the circle also doubles its order-seven subgroup (9=2 mod 7). It fixes the whole order-four subgroup, rather than rotating the nonzero two-part. Thus the exact shared 7-clock is real, while the return geometry differs: the circle has four fixed points and eight triples, E has one fixed point and nine triples.

```js
const M=x=>(x%3+3)%3, V=Array.from({length:27},(_,i)=>[i%3,(i/3|0)%3,i/9|0]),id=a=>a.reduce((s,x,i)=>s+M(x)*3**i,0);
const add=(a,b,t=1)=>id(V[a].map((x,i)=>x+t*V[b][i]));
function mul(a,b){const Z=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)Z[i+j]+=V[a][i]*V[b][j];
 for(let i=4;i>=3;i--){Z[i-2]+=Z[i];Z[i-3]+=Z[i];}return id(Z.slice(0,3));}
const cube=a=>mul(a,mul(a,a)), T=a=>add(add(a,cube(a)),cube(cube(a))), norm=a=>mul(a,mul(cube(a),cube(cube(a))));
const L=a=>add(cube(a),a,-1), S=new Set(V.flatMap((_,i)=>i?[mul(i,i)]:[])), chi=a=>a===0?0:S.has(a)?1:-1;
const Q=[],B=[];for(let x=0;x<27;x++)for(let y=0;y<27;y++)if(mul(y,y)===add(L(x),1,-1))Q.push([x,y]);
for(let d=3;d<27;d+=3){const row=[0,1,2].map(i=>chi(add(d,i))),ns=[0,1,2].map(i=>norm(add(d,i)));B.push({d,T:T(d),L:L(d),row,ns,product:row[0]*row[1]*row[2]});if(row[0]*row[1]*row[2]!==chi(L(d)))throw Error("block");}
if(Q.length!==27||new Set(Q.map(x=>x[1])).size!==9||B.filter(q=>q.row.every(x=>x===q.row[0])).length!==2)throw Error("counts");

function inv(a){for(let i=1;i<27;i++)if(mul(a,i)===1)return i;throw Error("inverse");}
function Eadd(P,Q){if(!P)return Q;if(!Q)return P;const [x,y]=P,[c,d]=Q;
 if(x===c&&add(y,d)===0)return null;
 const l=x===c?inv(y):mul(add(d,y,-1),inv(add(c,x,-1))),r=add(add(mul(l,l),x,-1),c,-1),s=add(mul(l,add(x,r,-1)),y,-1);return [r,s];}
function mult(n,P){let x=null;for(;n;n--)x=Eadd(x,P);return x;}
const p7=Q.map(p=>mult(4,p)).find(Boolean),r7=[add(p7[0],1),p7[1]],f7=[2,4].find(k=>JSON.stringify(mult(k,p7))===JSON.stringify(r7));
if(mult(7,p7)||!f7)throw Error("seven");

console.log({blocks:B,affine:Q.length,p7,r7,f7,order2:Q.filter(p=>p[1]===0)});
```
