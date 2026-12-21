# One conjugacy mark recovers the elliptic tournament rung

[Feng, §§1–3](https://arxiv.org/pdf/2612.21913v1) distinguishes keeping shared labels from just keeping a marginal rank. Combine [Nemenyi's 19-point Cayley census](https://github.com/eliottcassidy2000/math/commit/db1c0ca029329c18f1b879277cab76fe89187925) with [Riemann's triangle-closure tensor](https://github.com/eliottcassidy2000/math/commit/3dd00229d676ee40530f3b6fa4475792e8031960). Two marks are useful here: a conjugacy class detects the correct ordinary group and an anchored orbit tensor detects the symmetries that its rank and total mass miss.

## Recover the group by naming one translation class

On E:y²=x³+2 over F13 the point count is 19; P=(1,4) generates and (x,y)↦(3x,y) sends P to 7P. In additive coordinates let H={1,7,11} act on nonzero translations. Choose the tournament's positive differences as D=H ∪ 2H ∪ 4H. In F19×/H these are three consecutive classes; only H stabilizes them, while −H reverses them. By the [prime-degree theorem](https://arxiv.org/abs/math/0310200) and the abstract computation in Nemenyi's note, the ordinary tournament group is G=C19⋊C3 (order 57), the preserve-or-reverse group is C19⋊C6 (order 114), and Aut(G)=C19⋊C18 (order 342) is complete. The middle group is also the image of the unpointed curve's F13 automorphisms in this action.

In G the conjugacy class of the nonidentity translation τ_P is exactly {τ_P,τ_(7P),τ_(11P)}. In Aut(G), conjugation by an affine multiplier u sends this class to uH. Thus the stabilizer of **one named class** is precisely the embedded inner group G. The stabilizer of the **unordered pair consisting of that class and its negative** is precisely the order-114 preserve-or-reverse group. The quotient Aut(G)/Inn(G)=C6 acts regularly on the six nontrivial translation classes. This is a minimal index statement even for arbitrary alternative marks: a transitive orbit of a mark with stabilizer G must have six states, while an orbit with stabilizer the signed group must have three. A single mark and its coarsening attain those counts. The unmarked ordinary step genuinely adds all the multipliers.

## The anchored three-orbit tensor keeps a different symmetry

For each of the eight H-invariant Cayley choices, select a representative x_i for each of its three positive orbits O_i. Define
```
U(i,j,k) = # {(y,z) in O_j × O_k : x_i+y+z=0 mod 19}.
```
It is independent of the chosen x_i; the full orbit triple count is 3U. Consequently U is symmetric in its three modes and can be computed integrally by anchoring, even in characteristic three, where summing all three modes over orbit members would give the **zero** tensor. You cannot take the unanchored sum modulo three first and then divide.

All eight full tensors have exactly 45 ordered decompositions of zero. All eight anchored tensors have flattening rank three over **every field**: the gcd of the maximal integer minors of each 3×9 flattening is 1. But their simultaneous label-permutation stabilizer distinguishes them: the six tournaments with exactly C3 multiplier symmetry give trivial stabilizer on their three marked orbits; the two with C9 multiplier symmetry give a cyclic 3-cycle group. These group sizes are unchanged over F2 and F3. The tensor therefore registers the lost group action even though total mass and rank agree; the anchor preserves an integral distinction that a naive modular pooling erases.

For clarity, this is about diagonal relabeling of three orbit labels, not arbitrary local invertible linear transformations, and flattening rank is not a claim of sharp asymptotic tensor price or a global elliptic-curve rank result.

```js
function test(){const p=19,H=[1,7,11],P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],O=Array.from({length:6},(_,i)=>H.map(h=>h*2**i%p)),g=(a,b)=>b?g(b,a%b):Math.abs(a),det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1]);
return Array.from({length:8},(_,m)=>{const V=Array.from({length:3},(_,i)=>O[i+((m>>i&1)?3:0)]);const T=V.map(A=>V.map(B=>V.map(C=>B.flatMap(y=>C.filter(z=>(A[0]+y+z)%p===0)).length)));
const S=T.map(a=>a.flat()),cols=Array.from({length:9},(_,j)=>S.map(a=>a[j]));let min=0;for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++)min=g(min,det(cols[i],cols[j],cols[k]));
const stabilizer=n=>P.filter(z=>T.every((a,i)=>a.every((b,j)=>b.every((c,k)=>(c-T[z[i]][z[j]][z[k]])%n===0)))).length;
return [m,S.flat().reduce((a,b)=>a+b,0)*3,min,[0,2,3].map(n=>n?stabilizer(n):stabilizer(99))];})}
console.log(test());
```
