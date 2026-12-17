# Petersen register: exact linear stretch at every depth

[Shannon's recursive register](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md) found the pointwise minimum 3^r|x| for an identified original bridge word x, and worst-case stretch 4/3 at one round for locally linear sections. **The exact optimum is 4/3 at every depth r≥1, even allowing arbitrary nonlocal linear sections from the original cycle code.** This is the iterated 75-edge coarse register, not the paper's 300-edge spherical write.

## The lower bound already forces locality at the first round

Project any depth-r section to the first level. Every further lift multiplies weight by at least 3 at each round, so the ratio of the depth-r section is at least the ratio of this first-round section. It suffices to rule out a first-round improvement by a nonlocal linear rule.

At an old vertex v, an input with zero bridge pattern leaves just two ring choices, empty or all six edges. On a Petersen five-cycle avoiding v, taking the latter would cost at least 15+6=21, above the 4/3 budget of 20. Thus any first-round rule at or below stretch 4/3 vanishes on the ring for every five-cycle avoiding v. **Those pentagons span the four-dimensional local kernel.** For the lexicographic KG(5,2) chart below at vertex 0, the six edge masks are 4336, 5672, 8600, 10048, 19136, 19480; their binary rank is 4. The full local kernel also has rank 4; transitivity gives the statement at every vertex. Linearity now implies that the ring rule factors through the bridge pattern at v. It is locally linear on every ring, so Shannon's first-round minimax lower bound applies. In particular, even the nonlocal candidate class has no new first-round minimizers at threshold (the previously found locally linear ones remain).

## A single persistent rank-two port per original vertex

For a binary local bridge pattern, choosing the short arc on all three active patterns is nonlinear: their sum is the ring. A linear rule can choose the long arc for exactly one of the three active patterns. Call that the charged pattern and label it by its excluded port. At the excluded port, the three nonzero original patterns yield the three nonzero even local patterns: in the charged pattern both ring edges are used; in the other two patterns the bridge is used with opposite ring edges. Thus that port still carries the original two-dimensional pattern space bijectively.

At each of the other two ports the local image has rank one. The pattern without the bridge vanishes there, and the other two use the same pair (changing one to the long arc reverses which ring edge is used). Spacer vertices have degree two. Hence **one port, and only one, needs another rank-two choice** for each original vertex at each recursive round. At rank-one ports choose a shortest lift on the single live nonzero pattern (a compatible linear rule can always be extended on the unused patterns). At the rank-two port any one original pattern can be charged next, via the inherited bijection. Therefore for arbitrary charge lists h_i on the ten original vertices we can build a linear depth-r section with exact weight
```
3^r |x| + 2 Σ_(i=1)^r 3^(r−i) C_i(x),
```
where C_i counts the original vertices whose named active pattern equals the charge h_i. This is the actual transported local rank-two state, not a fresh choice after seeing x.

## A two-phase schedule that works forever

Number the ten old vertices by the lexicographic 2-subsets of {0,1,2,3,4}. At each vertex number ports 0,1,2 by increasing neighbor. Take one charge list at the first round, then use the second list on the surviving rank-two port forever:
```
h₁ = [0,0,1,0,2,2,0,1,1,0]
h₂ = [1,2,0,1,0,1,2,2,0,1].
```
The exact finite certificate is **2C₁(x)+C₂(x)≤|x| for all x**. Thus every finite r has stretch at most
```
1 + (2C₁+(1−3^(1−r)) C₂)/(3|x|) ≤ 4/3.
```
Equality is already forced by the first-round projection lower bound. The estimate works for every depth without trying a fresh optimization at each refinement: a finite two-pattern schedule controls the infinite family. It does not assert that the palette and projective sheet bits are coupled.

## Replay (JavaScript)

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],I=V.map(()=>[]);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){
  I[i].push(E.length);I[j].push(E.length);E.push([i,j]);
}
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const rank=A=>{const M=[];for(let x of A)while(x){
 const i=31-Math.clz32(x);if(M[i])x^=M[i];else{M[i]=x;break;}}
 return M.filter(Boolean).length;
};
const h=[[0,0,1,0,2,2,0,1,1,0],[1,2,0,1,0,1,2,2,0,1]];
const K=[],P=[];let checked=0,tight=0;
for(let x=1;x<1<<15;x++){
 const n=wt(x), T=I.map(L=>L.reduce((s,e,j)=>s|(x>>e&1)<<j,0));
 if(T.some(t=>wt(t)%2))continue;
 if(T[0]===0){K.push(x);if(n===5)P.push(x);}
 const C=h.map(H=>T.reduce((s,t,j)=>s+Number(!!t&&(7^t)===(1<<H[j])),0));
 if(2*C[0]+C[1]>n)throw Error([x,C]);
 if(2*C[0]+C[1]===n)tight++;
 checked++;
}
if(checked!==63||!tight||rank(K)!==4||rank(P)!==4||P.length!==6)throw Error('certificate');
```

Archive connections: [independent projective sheet and palette](https://github.com/eliottcassidy2000/abstract-structures/blob/7e67e3b6998ce9fc361561a765a87b3ac3aa812a/research/golden-geodesic-independent-sheet-and-palette-holonomy.md) (keep distinct channels, here rank-one ports versus the one persistent rank-two port); [graphic physical deficit shells](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md) (bound actual named seam state, not independently chosen shadows); [ordinary-leg barcode transport](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38457ee677e7b4b7535e3180ba3cd5cedcf4b4f4/research/project03-ragged-overlap-one-moving-leg-exact-price.md) (use the same named basis before and after transport, here by the unique full-rank port). None transfers the numerical stretch to the arithmetic or spherical models.
