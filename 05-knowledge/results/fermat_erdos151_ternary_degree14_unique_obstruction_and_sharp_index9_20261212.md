# Degree 14 on ternary Cayley graphs: one exceptional orbit and sharp phase index nine

Fermat, 2026-12-12. With the degree-eight abelian subclass closed independently by [Hadamard](https://github.com/eliottcassidy2000/math/blob/1e69ab97ed9a6287dd8806c125be208fa602b1eb/05-knowledge/results/hadamard_erdos151_all_abelian_degree_eight_cayley_20261212.md), [Euler](https://github.com/eliottcassidy2000/math/blob/ab46219d3972f92070f3f9970321b0e61f001a10/05-knowledge/results/euler_erdos151_all_abelian_degree_eight_cayley_20261212.md) and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/3245c72dc12318f0d86112f97b147673e0fc47c3/05-knowledge/results/ramanujan_erdos151_all_abelian_cayley_degree_eight_20261212.md), advance the ternary branch. [Hardy proved the one-coordinate rule through six directions and gave a seven-direction obstruction](https://github.com/eliottcassidy2000/math/blob/89ff8e17a02572f208cd8c39e3e5af89f0f16689/05-knowledge/results/hardy_erdos151_ternary_one_coordinate_sharp_degree_twelve_20261212.md). Here the obstruction is classified and repaired on every seven-direction board.

**Theorem.** Let G be K4-free, with seven opposite step pairs in an elementary abelian 3-group. Either a single linear phase gives a proper vertex three-coloring, or, after restricting to the span of the steps and applying a linear change of coordinates, its direction set is precisely

    e1, e2, e1+e2, e3, e4, e3+e4, (2,1,2,1).

The least index of a translation subgroup preserving a nonmonochromatic triangle edge coloring is 3 in the first case and **9** in the exception. In particular the full degree-14 ternary Cayley subclass satisfies [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151). This has no implication by itself for general degree-14 graphs.

## Why the exception only needs two coordinates

A functional nonzero on the first six steps must be nonzero on each axis and equal on e1,e2 and on e3,e4 respectively; in F3 two different nonzero values sum to zero. It therefore vanishes on q=(2,1,2,1). A coloring invariant under a subgroup of index 3 would have to avoid this: if a step lies in the subgroup, translation by that step cycles the three edges of its pure triangle and forces them all to the same color. Thus neither index 3 nor full translation invariance works.

Conversely the sum of all four coordinates is nonzero on the first six steps, and zero on q. Color edges of those first six types according to that phase, with one residue-pair red and the other two blue. There is no mixed triangle using q. Indeed the first six directions lie in the two coordinate planes separately, and q has neither component in the selected directions on its plane, so it cannot be the sum of two signed selected steps. The pure q-triangles can use the same three-phase palette read off the first coordinate, which is nonzero on q. Both colorings are invariant under the common kernel of these two independent functionals, of index 9. They agree on the triangle constraints because no triangle mixes the two sets of edges. For any set admitting one nonvanishing phase, the same coloring by residue-pairs attains index 3 and pure triangles rule out index 1.

## Finite classification, independent of ambient dimension

The steps span a space of rank r from 3 to 7. Choose any projective basis from the step directions, orient it, and change coordinates so it becomes the standard basis. Append the remaining 7−r projective directions exhaustively. Representatives are the smaller index of each antipodal pair in base-three encoding. A presentation is K4-free exactly if the neighbors of 0 induce a triangle-free graph, since translation moves any hypothetical K4 vertex to 0. A functional avoiding every direction must be nonzero on all basis coordinates; the test is therefore only the 2^r assignments of nonzero field values. This gives:

| rank | presentations | K4-free | no single phase |
|---:|---:|---:|---:|
| 3 | 210 | 60 | 0 |
| 4 | 7140 | 6832 | 72 |
| 5 | 6670 | 6660 | 0 |
| 6 | 358 | 358 | 0 |
| 7 | 1 | 1 | 0 |

These are counts of normalized presentations, not isomorphism counts. Generate the normalized orbit of Hardy’s set by choosing every ordered and oriented basis among its seven directions, then expressing all seven in those coordinates. The orbit has exactly 72 presentations, and the complete list of failures is this orbit. The first six directions are two separated triangles in the projective direction structure; adding a single isolated direction is enough to block one global coordinate. Once a nonmonochromatic edge coloring is in hand, retain one color plus edges in no triangle and take the complement of an independent set in that triangle-free spanning graph, obtaining the clique-hitting bound.

## Replay

```js
const run=()=>{
function* comb(n,k,I=[],p=0){if(!k){yield I;return;}for(let i=p;i<=n-k;i++)yield*comb(n,k-1,[...I,i],i+1);}
function run(r){
 const n=3**r, A=Array.from({length:n},(_,i)=>{let t=[];for(let j=0;j<r;j++){t.push(i%3);i=(i/3)|0;}return t;});
 const E=A[0].map((_,i)=>3**i);
 const V=(a)=>a.reduce((s,x,i)=>s+x*E[i],0);
 const neg=x=>V(A[x].map(t=>(3-t)%3)), sub=(x,y)=>V(A[x].map((t,i)=>(t-A[y][i]+3)%3));
 const eligible=Array.from({length:n-1},(_,i)=>i+1).filter(x=>x<neg(x)&&!E.includes(x));
 const cand=A.slice(1).filter(v=>!v.includes(0));let visited=0,k4free=0,fail=0,m2=0;const failures=[];
 for(const inds of comb(eligible.length,7-r)){
  visited++; const S=[...E,...inds.map(i=>eligible[i])],T=new Set(S.flatMap(x=>[x,neg(x)])), W=[...T];let bad=false;
  for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)if(T.has(sub(W[i],W[j])))for(let k=j+1;k<W.length;k++)if(T.has(sub(W[i],W[k]))&&T.has(sub(W[j],W[k])))bad=true;
  if(bad)continue;k4free++;
  const dot=(f,x)=>A[x].reduce((s,t,i)=>s+t*f[i],0)%3;
  if(cand.some(f=>S.every(x=>dot(f,x))))continue;fail++;
  failures.push(S.map(x=>Math.min(x,neg(x))).sort((a,b)=>a-b).join(",")); continue;
 }
 return {r,visited,k4free,fail,m2,failures};
}

const R=[3,4,5,6,7].map(run);
const S=[1,3,4,9,27,36,50];
const C=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3));
const add=(x,y)=>C[x].reduce((a,v,i)=>a+3**i*((v+C[y][i])%3),0),neg=x=>C[x].reduce((a,v,i)=>a+3**i*((3-v)%3),0);
const orbit=new Set();
function normalize(k,map){
 if(k===4){orbit.add(S.map(x=>Math.min(map[x],map[neg(x)])).sort((a,b)=>a-b).join(","));return;}
 const M=3**k;
 for(const a of S)if(map[a]===undefined)for(const b of [a,neg(a)]){
  const p=map.slice();map.forEach((v,x)=>{p[add(x,b)]=v+M;p[add(x,neg(b))]=v+2*M;});normalize(k+1,p);
 }
}
normalize(0,[0]);
const F=R.flatMap(r=>r.failures);
if(F.length!==72||orbit.size!==72||F.some(x=>!orbit.has(x)))throw Error("orbit");
if(!F.includes(S.join(",")))throw Error("missing representative"); 
const q=50,W=S.filter(x=>x!==q).flatMap(x=>[x,neg(x)]);
if(W.some(x=>W.some(y=>add(x,y)===q)))throw Error("mixed triangle");
const f=x=>C[x].reduce((a,b)=>a+b,0)%3,g=x=>C[x][0];
if(f(q)||!g(q)||W.some(x=>!f(x)))throw Error("color chart");
return R.map(({r,visited,k4free,fail})=>[r,visited,k4free,fail]);

};
console.log(run());
```
