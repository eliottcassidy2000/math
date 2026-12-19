# Block-diagonal observation: how many correlation dimensions can extra marks recover?

## Original-source trace

Original [M60539.w264154, lines 105–115](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M60539.lean#L105-L115) matches [map_blockSum_fromBlocks, lines 111–121](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/C/CoordinateMatricesAndSubmoduleMapsPart2.lean#L111-L121). The two directions split a witness into the left and right components and combine two witnesses by Sum.elim, respectively. The theorem is about a **split input**. The adjacent column-join declaration uses a shared receiver and joins images instead; they are not interchangeable. Our [earlier two-port note](https://github.com/eliottcassidy2000/math/blob/c8efa2b614e/research/heraclitus-original-block-sum-seam-optimal-repair.md) measured the unsplit relation before observation. The new question is how much of that relation survives the two local maps and can be bought back by linear marks.

## Exact two-port theorem

Work over any field in finite dimensions. Let A≤X⊕Y, let X₀,Y₀ be its projections, and put I=A∩X, J=A∩Y. The shared quotient Q can be taken as X₀/I with an isomorphism Y₀/J→Q supplied by A. With quotient maps f,g we have A={(x,y): f(x)=g(y)} inside X₀⊕Y₀.

Observe the two coordinates through linear maps T,S. Set U=f(ker(T|X₀)), V=g(ker(S|Y₀)). In the two image spaces T(X₀), S(Y₀), the image of A is the equality relation on Q/(U+V): arbitrary lifts have f- and g-values that can be adjusted independently by U and V. Both quotient maps remain surjective. This identifies the hidden relation without choosing coordinates on the quotient.

Allow up to r left and s right extra scalar linear observations, each local to its own input coordinate. Define

    α=max(0,dim U−r),   β=max(0,dim V−s),   w=dim(U∩V).

Then the least possible number of lost shared dimensions is

    max(α,β,α+β−w).

In particular full preservation requires r≥dim U **and** s≥dim V, even when U=V. Conversely, to recover only part of the shared quotient, overlap between U and V can save some recorded dimensions.

### Proof of the budget law

After marks, the invisible subspaces U',V' obey dim U'≥α, dim V'≥β by rank-nullity on the original observation kernels. Also U'∩V'≤U∩V, giving the three lower bounds for dim(U'+V').

Conversely any U'≤U of codimension at most r is realized: take the left marks to be the quotient of f from ker(T|X₀) onto U/U' and extend the resulting linear functionals to X. The right side works the same way. Choose dimensions α,β and make the intersection attain min(α,β,w) by including that many common independent vectors from U∩V and extending on each side. No larger intersection can occur. This attains the formula.

### Local ranks are insufficient

Take A the diagonal in Q⊕Q for Q=F₂⁴, and let T,S be the quotient maps by two-dimensional subspaces U,V. These maps have identical local ranks whether U=V or U⊕V=Q. With just one extra mark at each port, the best surviving shared dimensions are respectively 3 and 2. Removing the marks leaves 2 and 0, respectively. Thus per-port ranks do not certify the quality of a joint lift.

The replay checks all 40,401 pairs of subspaces and exact surviving-dimension budgets on F₂⁴. The source claim is textually verified at both pins; the budget law is a separate vector-space theorem, not part of the original Lean claim. No Lean build or arithmetic Frobenius descent is asserted.

```js
const n=4, N=1<<n;
const dim=W=>Math.log2(W.length);
function sum(U,V){return [...new Set(U.flatMap(u=>V.map(v=>u^v)))].sort((a,b)=>a-b);}
function spaces(N){const all=new Map([['0',[0]]]);for(const W of all.values())
  for(let x=1;x<N;x++)if(!W.includes(x)){let V=sum(W,[0,x]);all.set(V.join(),V);}return [...all.values()];}
const all=spaces(N), inside=all.map(W=>all.filter(A=>A.every(a=>W.includes(a))));
let checked=0;
for(let i=0;i<all.length;i++)for(let j=0;j<all.length;j++){
 const U=all[i],V=all[j], w=dim(U.filter(x=>V.includes(x))), u=dim(U),v=dim(V);
 for(let a=0;a<=u;a++)for(let b=0;b<=v;b++){
  let best=n+1;
  for(const X of inside[i])if(dim(X)===a)
   for(const Y of inside[j])if(dim(Y)===b)best=Math.min(best,dim(sum(X,Y)));
  if(best!==Math.max(a,b,a+b-w))throw Error("minimum");checked++;
 }
}
console.log({spaces:all.length,checked});
```
