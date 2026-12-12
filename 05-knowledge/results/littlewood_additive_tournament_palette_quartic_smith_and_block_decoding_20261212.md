# Beyond two arc values: the four-cycle reader has exactly one Smith factor 2

December 12, 2026. The binary [rooted four-cycle cut code](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) uses connectivity of the line graph. For a general additive arc palette, the observation graph is signed and its unbalanced cycles matter. This gives an exact dictionary for one version of the p-option tournament question.

## Model and universal kernel

Take a complete graph on n≥4 labeled vertices and an abelian additive group A. Each ordered edge has a label a_uv in A with a_vu=−a_uv. A vertex gauge sends a_uv to a_uv+t_u−t_v; oriented four-cycle sums are unchanged. Normalize a chosen root star to zero. There are then M=binom(n−1,2) independent leaf labels (use one fixed orientation for each leaf edge).

For distinct leaves u,v,w, the rooted four-cycle r,u,v,w,r reads x_uv+x_vw. Orient a leaf triangle cyclically and call its variables a,b,c. The three rooted reads are `a+b,b+c,c+a`. Setting them all to zero forces a=b=c and 2a=0. Any two incident leaf edges lie in a leaf triangle; the leaf line graph is connected. Thus the full rooted reader's kernel consists exactly of a single common value in A[2], the subgroup killed by doubling. The common value is independent of orientation and is invisible to unrooted four-cycles too. Over odd cyclic palettes it is zero. Over the binary palette it is the familiar global reversal bit in the sign-ratio coordinates.

## Exact integral lattice and arbitrary observation banks

The integral row lattice, using the M fixed leaf-edge orientations, is
```
{v∈Z^M : sum(v_i) is even}.
```
Every row has two coefficients ±1, so lies there. A leaf triangle supplies a signed 3-cycle of rows with determinant 2. Attach the remaining leaf-edge variables by a spanning tree of the line graph rooted at that triangle; each additional row has unit coefficient on its new variable. These M rows have determinant ±2, so they generate the whole parity sublattice. The Smith diagonal is (1,…,1,2). No other prime is exceptional.

For a selected bank, give an observation with row u_i x_i+u_j x_j the signed gain −u_i/u_j on edge i,j of its observation graph. Around a cycle gains multiply. If b components are balanced (all cycle gains +1) and c are unbalanced, the selected difference kernel is isomorphic to
```
A^b × A[2]^c.
```
An isolated edge-variable vertex counts as a balanced component. To prove this, propagate a starting label along tree edges of each component. A balanced component imposes no constraint on that label, while any cycle of gain −1 imposes exactly 2x=0. This is the signed-incidence mechanism in [Zaslavsky's signed graph paper](https://davinci.fmph.uniba.sk/~matok1/diplomovka/sources/Zaslavsky-former.pdf), realized here by oriented rooted four-cycles. Over an odd palette, **every component must be unbalanced, but the bank need not be connected**. Over exponent two, connectivity remains necessary to leave just one common ambiguity.

For a nontrivial finite palette the minimum number of scalar reads is M when |A[2]|<|A| and M−1 when all elements are killed by two. Counting the |A|^M/|A[2]| quotient classes gives the lower bounds. The above M-row construction attains the first; an observation spanning tree attains the second, since all gains act identically on an exponent-two group.

## A fully disconnected optimal odd-palette decoder

If the m=n−1 leaves are the points of F₃^d, every unordered leaf edge belongs to a unique affine three-point line. For each line take its three rooted checks a+b,b+c,c+a. The blocks use disjoint leaf-edge variables, and each is unbalanced. A label is recovered using three nearby checks, for instance a=((a+b)+(c+a)−(b+c))/2. Thus the total is M reads with independent three-read decoding blocks whenever doubling is invertible in A. In characteristic two, the same selection leaves an independent bit on each line, so it fails globally. This is optimal **noiseless** read count, not a robustness claim.

The model is restricted to additive antisymmetric labels. Arbitrary p colorings with a nonlinear gauge or geometric phase assignment need a separate equivalence test.

## Exact replay

The code checks 67610 finite assignments with two through six palette values and all 1210 affine triangle blocks through d=4.

```js
function verify(){
let assignments=0,affine=0;
for(let m=3;m<=4;m++)for(let q=2;q<=6;q++){
 const E=[],idx=Array.from({length:m},()=>Array(m).fill(-1));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
 let ker=0;
 for(let N=0;N<q**E.length;N++){
  let z=N;const w=E.map(()=>{const a=z%q;z=Math.floor(z/q);return a;});
  const x=(i,j)=>(i<j?1:-1)*w[idx[i][j]];
  let ok=true;
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++){
   const a=x(i,j),b=x(j,k),c=x(k,i);
   if((a+b)%q||(b+c)%q||(c+a)%q)ok=false;
  }
  if(ok){ker++;if(w.some(y=>y!==w[0])||(2*w[0])%q)throw Error("kernel form");}
  assignments++;
 }
 if(ker!==1+Number(q%2===0))throw Error("kernel size");
}
for(let d=1;d<=4;d++){
 const m=3**d,seen=new Map();
 function third(i,j){
  let x=0;for(let t=1;t<m;t*=3){
   const a=Math.floor(i/t)%3,b=Math.floor(j/t)%3;
   x+=t*((6-a-b)%3);
  }return x;
 }
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const k=third(i,j);if(k===i||k===j||third(i,k)!==j)throw Error("line");
  const key=[i,j,k].sort((a,b)=>a-b).join();
  seen.set(key,(seen.get(key)||0)+1);
 }
 if(seen.size!==m*(m-1)/6||[...seen.values()].some(v=>v!==3))throw Error("coverage");
 affine+=seen.size;
}
return {assignments,affine};
}
console.log(verify());
```
