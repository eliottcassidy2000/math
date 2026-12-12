# A marked matrix dictionary for one-to-two tournament gluing

Take \(r=n-1\). There are two different matrices here, and the distinction matters: a same-bank tournament cannot realize an arbitrary \(r\times r\) zero-diagonal binary matrix, whereas two marked banks can. Keeping marks also makes matrix identities available as exact readouts of a single larger tournament.

## One parent, two extensions

Fix a pointwise marked parent tournament on r vertices (the shared \((n-1)\)-tile). A one-vertex extension is a bit vector in \(\{0,1\}^r\), recording its arcs to the parent. Gluing two size-n extensions along the parent leaves exactly one physical arc unspecified, the one between the two new sites. There are always two labelled glues. Forgetting just the names of the two new sites identifies those two glues if and only if their parent profiles are equal. Thus the pointwise-marked two-step gluing count is \(2-\mathbf1_{\{u=v\}}\). Forgetting the parent marks as well is a separate quotient; see the [generic metagraph clone correction](https://github.com/eliottcassidy2000/math/commit/c3bce3fcf373a7c92b526af8b0e8a17ccb8179a9).

Now choose r named slots on each of two banks. A binary cross table records one chosen direction at each allowed ordered row/column slot. Excluding the r diagonal comparisons leaves exactly \(r(r-1)\) independent binary choices, all realized simultaneously by orienting the cross arcs. The two slots with the same index on opposite sides are distinct physical vertices; the diagonal can be omitted by convention, not because the tournament has a loop there. In a **single** bank the two comparisons of any distinct pair name opposite directions of the same edge, so \(A_{ij}+A_{ji}=1\); only \(\binom r2\) bits are free. Likewise, demanding a fixed same-bank table on extension profiles does not give independent ordered entries. The full metagraph of a parent uses \(2^r\) available profiles, not automatically r.

## Encode a whole matrix by marked pair differences

Here is a stronger way to carry an arbitrary rectangular binary matrix \(M\) through a tournament. Make an ordered pair \((i^+,i^-)\) for every row and a separate ordered pair \((j^+,j^-)\) for every column. Write \(S\) for the tournament's skew sign matrix, \(u=(1,1)^T\), \(v=(1,-1)^T\). Every row-to-column \(2\times2\) block is realized by four physical arcs:
\[
 S_{ij}=\begin{cases} uu^T,&M_{ij}=0,\\ vv^T,&M_{ij}=1.\end{cases}
\]
The reverse block is its negative transpose. In each bank use uniform comparisons between distinct pairs, and orient inside arcs arbitrarily. Let \(X_A,X_B\) have the corresponding marked difference vectors \(e_+-e_-\) as columns. Then
\[
 X_A^TSX_A=X_B^TSX_B=0,\qquad X_A^TSX_B=4M.
\]
The first equality holds also on the diagonal by skew symmetry; the second is simply \(v^Tu=0,\ v^Tv=2\). This is a marked compression, **not** a claim about the full skew matrix of the physical tournament.

For the combined marked form we therefore obtain \(\begin{psmallmatrix}0&4M\\-4M^T&0\end{psmallmatrix}\). In particular:

* Its rank is twice the rank of M over characteristic zero or odd characteristic.
* For equally sized index sets I,J, the principal block Pfaffian on those marked slots is \((-1)^{k(k-1)/2}4^k\det M_{I,J}\), \(k=|I|=|J|\), with rows first. In the Pfaffian expansion only cross-bank pairings survive, and they are the signed permutation terms of the minor.
* Over \(\mathbb Z\) its nonzero Smith factors are the nonzero Smith factors of M multiplied by 4, each repeated twice. Independent unimodular row and column basis changes in the two banks act by congruence on the combined form and reduce it to \(2\times2\) skew blocks. This is not the Smith form of the ordinary tournament adjacency matrix.

Thus the same marked tournament reads every minor of the original binary block, not just its determinant. The factor of four cannot be divided out in characteristic two; the literal cross-arc table is still available there.

## A three-bank composition, and its boundary

Add a third bank C and independently encode \(N\) on B→C. Summing over the common B label gives
\[
 \frac{1}{16}(X_A^TSX_B)(X_B^TSX_C)=MN.
\]
This is the finite index-contraction dictionary: ordinary multiplication counts marked two-step connections and Boolean multiplication remembers only existence. The direct A→C block remains independent; declaring it equal to a composite is an **extra** gluing condition, not a law of all tournaments. In particular, this realizes concrete matrix identities on marked tournament data without asserting that all unmarked tournament identities are matrix identities of the same size.

A torsion test toward the shtuka direction would ask which integral changes of middle-bank basis can be realized by physical relabeling, and which can only be performed after compression. The represented lattices and these identifications are different data; the above construction provides the lattices and a finite composition, not an absolute shtuka.

## Replay

```js
const chooseMasks=(n,f)=>{for(let k=0;k<1<<n;k++)f(Array.from({length:n},(_,j)=>k>>j&1));};
const v=[1,-1],dot=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((a,x,k)=>a+x*B[k][j],0)));
function sketch(M,N){
 const r=M.length,s=M[0].length,t=N[0].length, n=2*(r+s+t),S=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=1;S[j][i]=-1;}
 const fill=(a,b,B)=>B.forEach((row,i)=>row.forEach((z,j)=>{
  for(let x=0;x<2;x++)for(let y=0;y<2;y++){
   const h=2*(a+i)+x,k=2*(b+j)+y;S[h][k]=z?v[x]*v[y]:1;S[k][h]=-S[h][k];
  }
 }));
 fill(0,r,M);fill(r,r+s,N);
 const read=(a,b,h,k)=>Array.from({length:h},(_,i)=>Array.from({length:k},(_,j)=>{
  let z=0;for(let x=0;x<2;x++)for(let y=0;y<2;y++)z+=v[x]*S[2*(a+i)+x][2*(b+j)+y]*v[y];return z;
 }));
 const A=read(0,r,r,s),B=read(r,r+s,s,t),C=read(0,0,r,r);
 if(A.some((v,i)=>v.some((x,j)=>x!==4*M[i][j]))||B.some((v,i)=>v.some((x,j)=>x!==4*N[i][j]))||C.some(row=>row.some(Boolean)))throw Error("compression");
 if(String(dot(A,B).flat())!==String(dot(M,N).flat().map(x=>16*x)))throw Error("composition");
}
let blocks=0;
chooseMasks(9,v=>{const M=[v.slice(0,3),v.slice(3,6),v.slice(6)];sketch(M,[[1,0],[1,1],[0,1]]);blocks++;});
let splices=0;for(let d=1;d<=5;d++)chooseMasks(d,a=>chooseMasks(d,b=>{
 const key=(a,b,arc)=>[a.join(""),b.join(""),arc].join("|");
 const classes=new Set([0,1].map(t=>[key(a,b,t),key(b,a,1-t)].sort()[0]));
 if(classes.size!==(String(a)===String(b)?1:2))throw Error("splice");
 splices++;
}));
return {blocks,splices};
```

The replay uses 512 matrix blocks and 1,364 small extension-pair comparisons. Archive cues: [physical skew-inverse tournament doubles](https://github.com/eliottcassidy2000/math/commit/e6daef439b52ec3538ba8ebaa9727598ebf4e4aa) supplied the pair sum/difference distinction; [palette pants conservation](https://github.com/eliottcassidy2000/math/commit/a2ee3b571f4037f15fc9ee7276edf64f2ecf9136) supplied the separate middle index; [the Fermat unweighted orbit quotient](https://github.com/eliottcassidy2000/math/commit/f25e8737588a2abd4606b8f3fda73cbbe944d0ba) suggested being explicit about which labels can actually be forgotten.
