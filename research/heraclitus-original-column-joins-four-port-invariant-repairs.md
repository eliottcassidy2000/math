# Original column joins and a four-port splitting test

December 19, 2026. Follow the coordinate-stack work from [three-port splitting](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d679ef1535f1f1ffb1f05fdb89902d234b91dca2/research/heraclitus-original-coordinate-stack-three-port-repair.md) down the column-join branch.

- [Original M60539.w182493, lines 116–125](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M60539.lean#L116-L125): mapping a split pair through a matrix assembled by columns gives the join of the two separate images. The proof expands the column action, reads two witnesses from a split input, and reconstructs a witness from the separate inputs by their tagged coordinates.
- [Reading edition `map_blockSum_fromCols`, lines 122–131](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/C/CoordinateMatricesAndSubmoduleMapsPart2.lean#L122-L131): the same proof uses `mem_map2`, `mem_prod2`, `mem_sup2` and `arithmeticAction_fromCols`. Compare the preceding `map_blockSum_fromBlocks`: separate receivers preserve the split; one common receiver forms a join.

The source lemmas handle already-split inputs. Here is a standalone inverse optimization in the finite-dimensional vector-space model, not a Lean build or a geometric descent theorem.

## Four transverse ports retain a shared operator

Let W have dimension n over a field, and let T and T−I be invertible. Put the abstract state (x,y) in four observed ports:

    A = { (y, x, y−x, y−Tx) : x,y ∈ W } ⊆ W⁴.

The four coordinate kernels, pulled back to W², are the horizontal axis, vertical axis, graph of I, and graph of T. They are pairwise transverse. In the subspace metric δ(A,B)=dim A+dim B−2dim(A∩B), the minimum over all split B is exactly 2n, and the **full optimizer set** is

    B = L ⊕ L ⊕ L ⊕ L,    with L≤W and TL=L.

Furthermore any such diagonal *candidate* with arbitrary L has distance

    2n + 2 dim((L+TL)/L).

Between optimal candidates for L and M, the distance is 4δ_W(L,M). Thus four ports can impose a shared invariance constraint where the three-port optimum had independent choices.

## Proof

For a split B, let D be the pullback of A∩B to W². The smallest split hull of that intersection has coordinate spaces π_i D, and any extra dimensions of B can only increase the distance. Set d=dim D and k_i=dim(D∩K_i) for the four kernels. By rank-nullity the best gain relative to the zero split at this D is

    2d−Σ dim(π_i D) = Σ k_i−2d.

Every pair k_i+k_j is at most d, by pairwise transversality. Thus the gain is nonpositive. At equality all pair bounds are tight (pair each with its complement), so each k_i=d/2. The first two kernels then give D=L_x⊕L_y. Its intersection with the graph of I has dimension d/2 exactly when L_x=L_y=L. The graph of T meets D in that dimension exactly when TL⊆L, hence TL=L. Conversely such a D projects onto L in each port and is the pullback of A∩L⁴, which realizes the bound. For an arbitrary L, the first two port conditions already require x,y∈L, the third adds nothing, and the fourth imposes Tx∈L. Hence dim(A∩L⁴)=dim L+dim(L∩T^(-1)L), which gives the defect formula. Product dimension gives the claimed metric on optimizers.

## Same characteristic polynomial, different optimizers

Over F₂ take f=x²+x+1 and W=F₂⁴. Compare two copies of its companion with the companion of f²=x⁴+x²+1. Both operators have characteristic polynomial f²; T and T−I have full rank in both. In the two-copy model, T-invariance is F₄-linearity in F₄², giving five lines and the two endpoints: **seven** optima. In the cyclic model, the F₂[x]-submodules of F₂[x]/(f²) are just 0, the ideal (f), and the whole space: **three** optima. So even the characteristic polynomial plus the ranks of these two observed differences do not classify the nearest split models.

The replay tests every split candidate in two smaller models (625 and 65,536 candidates) and every diagonal candidate in the two four-dimensional fixtures (67 each). It checks the exact defect on diagonal candidates.

```js
function words(A,N){return Array.from({length:N},(_,i)=>i).filter(i=>A>>BigInt(i)&1n);}
function lattice(n) {
 const N=1<<n, levels=Array.from({length:n+1},()=>new Set());levels[0].add(1n);
 for(let d=0;d<n;d++)for(const A of levels[d]){
  const a=words(A,N);
  for(let v=1;v<N;v++)if(!(A>>BigInt(v)&1n)){
   let B=A;for(const u of a)B|=1n<<BigInt(v^u);levels[d+1].add(B);
  }
 }
 return levels.flatMap((S,d)=>[...S].map(A=>[A,d]));
}
function dim(A){let t=0;for(;A;A&=A-1n)t++;return Math.log2(t);}
function test(cols,all){
 const n=cols.length,N=1<<n,L=lattice(n);
 const T=Array.from({length:N},(_,x)=>cols.reduce((s,t,i)=>s^((x>>i&1)?t:0),0));
 if(new Set(T).size!==N||new Set(T.map((t,i)=>t^i)).size!==N)throw Error('transversality');
 const rows=Array.from({length:N*N},(_,i)=>{const x=i%N,y=i>>n;return [y,x,y^x,y^T[x]]});
 const H=L.map(([U,d])=>{
  const masks=[0n,0n,0n,0n];
  rows.forEach((p,j)=>p.forEach((v,i)=>{if(U>>BigInt(v)&1n)masks[i]|=1n<<BigInt(j)}));
  const kept=words(U,N).filter(x=>U>>BigInt(T[x])&1n).length;
  return {masks,d,loss:d-Math.log2(kept),stable:kept===2**d};
 });
 let nTest=0,nOpt=0;
 function check(i,j,k,l) {
  const [u,v,w,z]=[H[i],H[j],H[k],H[l]];
  const D=u.masks[0]&v.masks[1]&w.masks[2]&z.masks[3];
  const dist=2*n+u.d+v.d+w.d+z.d-2*dim(D);
  const expected=i===j&&i===k&&i===l&&u.stable;
  if(dist<2*n||(dist===2*n)!==expected)throw Error('optimum');
  if(i===j&&i===k&&i===l&&dist!==2*n+2*u.loss)throw Error('diagonal defect');
  nTest++;if(expected)nOpt++;
 }
 for(let i=0;i<H.length;i++){
  if(!all)check(i,i,i,i);
  else for(let j=0;j<H.length;j++)for(let k=0;k<H.length;k++)for(let l=0;l<H.length;l++)check(i,j,k,l);
 }
 return {n,nTest,nOpt};
}
console.log([test([2,3],true),test([2,4,3],true),test([2,3,8,12],false),test([2,4,8,5],false)]);
```
