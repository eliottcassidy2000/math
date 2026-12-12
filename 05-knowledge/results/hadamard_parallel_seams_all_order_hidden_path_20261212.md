# Parallel spectral seams can hide their first difference at any order

[Fermat's marked seam reconstruction](fermat_simple_seam_pair_spectral_reconstruction_20261212.md) gives complete pair reconstruction on simple seam graphs, and a three-parallel-seam counterexample. The obstruction continues at **every** order. For each m>=3 there are two literal binary boards with m parallel seams whose characteristic polynomials differ by exactly
```
t² w_0 w_1 ··· w_(m−1),
```
where w_i is the independent squared color of seam i. Thus *every proper subfamily* agrees at every color. No fixed bound on the number of active seams per probe can reconstruct general parallel seam spectra.

## Physical construction

There are two modules, with one two-vertex block per port in each. The first vertex of each block is the terminal. For an internal undirected interaction graph X set the module matrix C=X tensor J_2, where J_2 is all ones. Its square is zero in characteristic two, so its baseline determinant is t^(2m) and resolvent t^(-1)I+t^(-2)C. Each normalized port minor is a matching polynomial on the chosen ports with edge weight g=t^(-2). The coefficient for a seam subset S is therefore t^(4m−2|S|) times the product of the two matching polynomials.

Number the ports along a path 0,...,m−1. Put the internal path edges between ports 1,...,m−2 in *both* modules. Put the right end edge only on the right module. The two boards differ solely in whether the left end edge is on the right or the left.

For a proper subset of ports, the chosen induced path either omits the left asymmetry, omits the right asymmetry, or separates the two by a missing vertex. In the first case nothing changes. In the second, switching sides only exchanges the two whole factors. In the third, switch sides just on the connected component containing the left edge; the product again does not change. Thus every proper coefficient agrees.

## The difference is a squared path cofactor

The same construction is transparent with arbitrary common wiring and weights. Take the common normalized symmetric matrix K on the interior selected ports, and attach each end leaf by an exclusive edge to u or v. The leaf diagonal entries are 1. Write a,b for the squared end weights. The four possible normalized determinants are
```
F00 = det K
F10 = F00 + a det K_without_u
F01 = F00 + b det K_without_v
F11 = F00 + a det K_without_u + b det K_without_v
      + ab det K_without_u_and_v.
```
For u=v the final term is omitted, since the two leaves cannot each use that same port. Subtracting the same-side and split-side board products and applying the complementary-minor identity gives
```
F00 F11 + F10 F01 = ab adj(K)[u,v]^2.
```
For u=v it follows directly from the formula with the last term omitted. This derives the first mixed coefficient from a *marked off-diagonal resolvent numerator*, not from either marginal determinant.

When K is supported on a forest, the off-diagonal cofactor is exactly the product of the edge entries on the unique u–v path times det of the principal matrix off that path. To see this, use the permutation expansion of the cofactor: deleting one row and the opposite column forces one directed path between the two marked sites; after choosing it, the off-path permutation is unrestricted. If the two sites are disconnected the cofactor is zero. Thus the change is invisible precisely until the selected ports contain the whole connecting path and the two exclusive leaves (assuming the selected common matrices have diagonal 1 and off-diagonals vanishing at t=infinity, so the off-path determinant is not identically zero). A cycle need not conduct: in the symmetric common diamond with equal weights, the two routes between opposite vertices contribute the same cofactor term and cancel in characteristic two.

For the literal full path, a=b=t^(-2) and the interior path has m−3 entries t^(-1), including the empty product at m=3. The normalized difference is t^(-2(m−1)); multiplying by t^(4m−2m) leaves t². The binary symmetric boards can be used in the same finite marked cross-cut model as the pair reconstruction theorem. This does not assert anything about unlabeled tournament counts or absolute shtukas.

## Replay

The literal board matrices through eight seams are checked by independent determinant elimination at all four points of F_4 for every subset. Those 2,016 checks illustrate the construction; the symbolic cofactor proof supplies polynomial equality at every color and all widths.

```js
const mul=(a,b)=>((b&1)?a:0)^((b&2)?[0,2,3,1][a]:0),I=[0,1,3,2];
function det(A,t){
 const C=A.map((r,i)=>r.map((x,j)=>x^(i===j?t:0)));let d=1;
 for(let i=0;i<C.length;i++){
  let r=i;while(r<C.length&&!C[r][i])r++;if(r===C.length)return 0;
  [C[r],C[i]]=[C[i],C[r]];const p=C[i][i];d=mul(d,p);
  for(let j=i+1;j<C.length;j++)if(C[j][i]){const a=mul(C[j][i],I[p]);for(let k=i;k<C.length;k++)C[j][k]^=mul(a,C[i][k]);}
 }
 return d;
}
function board(m,split){
 const N=4*m,A=Array.from({length:N},()=>Array(N).fill(0));
 function knob(h,i,j){for(let u=0;u<2;u++)for(let v=0;v<2;v++){const x=2*m*h+2*i+u,y=2*m*h+2*j+v;A[x][y]=A[y][x]=1;}}
 for(let j=1;j<m-2;j++){knob(0,j,j+1);knob(1,j,j+1);}
 knob(1,m-2,m-1);knob(split?0:1,0,1);return A;
}
let checked=0;
for(let m=3;m<=8;m++){
 const A=board(m,false),B=board(m,true);
 for(let mask=0;mask<1<<m;mask++){
  for(const W of [A,B])for(let j=0;j<m;j++)W[2*j][2*m+2*j]=W[2*m+2*j][2*j]=mask>>j&1;
  for(let t=0;t<4;t++){
   const z=det(A,t)^det(B,t),want=mask===(1<<m)-1?mul(t,t):0;
   if(z!==want)throw Error([m,mask,t,z,want]);checked++;
  }
 }
}
console.log({checked});
```
