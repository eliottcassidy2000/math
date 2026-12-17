# Which minimum cube dependencies survive a change of characteristic?

Use the [orbit-selective cube bank](https://github.com/eliottcassidy2000/math/blob/220df77433f84225e694b3fd6154bc0118c202c2/research/gauss-orbit-selective-repair-universal-small-prime-and-cube-banks.md): labels are in {0,1}^d, and the rows evaluate all squarefree monomials of degree at most r, including the constant. Every dependence has at least t=2^(r+1) nonzero coefficients. Here is the exact equality classification, for 0≤r<d.

- In characteristic two, the t-point supports are exactly the affine (r+1)-flats in the binary cube. The weights are constant up to an overall scalar.
- In characteristic not two, they are exactly the supports built from r+1 independent binary parameters by giving every displayed coordinate a constant, a parameter, or its complement, with every independent parameter occurring. The weights alternate with parameter parity, up to scalar. In particular one may repeat a coordinate or its complement, but not substitute an XOR of two independent parameters.

Thus up through the first possible conflict size, the binary check is sufficient for **all** primes: at exactly t, every odd-characteristic obstruction is also a binary one. But some binary conflicts never obstruct an odd prime. For the quadratic bank on four label bits, there are 30 bad eight-point supports mod 2 and exactly 20 at each odd prime. The eight even-parity labels form a binary-only failure: no coordinate is constant and no two are equal or complementary, so there is no way to represent four coordinates by only three parameters using literals. This concerns orbit-selective probes, not the realization of those probes by physical runners.

The characteristic-two description agrees with the classical binary Reed–Muller minimum-support theorem (see [Leducq's minimum-weight proof](https://doi.org/10.1016/j.ffa.2011.12.003)). Here the odd-characteristic calculation is on the **Boolean** evaluation set, not on the whole odd-characteristic affine space.

## Proof of the equality statement

Induct on the ambient dimension, with r=0 immediate (two points with opposite weights). If r≥d, the monomials form a basis of all functions on the Boolean cube, so there is no dependence. Delete a constant coordinate if one occurs; otherwise choose a varying coordinate. Split the minimum word into two slices and project away this coordinate. Each projected slice annihilates degree ≤r−1, by multiplying a test polynomial by the selected bit or its complement. The known distance bound gives at least 2^r terms in each; equality forces exactly 2^r.

The sum of the projected slices annihilates degree ≤r. If they overlap, its support has strictly fewer than 2^(r+1) points, so their sum is zero. They are then identical supports with opposite weights. Apply induction to one slice and append an independent parameter for the stripped bit.

If the slices are disjoint, their sum is a minimum word in one fewer ambient coordinate. By induction its support is parameterized by r+1 binary variables y, and its weight is c(-1)^(sum y), including in characteristic two. In either type of chart, y can be recovered by degree-one functions of the projected coordinates: use the inverse of the affine parametrization over F₂, or select an occurrence of each literal in odd characteristic. The stripped bit is now a Boolean function f(y), and the slice equations say that its parity-weighted sum against every monomial in y of degree ≤r−1 vanishes.

On the Boolean cube parity-weighted summation is, up to sign, the coefficient of the full monomial. In the unique multilinear expansion of f, test against the product of all variables outside any subset T with |T|≥2. Reducing by y_i²=y_i, the full coefficient is the sum of coefficients indexed by supersets of T. Descending induction forces all degree≥2 coefficients of f to vanish. Thus f is affine. In characteristic two this permits arbitrary binary affine forms; in other characteristics, f²=f shows the cross coefficient 2a_i a_j must vanish for every distinct i,j, leaving only a constant or a literal. This also proves the asserted weights. Conversely the alternating weight cancels every polynomial of degree less than the number of parameters after substitution. In characteristic two the same conclusion holds on every affine flat.

## Four-bit rank replay
```js

const pc=x=>x.toString(2).replaceAll("0","").length;
const rows=Array.from({length:16},(_,i)=>i).filter(i=>pc(i)<=2);
const rank=(V,p)=>{
 const A=rows.map(s=>V.map(v=>(v&s)===s?1:0));let k=0;
 for(let j=0;j<V.length;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)continue;[A[i],A[k]]=[A[k],A[i]];
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
   const f=A[k][j],g=A[i][j];for(let t=j;t<V.length;t++)A[i][t]=(f*A[i][t]-g*A[k][t]+p*p)%p;
  }
  k++;
 }return k;
};
let count=[0,0,0,0],cases=0;
for(let T=0;T<1<<16;T++)if(pc(T)===8){
 const V=Array.from({length:16},(_,i)=>i).filter(i=>T>>i&1);cases++;
 for(let i=0;i<4;i++)if(rank(V,[2,3,5,17][i])<8)count[i]++;
}
if(cases!==12870||count.join()!=='30,20,20,20')throw Error(count);

```
