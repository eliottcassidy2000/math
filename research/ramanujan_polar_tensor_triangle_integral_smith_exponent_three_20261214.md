# Polar tensor triangle checks have only elementary 3-torsion

Let B be the 81-vertex Brouwer–Haemers graph and T_k the integer matrix with one row for each triangle of its ordinary categorical tensor power B^⊗k and one column per vertex. **Its nonunit Smith entries are exactly 5k+1 copies of 3. All other columns have unit entries, with no zero invariant factors.** Thus there is no new loss at mod 9 or higher 3-power precision: a null word modulo 3^a is just 3^(a−1) times a ternary null word. This lifts the [ternary rank result](https://github.com/eliottcassidy2000/math/blob/266c6424f3aa3af9517806ad173c270f656f5a80/research/polar_tensor_peeling_ternary_kernel_and_spectral_stopping_bounds_20261214.md) while preserving the same triangle checks as the binary peeling comparison.

## A base certificate at only two ternary precisions

For T=T₁, the ranks modulo 2,3,5 are 81,75,81. After removing the 75 unit pivots modulo 9, the trailing block divided by 3 has rank six modulo 3. Also [T|1] has rank 76 modulo 3, so the all-ones triangle charge is not in the image. The replay below proves these statements directly. No other primes can divide a Smith entry: TᵀT=10I+A where the adjacency A has eigenvalues 20,2,−7 by the [polar graph parameters](https://github.com/eliottcassidy2000/math/blob/f8c09505914f4c7a3e55dd514d3fcb5abea21086/research/erdos600_brouwer_haemers_tensor_deletion_barrier_20261214.md), so its determinant has prime support {2,3,5}.

```js
const mod=(x,p)=>((x%p)+p)%p;
const V=Array.from({length:81},(_,n)=>[0,1,2,3].map(i=>Math.floor(n/3**i)%3));
const ix=v=>v.reduce((s,x,i)=>s+mod(x,3)*3**i,0);
const dirs=V.filter(v=>v.find(x=>x)===1 && !mod(v[0]**2+v[1]**2-v[2]*v[3],3));
const lines=new Set;
for(const a of V)for(const d of dirs)
  lines.add([ix(a),ix(a.map((z,i)=>z+d[i])),ix(a.map((z,i)=>z+2*d[i]))].sort((x,y)=>x-y).join(","));
const T=[...lines].map(s=>{const I=s.split(",").map(Number);return V.map((_,i)=>+I.includes(i));});
function layers(input,p,a) {
  let m=p**a, t=0, H=[], A=input.map(row=>row.slice()), B=A[0].length;
  for(let d=0;d<a;d++){
    let count=0;
    for(;;){
      let i=-1,j=-1;
      scan:for(let x=t;x<A.length;x++)for(let y=t;y<B;y++)if(A[x][y]%p){i=x;j=y;break scan;}
      if(i<0)break;
      [A[i],A[t]]=[A[t],A[i]];
      for(const row of A)[row[j],row[t]]=[row[t],row[j]];
      let inv=1;while(mod(inv*A[t][t],m)!==1)inv++;
      for(let y=t;y<B;y++)A[t][y]=mod(A[t][y]*inv,m);
      for(let x=t+1;x<A.length;x++){
        const v=A[x][t];
        for(let y=t;y<B;y++)A[x][y]=mod(A[x][y]-v*A[t][y],m);
      }
      t++;count++;
    }
    H.push(count);
    for(let x=t;x<A.length;x++)for(let y=t;y<B;y++)A[x][y]=mod(A[x][y],m)/p;
    m/=p;
  }
  return H;
}
const got=[T.length,layers(T,2,1)[0],...layers(T,3,2),layers(T,5,1)[0],layers(T.map(r=>r.concat(1)),3,1)[0]];
if(String(got)!=="270,81,75,6,81,76")throw Error(got);
```
Unit elimination isolates a pivot also by column operations, which leave the trailing block unchanged after its lower column is cleared. Dividing that block by p therefore reads the next valuation, rather than merely a second mod-p rank of the original matrix.

## Why no new torsion can appear in arbitrarily many factors

Over any ring, if f is a tensor null word, swap two partners in a product triangle and subtract the two equations. This gives the rectangle identity for any edge in each factor. Connectedness extends it by telescoping to all rectangles. The ordinary tensor powers of B are connected because B is connected and contains odd cycles: walks of a common sufficiently large length exist between any two prescribed pairs by backtracks and an odd closed detour. The rectangle identity therefore splits a tensor null word as c+Σ_i f_i(x_i) with f_i(basepoint)=0. Holding the other factor triangles fixed shows that each T f_i is a constant λ_i; the last condition is 3c+Σ_i λ_i=0. This is the integral version of the [tensor split read](https://github.com/eliottcassidy2000/math/blob/0420aeeb4bd1f2af6c767250f196a86018cff013/research/erdos600_triangle_parity_kernel_tensor_split_20261214.md).

Modulo p^a with p≠3, subtract λ_i/3 from f_i and use base injectivity. Normalization makes every f_i zero and then c=0. Modulo 3^a, reduction mod 3 and the augmented rank show λ_i≡0 mod 3. Choose b_i with 3b_i=λ_i. Then f_i−b_i is in the base homogeneous kernel, so every entry is divisible by 3^(a−1). Evaluation at the basepoint makes b_i divisible by 3^(a−1) too, hence λ_i=0. Each normalized f_i is now a top-digit ternary null word with five independent coordinates (six less the one constant value), and c adds one top-digit parameter. Thus the mod-3^a null group is (Z/3)^(5k+1) for every a≥1, proving the asserted Smith form.

The marked distinction is between genuine higher-precision torsion and a single ternary loss visible at every precision. It is a constraint on these explicit test hosts, not on the prime array or the Erdős #600 extremal gap.
