# Exact characteristic rank of the completed Paley elliptic trace table

Let q=p^r≥7 with q≡3 mod 4. For the completed fixed-edge matrix M from [Erdős's real-spectrum calculation](https://github.com/eliottcassidy2000/math/blob/f1b00549b222d8f3868ea52d2bfcae57858af12e/research/erdos-paley-elliptic-fixed-edge-trace-spectrum.md), write h=(p−1)/2 and N=(h+1)^r. Then

```
rank over F_p of M = N − [2^r ≡ −1 mod p].
```

For a field of characteristic l≠p, the rank is q−3. The latter rank statement does *not* imply all single erasures are recoverable in characteristic 3: for p≠3 the rows with real null coefficient 3 cease to be recoverable if erased modulo 3. This is a finite characteristic calculation for the completed table, not a statement about elliptic discrete logarithms, global ranks, or BSD.

## Characteristic p: a digit tensor plus one endpoint

An affine change of variables sends the fixed edge to (0,1); the four quadratic-character factors make its scale immaterial. Put K=(q−1)/2. Over F_q, the character polynomial is x^K. The characteristic rank over F_q equals that over F_p by invariance of minors. Write (x−c)^K and (x−d)^K in powers of x. By Lucas's binomial identity their nonzero coefficient indices i,j have each base-p digit at most h. The coefficient vectors, as c and d vary, have full span: the monomials in c (or d) have distinct degrees at most K, and neither q−2 row points nor q column points permit a nonzero polynomial of degree K to vanish everywhere. Hence the rank equals that of the N×N moment matrix
```
S_ij = Σ_x x^(i+j) x^K (x−1)^K.
```
The finite-field sum selects the negative of coefficients at the positive multiples q−1 and 2(q−1). For i+j≤K the first contribution is −(−1)^(i+j) binom(K,i+j). The extra second contribution occurs only at i=j=K, and equals −1. Put T_ij=(−1)^(i+j) binom(h,i+j), with binomial zero when i+j>h, for 0≤i,j≤h. The digits i+j have no carries, so Lucas identifies S with
```
       − T^(tensor r) − e_K e_K^T .
```
Each T is invertible by its nonzero antidiagonal and all zeros below it. To compute the corner of T^−1, solve T y=e_h from the bottom up. The row h−j reads a coefficient of (−1)^h(1−z)^h·Σ y_i z^i. Thus
```
(T^−1)_hh = (−1)^h binom(2h−1,h)
           = h+1 = 1/2   in F_p.
```
The rank-one determinant factor for T^(tensor r)+e_K e_K^T is therefore 1+2^−r. It vanishes exactly as claimed, and a rank-one change to an invertible matrix can lose at most one rank.

## Other characteristics: a signed, explicit null vector

Use the full skew Paley matrix H with H1=0 and H²=J−qI. In characteristic not p its kernel is the constants. Consequently the restriction to any q−2 rows has full row rank. If A is its principal submatrix omitting the fixed a,b, then M=A^T D H_rest with D invertible. To find ker A, extend its vector by zeros at a,b. Multiplication by H then yields a scalar multiple of e_a−e_b. Applying H again shows that the vector is in the span of 1 and H(e_a−e_b); the two omitted entries enforce the same single relation because H(e_a−e_b) equals χ(b−a) at both a and b. This gives the unique null vector with coefficients 1−χ(b−a)χ(c−a)+χ(b−a)χ(c−b). The values are −1,1,3, which explains precisely the failure of the characteristic-zero erasure statement on the 3-class when l=3.

## Small exact replay
```js
function rank(A,p){
 let r=0;
 for(let c=0;c<A[0].length&&r<A.length;c++){
  let j=r;while(j<A.length&&!A[j][c])j++;
  if(j===A.length)continue;
  [A[r],A[j]]=[A[j],A[r]];
  const v=Array.from({length:p},(_,i)=>i).find(i=>A[r][c]*i%p===1);
  for(j=r+1;j<A.length;j++){
   const k=A[j][c]*v%p;
   if(k)for(let l=c;l<A[j].length;l++)A[j][l]=(A[j][l]-k*A[r][l]+p*p)%p;
  }
  r++;
 }
 return r;
}
for(const p of [7,11,19,23,31,43]){
 const H=Array(p).fill(-1);H[0]=0;for(let i=1;i<p;i++)H[i*i%p]=1;
 const s=x=>H[(x+p)%p],V=Array.from({length:p},(_,i)=>i);
 const M=V.slice(2).map(c=>V.map(d=>V.reduce((z,x)=>z+s(x)*s(x-1)*s(x-c)*s(x-d),0)));
 for(const l of [2,3,5,7,11,13,19,23,31,43]){
  const R=rank(M.map(w=>w.map(x=>(x%l+l)%l)),l);
  if(R!==(l===p?(p+1)/2:p-3))throw Error([p,l,R]);
 }
}
for(const [p,r,delta] of [[3,3,1],[7,3,0],[11,5,1],[19,3,0]]){
 let k=1;for(let i=0;i<r;i++)k=k*2%p;
 if(Number(k===p-1)!==delta)throw Error([p,r]);
}
```
