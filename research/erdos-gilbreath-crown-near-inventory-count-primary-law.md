# Allowing one diagonal match changes the inventory count differently from Boolean support

The [anonymous Boolean support relaxation](https://github.com/eliottcassidy2000/math/blob/3d2cfbd0d19968496ec6f5f9820b57ae026b461e/research/hadamard-gilbreath-crown-near-support-one-match-removes-torsion.md) can remove all torsion. The corresponding **count** relaxation does not. Fix a representative prefix with a given inventory, and count suffixes of each inventory with at most one same-color pair in total. This is [Hardy's representative-prefix count convention](https://github.com/eliottcassidy2000/math/blob/553627fde3e7bddc3c4debe30300f10cba2395d5/research/hardy-gilbreath-crown-symmetric-inventory-smith.md), not the matrix of all prefix–suffix pairs.

## All allowances at primes not dividing the color count

For m colors put A(z)=J+(z-1)I. A local diagonal match has weight z; an off-diagonal pair has weight one. On all K sites the weighted inventory count is the action of A(z)^tensor K on integral orbit sums. Our relaxed count is the sum of coefficients of z^0 through z^t.

If p does not divide m, the constant line and sum-zero space split over Z_p. On these two spaces A(z) acts by m-1+z and z-1, respectively. Apply the resulting integral local basis change to every site; it commutes with permutations and is invertible on orbit sums. Therefore the p-local diagonal for the relaxed matrix has entries
```
lambda_j = sum of coefficients of z^0 through z^t in
           (m-1+z)^j (z-1)^(K-j),
multiplicity binomial(K-j+m-2,m-2),  j=0,...,K.
```
Their p-valuations, sorted with zero entries last, give the primary Smith data. The same formula gives rational rank. At t=1, for j>=1,
```
lambda_j = (-1)^(K-j) (m-1)^(j-1) * ((m-1)(1-K+j)+j)
```
and lambda_0=(-1)^K(1-K). No averaging or division by K factorial enters.

## The previously missing characteristic: p divides m, t=1

Over F_p, J is now a rank-one operator N with N²=0. On polynomial degree K (the transpose of the inventory action), write
```
A(z) = (z-1)(I + sN),  s=1/(z-1).
```
The action rho(I+sN) is a shear group because N²=0. The sum of the constant and linear terms in z is, up to sign and an invertible shear,
```
(1-K) I - D,   D = derivative of rho(I+sN) at s=0.
```
In linear coordinates for the rank-one shear, D=x times partial derivative with respect to y. It is nilpotent, so the relaxed matrix has full rank if K is not 1 mod p. If K is 1 mod p, its rank is exactly
```
sum over 0<=b<=K with p not dividing b of binomial(K-b+m-2,m-2).
```
Indeed each monomial with y-exponent b not divisible by p maps to a distinct monomial; all the others vanish.

## Eight-site example

For three colors and K=8, representative-prefix counts with at most one match give a 45-square matrix of rational rank 45. Its ranks mod 2, 3, 5, 7 and 11 are **17, 45, 38, 34 and 37**. The largest 2-primary factor stays **256**, whereas new odd-primary rank losses already occur at 5, 7 and 11. For K=7 the rational rank is 32 (one sector actually vanishes), and the rank mod 3 is 21. So existential support, accepted-pair counts, and prime-adjacency structure really are three separate objects.

```js
function dim3(K,p){
 const E=[];for(let a=0;a<=K;a++)for(let b=0;b<=K-a;b++)E.push([a,b,K-a-b]);
 const idx=new Map(E.map((a,i)=>[a.join(),i])),q=x=>(x%p+p)%p;
 const M=E.map(a=>{
   let D=new Map([["0,0,0,0",1]]);
   for(let i=0;i<3;i++)for(let k=0;k<a[i];k++){
    const F=new Map;
    for(const [s,v] of D)for(let j=0;j<3;j++){
     const r=s.split(",").map(Number);r[j]++;r[3]+=Number(i===j);
     if(r[3]<2){let u=r.join();F.set(u,q((F.get(u)||0)+v));}
    }D=F;
   }
   const r=Array(E.length).fill(0);
   for(const [s,v] of D){const i=idx.get(s.split(",").slice(0,3).join());r[i]=q(r[i]+v);}
   return r;
 });
 let n=0;for(let c=0;c<M.length;c++){
   let k=M.findIndex((r,i)=>i>=n&&r[c]);if(k<0)continue;
   [M[k],M[n]]=[M[n],M[k]];
   let iv=1;while(iv*M[n][c]%p!==1)iv++;
   for(let i=n+1;i<M.length;i++)if(M[i][c]){let z=M[i][c]*iv%p;for(let j=c;j<M.length;j++)M[i][j]=q(M[i][j]-z*M[n][j]);}
   n++;
 }return n;
}
for(const [K,p,r] of [[8,2,17],[8,3,45],[8,5,38],[8,7,34],[8,11,37],[7,3,21],[7,101,32]])
 if(dim3(K,p)!==r)throw Error([K,p,r,dim3(K,p)]);
```
