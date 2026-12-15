# Integral group-ring blocks inside a matched angular Fourier flag

Continue [Cauchy's matched-flag determinant](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d5601bb464c3e966a10ba3c7324e5ceafeca0780/sources/scalar-angular-balanced-higher-rank-determinant.md). Once the flag is fixed, there is an integral presentation within that flag which extends the determinant. It is not an integral splitting of the original full mark lattice into flags.

Let p be odd, r≥2 and t≥3, and put m=t−2, q=p^m and D=r−2. Divide the flag matrix by its common scalar p^D G_j, whose valuation is D+(p−1−j)/(p−1). Over O containing a primitive p^(m+1)-st root ξ set ω=ξ^p and R=O[Z]/(Z^q−1). Then the normalized flag matrix is integrally equivalent over O to an R-matrix of size q^D with entries

    (ω Z^p)^(u·v),   u,v in {0,…,q−1}^D.

In fact it is integrally equivalent to the direct sum of the following explicit multiplication operators on R:

    f -> f · ∏_(i=1)^D ∏_(h=1)^(k_i) [1−(ω Z^p)^h]
    for k_i in {0,…,q−1}.

Thus each remaining block has only q coordinates, even when the original flag has q^(r−1).

## Direct chart

Use the basis change on matched Fourier flags from Cauchy's proof to take the parent directions to e₁ and e₂ and the nonzero tangent frequency to 1 (residual units do not change the integral column or row operations). Representatives for the lifted row and column parent have shapes (1,pa,pu) and (pb,1,pv), with a,b in [0,q−1] and u,v D-tuples over that range. The parent pairing is p(a+b+pu·v). The normalized flag coefficient is zero unless q divides a+b+pu·v, and is then ξ^(a+b+pu·v), up to changing ξ to its inverse. Multiply rows and columns by ξ^(−a) and ξ^(−b). Reflect the column a-index. The remaining kernel is the cyclic shift by p u·v times ω^(u·v), so identify each cyclic shift bank with R. The coordinate reversal or sign convention for the shift can be fixed by choosing the direction of Z's action.

## Exact elimination over the group ring

Write θ=ωZ^p, a unit with θ^q=1. Factor the matrix as a tensor product over R of one-dimensional evaluations (θ^(uv)). The monic Newton basis ∏_(h<k)(X−θ^h) is a unit-triangular change on the columns. Its evaluation at θ^i is zero for i<k and, for i≥k, is its diagonal evaluation at θ^k times the Gaussian binomial [i choose k]_θ. This is a polynomial identity (including the common unit θ^(k(k−1)/2)); it remains valid in R, with no cancellation or division by a zero divisor. The lower-triangular evaluation factor has diagonal one, so clearing it is integral. Tensoring and removing unit factors gives the asserted operators.

**Exact rank after removing the Gauss scalar, at every t.** Reduce mod the uniformizer of O. Then ω=1 and R becomes F_p[ε]/ε^q, Z=1+ε. The factor 1−Z^(ph) has ε-order p^(1+ν_p(h)), capped at q. Therefore the rank of the normalized flag modulo that uniformizer is exactly

    Σ_(k_1,…,k_D) max(0,q−Σ_i Σ_(h=1)^(k_i) p^(1+ν_p(h))).

**Full flag Smith at t=3.** Hardy independently obtained the depth-three Smith list in [his contemporaneous note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/18596bab88b66484054c3fa65c46c95176cbbe30/sources/scalar-angular-depth-three-fourier-flag-full-smith.md). The group-ring block presentation and residue formula above apply also at higher depths. Here q=p and the shift is trivial; a+b forces a unique column a-index for each row, whose phase is a removable row unit. Thus already over Z_p[ζ_p] the normalized flag is p copies of a D-fold ordinary Fourier tensor. A single p×p Fourier block has uniformizer exponents 0,…,p−1 by the same Newton calculation (every difference of distinct p-th roots has valuation one). The flag exponents after restoring the common scalar are consequently

    D(p−1)+(p−1−j)+Σ_i k_i,

each tuple counted p times, with π=ζ_p−1. For p=5,r=3,t=3,j=1, this resolves Cauchy's 225/4 determinant into five copies of each of 7,8,9,10,11 in π units; for j=3 they are 5 through 9, also five copies each. These are actual integral elementary divisors of the indicated Fourier-marked flag, not of the original angular lattice.

### Replay: unit ranks of six flags

```js
function run(p,m,r){
const q=p**m,d=r-2,N=q**(d+1),vec=(i)=>Array.from({length:d},()=>{const z=i%q;i=(i-z)/q;return z});
const A=Array.from({length:N},(_,i)=>Uint8Array.from({length:N},(_,j)=>{
const a=i%q,b=j%q,u=vec(i/q|0),v=vec(j/q|0);
return (a+b+p*u.reduce((s,x,k)=>s+x*v[k],0))%q===0?1:0}));
let l=0;
for(let c=0;c<N;c++){let i=l;while(i<N&&!A[i][c])i++;if(i===N)continue;
[A[i],A[l]]=[A[l],A[i]];let j=1;while((j*A[l][c])%p!==1)j++;
for(let k=l+1;k<N;k++)if(A[k][c]){let m=A[k][c]*j%p;for(let h=c;h<N;h++)A[k][h]=(A[k][h]+p-m*A[l][h]%p)%p;}
l++;}
let guess=0;
for(let i=0;i<q**d;i++){let e=0;for(const k of vec(i))for(let x=1;x<=k;x++){let h=x,y=p;while(h%p===0){y*=p;h/=p}e+=y;}guess+=Math.max(q-e,0);}
if(guess!==l)throw Error([p,m,r,l,guess]);return [p,m,r,N,l];
}
console.log([[3,1,3],[5,1,3],[3,2,3],[3,1,4],[3,2,4],[3,3,3]].map(t=>run(...t)));
```
