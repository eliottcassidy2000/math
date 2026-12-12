# The top Smith digit is a bounded-degree two-view trace

The [cyclotomic valuation and exponent bounds](https://github.com/eliottcassidy2000/math/commit/0dd0291ebd0116e2d2e65624a6bb1d37027f69a2) gave the tree valuation and an exponent cap p^r for a regular elementary abelian cover of the doubled triangle at p>=5. The mod-p generator counts give the first Smith digit. Here is an exact, independent **last-digit** read whose matrix size is bounded independently of p. Together these determine all p-primary elementary factors in deck rank three.

Let G=F_p^r, R=Z_p[G], I its augmentation ideal, N=sum_g [g], and D the scalar twisted Laplacian determinant. As before, elimination through the augmentation-12 block gives the finite group I/(DR). The multiplication map D:R/Z_p N -> I is injective and has this cokernel. The inverse multiplied by p^r is integral, by the trace proof. Thus its rank modulo p is precisely the multiplicity of p^r: in Smith coordinates this inverse has valuations r-e_i.

## Exact coefficient reader

Fix one representative linear character coordinate l for each nonzero projective direction. Put z=zeta_p, pi=z-1, Phi=Phi_p, and d_l=ord_pi D_l. Set
```
U_l(pi) = pi^(d_l-(p-2)) Phi'(z) / D_l
```
in the cyclotomic integers. This is a unit. Its digits through pi^(d_l-1) live in F_p[pi]/(pi^d_l), because d_l<=p-1. Define a table with input g and output h in G:
```
B(h,g) = sum_l [t^d_l] U_l(t) ((1+t)^(l(g))-1) (1+t)^(-l(h)).
```
Reduce the sum modulo p and remove the constant-in-h output: subtract the row at h=0 from every row. The column for g=0 is identically zero. The resulting rank is the number of factors p^r.

To see the coefficient identity, apply Fourier inversion to p^r D^{-1}([g]-[0]) with trivial component zero. The coefficient at h is a sum of traces of alpha=(z^l(g)-1) z^(-l(h))/D_l. For an integral beta of degree <=p-2 in pi, Tr(beta/Phi'(z)) is the coefficient of pi^(p-2) of beta, by interpolation at the conjugates. Here beta=Phi'(z) alpha is integral since its order is at least p-1-d_l>=0. Reduce its residue expansion modulo pi^(p-1) and extract pi^(p-2). This gives exactly the displayed reader. There is no substitution of p by zero while dividing D to get U; do the normalization in the actual cyclotomic integers first. The quotient by the norm vector N identifies output functions that differ by a constant, which explains the row subtraction.

## The finite matrix is small

Expand the binomial factors in F_p. In g the degree is at most d_l; in h it is at most d_l-1, because the numerator vanishes at g=0. Thus form the coefficient matrix with nonconstant h monomials of total degree <=7 as rows and nonconstant g monomials of total degree <=8 as columns. Evaluation on G is injective for these restricted degrees (in small characteristic use the sharper per-packet degree bounds d_l<=p-1). Quotienting out the constant row is already built in. Its rank is the rank of the full table. For r=3 the universal size is only **119 by 164**, with much smaller sizes at primes lacking the deeper gates. It pairs two marked perspectives; the norm valuation by itself does not contain this matrix rank.

In rank three let b be the generator count and e the tree valuation. If the rank just computed is h, then the multiplicities at (p,p²,p³) are **(2b-e+h, e-b-2h, h)**. In rank four this computes the p⁴ count, but does not by itself split the p² and p³ counts.

For the row space spanned by the first three coordinate vectors at p=5 the trace table gives e=71, h=11. Direct elimination on the 374-by-374 reduced graph Laplacian gives 12 factors of 5, 13 of 25, 11 of 125. At p=7 the same residue rows give e=131,h=15. The quadratic restriction is nondegenerate, so b=72 and the multiplicities are (28,29,15).

## Replays

For small primes this replay builds the table before compressing its polynomial evaluation. Its integer arithmetic is exact at the small primes checked here; use BigInt cyclotomic digits or modular arithmetic for larger primes.

```js
function top(p,rows){
const r=rows.length, mod=x=>(x%p+p)%p, bin=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;};
const C=Array.from({length:p-1},(_,i)=>bin(p,i+1)),unit=x=>{for(let a=1;a<p;a++)if(mod(a*x)===1)return a;throw Error("inv");};
const vec=n=>Array.from({length:r},(_,i)=>Math.floor(n/p**i)%p);
const V=Array.from({length:p**r},(_,i)=>vec(i)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0));
const M=V.map(()=>new Int16Array(V.length-1));let e=-r;
const div=f=>{const a=f[0]/p;if(!Number.isInteger(a))throw Error("division");return C.map((_,i)=>(f[i+1]??0)-a*(C[i+1]??1));};
const coeff=(f,d)=>{const z=[];while(z.length<d){const c=mod(f[0]);z.push(c);f=f.slice();f[0]-=c;f=div(f);}return z;};
for(const l of V)if(l.find(x=>x)===1){
 const [a,b,c,d0]=[0,1,2,3].map(k=>dot(l,rows.map(v=>v[k])));
 const A=[0,a],B=[c,d0],Z=[0,b],F=Array(p).fill(0);F[0]=64;
 for(const L of [A,B,Z])for(const x of L)for(const y of L)F[mod(x-y)]-=4;
 for(const x of A)for(const y of B)for(const z of Z){F[mod(x+y-z)]--;F[mod(z-x-y)]--;}
 let f=C.map((_,i)=>F.reduce((s,x,k)=>s+x*bin(k,i),0)-F[p-1]*C[i]);
 let d=0;while(mod(f[0])===0){f=div(f);if(++d>p-1)throw Error("gate");}e+=d;
 let prim=C.slice(1).concat(1).map((v,i)=>v*(i+1));for(let k=0;k<p-2;k++)prim=div(prim);
 const v=coeff(f,d),w=coeff(prim,d),U=[];
 for(let k=0;k<d;k++)U[k]=mod((w[k]-v.slice(1,k+1).reduce((s,x,i)=>s+x*U[k-1-i],0))*unit(v[0]));
 const T=Array.from({length:p},(_,b)=>Array.from({length:p},(_,a)=>{
  let s=0;for(let k=1;k<=d;k++)s+=U[d-k]*(bin(mod(a-b),k)-bin(mod(-b),k));return mod(s);
 }));
 const L=V.map(x=>dot(l,x));
 for(let i=0;i<V.length;i++)for(let j=1;j<V.length;j++)M[i][j-1]=mod(M[i][j-1]+T[L[i]][L[j]]);
}
for(let i=M.length-1;i>0;i--)for(let j=0;j<M[i].length;j++)M[i][j]=mod(M[i][j]-M[0][j]);
M.shift();
let h=0;for(let j=0;j<M[0].length&&h<M.length;j++){
 let k=M.findIndex((q,i)=>i>=h&&q[j]);if(k<0)continue;[M[h],M[k]]=[M[k],M[h]];
 const v=unit(M[h][j]);for(let i=h+1;i<M.length;i++)if(M[i][j]){const c=mod(M[i][j]*v);for(let k=j;k<M[i].length;k++)M[i][k]=mod(M[i][k]-c*M[h][k]);}h++;
}
return {e,h};
}

function directTop(p,rows){
const r=rows.length,n=p**r,m=p**4,M=3*n-1,mod=(x,m)=>(x%m+m)%m;
const V=Array.from({length:n},(_,i)=>Array.from({length:r},(_,k)=>Math.floor(i/p**k)%p));
const L=Array.from({length:M},(_,i)=>Int32Array.from({length:M},(_,j)=>i===j?4:0));
const add=(v,j)=>v.reduce((t,x,k)=>t+mod(x+(j<0?0:rows[k][j]),p)*p**k,0);
for(const [a,b,j] of [[0,1,-1],[0,1,0],[0,2,-1],[0,2,1],[1,2,2],[1,2,3]])for(let x=0;x<n;x++){
 const i=a*n+x-1,k=b*n+add(V[x],j)-1;if(i>=0){L[i][k]--;L[k][i]--;}
}
let A=L,k=0,q=m,ans=[];
while(A.length){
 let i=A.findIndex(row=>row.some(x=>mod(x,p)));
 if(i<0){if(q<=p)throw Error("precision");A=A.map(row=>Int32Array.from(row,x=>mod(x,q)/p));q/=p;k++;continue;}
 const a=A.splice(i,1)[0],j=a.findIndex(x=>mod(x,p)),u=mod(a[j],q);
 let v=1;while(mod(v*u,q)!==1)v++;
 A=A.map(row=>{const s=mod(row[j]*v,q),B=new Int32Array(row.length-1);for(let l=0;l<row.length;l++)if(l!==j)B[l-(l>j?1:0)]=mod(row[l]-s*a[l],q);return B;});
 if(k)ans[k]=(ans[k]||0)+1;
}
return ans;
}
const rows=[[1,0,0,0],[0,1,0,0],[0,0,1,0]];
if(JSON.stringify(top(5,rows))!==JSON.stringify({e:71,h:11}))throw Error("trace");
if(JSON.stringify(top(7,rows))!==JSON.stringify({e:131,h:15}))throw Error("trace");
if(JSON.stringify(directTop(5,rows))!==JSON.stringify([null,12,13,11]))throw Error("Smith");
```
