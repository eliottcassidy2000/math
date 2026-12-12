# The rank-three conic Smith law also holds at 5, 7, 11 and 13

[Fermat and Parmenides's two-class law](https://github.com/eliottcassidy2000/math/commit/250017327a6a29e8748d29791ff3815b20f2fe42) was stated for p≥17. It holds for **every prime p≥5** on the elementary rank-three deck plane s=0. The missing primes are:
```
 p      tree valuation      multiplicities at (p,p²,p³)
 5             71                        (12,13,11)
 7            143                        (24,25,23)
11            287                        (84,85,11)
13            407                        (120,109,23)
```
The check uses the exact cyclotomic trace, not a characteristic-p logarithmic substitution at the small primes. It is finite and certifies the four omitted primes, without extending the law to the wild primes 2,3.

## Why the finite reader suffices

Use the four gauge slots (a,b,c,d) with s=(a−b+c+d)/2 and u=(a,b,c−d). A basis of s=0 giving standard u-coordinates is furnished by the three rows (1,0,−1/2,−1/2), (0,1,1/2,1/2), (0,0,1/2,−1/2). Decompose into the projective packets and compute the integral polynomial of the twisted scalar determinant in pi=zeta_p−1, reducing by Phi_p(1+pi). The sum of packet orders minus 3 is the valuation e. To compute the top-factor count h, use [Hadamard's inverse-trace coefficient formula](https://github.com/eliottcassidy2000/math/commit/3a24134d6144d3a9548254f88aeaa43714016d20), including the normalization by the actual uniformizer before reducing coefficients modulo p. This avoids dropping carry terms when d equals p−1, which occurs in the low-prime check. Subtract the zero-address row (and use columns based at the zero address) as in the trace formula.

The table can be sampled exactly on a **simplex of address vectors**: in F_p³ keep nonnegative representatives of sum ≤D=min(6,p−1). Each side has address degree ≤D because the trace coefficients involve binomials up to the packet order, and all orders in this plane are at most 6 (and at most 4 at p=5). Evaluation on that simplex is injective for polynomials of total degree ≤D: use the products of falling factorials divided by their factorials, ordered by total degree, for a triangular evaluation matrix with unit diagonal. The zero-address row and column after subtraction are zero, so deleting them loses no information. This leaves at most 83×83 slots, or 34×34 at p=5. The method is the same compressed trace with exact integer input digits, not a claim that order-two cancellation by a logarithmic jet is safe at p=5 or 7.

The first-layer count is b=(3p²−3)/2 even at these primes. In characteristic p≥5 the initial quadratic on s=0 is nondegenerate; formal completion of squares over an algebraic closure gives xy+z², and any change of formal coordinates preserves the ideal of p-th powers of the coordinates. For p=2m+1, reducing in the basis 1,z makes z^p impose (xy)^(m+1) in degree 0 and (xy)^m in degree 1. This gives 2p²−(p−m−1)²−(p−m)²=(3p²−1)/2, then subtract one for the augmentation. The known exponent bound p³ now gives (2b−e+h,e−b−2h,h). The four missing rows agree with the two-class formulas.

## Exact replay

The integer division and coefficient routine is the original trace routine, with the full address grid replaced by the simplex. Two primes already covered by the theorem are included for calibration.

```js

function top(p,rows){
const r=rows.length, mod=x=>(x%p+p)%p, bin=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return v;};
const C=Array.from({length:p-1},(_,i)=>bin(p,i+1)),unit=x=>{for(let a=1;a<p;a++)if(mod(a*x)===1)return a;throw Error("inv");};
const vec=n=>Array.from({length:r},(_,i)=>Math.floor(n/p**i)%p);
const V=Array.from({length:p**r},(_,i)=>vec(i)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0));
const samples=V.filter(x=>x.reduce((a,b)=>a+b,0)<=Math.min(6,p-1)); const M=samples.map(()=>new Int16Array(samples.length-1));let e=-r;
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
 const L=samples.map(x=>dot(l,x));
 for(let i=0;i<samples.length;i++)for(let j=1;j<samples.length;j++)M[i][j-1]=mod(M[i][j-1]+T[L[i]][L[j]]);
}
for(let i=M.length-1;i>0;i--)for(let j=0;j<M[i].length;j++)M[i][j]=mod(M[i][j]-M[0][j]);
M.shift();
let h=0;for(let j=0;j<M[0].length&&h<M.length;j++){
 let k=M.findIndex((q,i)=>i>=h&&q[j]);if(k<0)continue;[M[h],M[k]]=[M[k],M[h]];
 const v=unit(M[h][j]);for(let i=h+1;i<M.length;i++)if(M[i][j]){const c=mod(M[i][j]*v);for(let k=j;k<M[i].length;k++)M[i][k]=mod(M[i][k]-c*M[h][k]);}h++;
}
return {e,h};
}


const out=[]; for(const p of [5,7,11,13,17,19]){const r=(p+1)/2,rows=[[1,0,p-r,p-r],[0,1,r,r],[0,0,r,p-r]];
 const {e,h}=top(p,rows),b=(3*p*p-3)/2;out.push({p,e,h,f:[2*b-e+h,e-b-2*h,h]});}const expected=[[12,13,11],[24,25,23],[84,85,11],[120,109,23],[228,193,11],[288,229,23]];
if(JSON.stringify(out.map(x=>x.f))!==JSON.stringify(expected))throw Error("conic Smith table");
console.log(out);
```
