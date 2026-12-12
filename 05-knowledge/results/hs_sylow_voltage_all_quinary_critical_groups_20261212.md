# The doubled-triangle quadric also determines the full quinary critical group

For the 806 connected marked F_5^2 voltage covers of the doubled triangle, use the [preceding quadric test](hs_sylow_voltage_carrier_quinary_quadric_20261212.md). The result strengthens the spanning-tree valuations to exact groups:

| Row line versus quadric | Number | 5-primary critical group |
|---|---:|---|
| External | 325 | (Z/5)^6 + (Z/25)^2 |
| Tangent | 156 | (Z/5)^6 + (Z/25)^3 |
| Secant | 325 | (Z/5)^2 + (Z/25)^6 |

In particular, secants and external lines have the same mod-5 nullity but move four factors up one digit. These are groups of the 75-vertex cover graph, not Grams of the incidence system.

## Scalar presentation without division by the deck order

Put G=F_5^2 and R=Z_5[G]. The Laplacian is a three-by-three matrix over R. A two-by-two principal block has determinant with augmentation 12, hence is invertible over R: the mod-5 augmentation ideal of F_5[G] is nilpotent and R is 5-adically complete. Elimination leaves a scalar associated to the determinant D, so the full cokernel over Z_5 is R/(D). Its augmentation to Z_5 is surjective with finite kernel I/(D), where I is the augmentation ideal. This kernel is the 5-primary critical group: over Q_5 the cokernel has dimension one by connectedness.

## Why 25 kills the whole augmentation kernel

For any v in I, prescribe the trivial Fourier component of x to be zero and the nontrivial components to be 25 v_chi / D_chi. The rational Fourier inverse has coefficients that are sums of six cyclotomic traces of v_chi chi(-g)/D_chi. Every v_chi is divisible by pi=zeta_5-1, because v has augmentation zero. The preceding calculation gives ord_pi(D_chi) in {2,4}. Thus every argument of the trace has order at least -3.

These traces are 5-adically integral: Phi_5'(zeta_5)=5 zeta_5^4/(zeta_5-1) has order 3, and the trace of h(zeta_5)/Phi_5'(zeta_5), for h of degree at most 3 with integral coefficients, is the degree-3 coefficient of h by interpolation at the four roots. This describes every element of order at least -3. Hence x is in R and Dx=25v, proving the exponent bound. The zero augmentation of v is essential for the trace denominator.

## Why tangency alone adds one mod-5 generator

Reduce R modulo 5 and write it as F_5[X,Y]/(X^5,Y^5), using X,Y the truncated logarithms of two deck generators. Any change of formal coordinates with invertible linear part induces an automorphism of this ring: every element of its augmentation ideal has fifth power zero, and invertibility follows from the linear part. The determinant's quadratic term is minus the restriction of S+3s^2 to the row plane. Its cubic term vanishes (simultaneous inversion of the two deck generators negates both log coordinates). Along a nonzero isotropic direction the fourth coefficient is a unit by the preceding quartic calculation.

For a nondegenerate quadratic part, extend the residue field if necessary to write it as XY. Remove successive higher homogeneous terms by changing X,Y: each term of degree at least three belongs to (X,Y), so it is the first-order effect of a coordinate change on XY. Iterating through degree 8 suffices in the truncated ring. The quotient by XY has length 9. Extension of the residue field does not change this length.

For tangency, the quadratic part has rank one, with radical an isotropic direction. Name the transverse and radical coordinates X,Y. Successively remove all higher monomials divisible by X by changing X in the nonzero quadratic term lambda X^2. There was no cubic term, so the first change has degree 3 and does not change the pure Y^4 term. Pure Y powers of degree 5 or higher already vanish. The resulting quotient is by lambda X^2+mu Y^4, with both coefficients nonzero. It is free of rank two over F_5[Y]/(Y^5): the monic relation already implies X^5=0. Thus its length is 10.

Subtract the free summand of rank one from the full mod-5 cokernel. The critical group has 8 generators for external and secant lines, 9 for tangency. Its order has valuation 10,12,14 respectively; its exponent divides 25. These three facts give exactly the table above.

## Independent replay

This script does not use the scalar presentation or the trace argument. It builds the full graph for each reduced row plane and eliminates unit pivots in the reduced integer Laplacian, modulo successive powers of 5. The output lists counts of factors at depths 1,2,3.

```js
console.log((()=>{
const vs=[[0,1,0,0],[0,1,0,4],[0,2,0,3],[0,2,3,4],[1,2,1,3],[1,2,2,0]];
const B=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(f(i,j))));
const smith=()=>{
 const L=Array.from({length:75},(_,i)=>Array.from({length:75},(_,j)=>i===j?4:0));
 for(const [u,v,a,b] of vs)for(let x=0;x<5;x++)for(let y=0;y<5;y++){let i=25*u+5*x+y,j=25*v+5*((x+a)%5)+(y+b)%5;L[i][j]--;L[j][i]--;}
 const A=L.slice(1).map(r=>r.slice(1).map(x=>x<0?x+625:x)),out=[0,0,0,0];let e=0,m=625; 
 for(let k=0;k<A.length;){let i=k,j=k;outer:for(;i<A.length;i++)for(j=k;j<A.length;j++)if(A[i][j]%5)break outer;
  if(i===A.length){m/=5;if(++e===4)throw Error("insufficient");for(let r=k;r<A.length;r++)for(let s=k;s<A.length;s++)A[r][s]/=5;continue;}
  [A[k],A[i]]=[A[i],A[k]];
  for(let r=k;r<A.length;r++)[A[r][k],A[r][j]]=[A[r][j],A[r][k]];
  let inv=1;while((inv*A[k][k])%m!==1)inv++;
  for(let r=k+1;r<A.length;r++){let z=(A[r][k]*inv)%m;if(z)for(let s=k+1;s<A.length;s++)A[r][s]=(A[r][s]-z*A[k][s]+m*m)%m;}
  k++;out[e]++;
 }
 return out.slice(1);
};const reps=[[1,0],[0,1],[1,1],[1,2],[1,3],[1,4]];
const hist={}, qhist={};let count=0;
const e5=n=>{let i=0;while(n%5n===0n){if(!n)throw Error("zero");n/=5n;i++;}return i};
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 let slots=[];for(let k=0;k<4;k++){if(k>i&&k!==j)slots.push([0,k]);if(k>j)slots.push([1,k]);}
 for(let h=0;h<5**slots.length;h++){
  const R=[[0,0,0,0],[0,0,0,0]];R[0][i]=R[1][j]=1;let t=h;
  for(const [r,k] of slots){R[r][k]=t%5;t=Math.floor(t/5);}
  const v=k=>[R[0][k],R[1][k]];
  vs.splice(0,6,[0,1,0,0],[0,1,...v(0)],[0,2,0,0],[0,2,...v(1)],[1,2,...v(2)],[1,2,...v(3)]);
 const q=smith();hist[q]=(hist[q]||0)+1;count++;} } return {hist,count};
})());
```
