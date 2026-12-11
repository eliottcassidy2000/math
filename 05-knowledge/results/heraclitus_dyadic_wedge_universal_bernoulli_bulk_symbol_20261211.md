# The dyadic wedge bulk reduces to a universal binary averaging matrix

At every fixed inverse precision \(2^R\), all conductor-specific inverse kernels in the stationary nonunit wedge stencil can be removed by **one integral circulant unit**. The resulting symbol uses only the binary averaging projectors and the first-order operator \(1-5X\). In particular its shell-shift symbol has a common \(z-1\) factor mod \(2^{R-1}\) at **every** precision, extending the [fourth-digit first-difference calculation](heraclitus_dyadic_wedge_fourth_bulk_laurent_normal_form_20261211.md). The specialization below proves that the tenth multiplicity has bulk slope **at least 171**; it does not prove the proposed intercept or equality of the slope.

## One unit for every conductor at a given precision

Use the normalization of the [stationary bulk calculation](hardy_dyadic_wedge_fourth_inverse_smith_slope_20261211.md): divide the nonunit inverse stencil by two and work modulo \(Q=2^{R-1}\). Set \(N=2^R\) and \(M=4N\), and use \(X\) for the exponent shift in \(\mathcal A=\mathbb Z_2[X]/(X^N-1)\), distinct from the shell shift \(z\). Reverse exponent columns and, if necessary, invert both exponent labels so each sign kernel is represented as cyclic convolution with its positive-exponent polynomial. Write \(B_R(z)\) for that bulk symbol. Let \(\pi_j\) be the rational projector on characters where \(X\) has order \(2^j\), for \(0\le j\le R\). The corresponding odd Dirichlet characters have \(\chi(-1)=-1,\chi(5)=X\) on specialization.

For \(r_i\) the least positive representative of \(5^i\bmod M\), put
\[
L(X)=\sum_{i=0}^{N-1}\left(1-\frac{2r_i}{M}\right)X^i,\qquad
F(X)=\frac{(1-5X)L(X)}2.
\]
At a character, \(L(X)\) specializes to \(L(0,\chi)\) by the [Dirichlet finite-sum formula](https://dlmf.nist.gov/25.15), combining the residues \(r_i,-r_i\). The coefficients of \(F\) are the integers
\[
-2+(5r_{i-1}-r_i)/M
\]
with cyclic indexing. Also \(F(1)=-1\) because at \(X=1\) the character factors through modulus 4 and has \(L(0,\chi)=1/2\). Therefore \(F\) is a unit in \(\mathcal A\): mod 2 the group ring is \(\mathbb F_2[X]/(X-1)^N\), and lifting an inverse through the 2-adic completion is valid.

At a primitive character of conductor \(2^p\), \(p=j+2\ge3\), pairing residues of the form \(a,a+2^{p-1}\) in the finite sum shows \(L(0,\chi)=\frac12\sum_{a<2^{p-1}}\chi(a)\). Only odd residues occur in the sum. The first-half sign polynomial on powers of 5 then gives \(L(0,\chi)=F_p(X)\) in the notation of the bulk calculation. For \(p\ge4\), the signed half-period extension of \(2/F_p\) has Fourier factor \(N/h\), \(h=2^{p-3}\). Multiplying by the coefficient \(2^{p-4}=h/2\) gives the eigenvalue \(N/F_p\) at that conductor and zero elsewhere. For \(p=3\) the alternating sign coefficient gives \(N\), agreeing with \(L(0,\chi)=1\). At conductor 4 the constant 2 gives \(2N\), agreeing with \(L(0,\chi)=1/2\). Thus equality on the cyclic characters proves the exact group-algebra identity
\[
F(X) B_R(z)=(1-5X)\frac N2\sum_{j=0}^R z^j\pi_j(X).
\]
The right side is manifestly integral after expansion: \(N\pi_0=\sum_{i=0}^{N-1}X^i\), and for \(j\ge1\),
\[
N\pi_j=2^j\sum_{2^j\mid i}X^i-2^{j-1}\sum_{2^{j-1}\mid i}X^i
\]
with \(0\le i<N\). The only possibly odd coefficients before division by two occur at \(j=0,1\); multiplication by \(1-5X\) makes them even. At \(z=1\) the right side is \(Q(1-5X)\), proving the all-precision \(z-1\) factor. This does not assert that the quotient by that factor is Laurent-equivalent to a constant diagonal at every precision.

## A rigorous tenth-slope lower bound

Write \(C_R(z)=(B_R(z)-B_R(1))/(z-1)\). Over the generic 2-adic valuation ring with residue \(\mathbb F_2(z)\) the \(z-1\) factor is a unit, so the generic Smith digits of \(C_R\) and \(B_R\) agree through the working precision. At \(z=1\) the integral unit \(F\) reduces the computation to multiplication by
\[
\frac{1-5X}{2}\sum_{j=1}^R j N\pi_j(X)
\quad\pmod{2^{R-1}}.
\]
This matrix has duplicated columns and rows at spacing \(N/2\): the only coefficient that could distinguish the two halves is the \(2^R\) term, and it vanishes after division by 2 modulo \(2^{R-1}\). The exact replay gives the specialization's digits \(1,1,3,5,11,21,43,85,171\) at \(R=10\), and appends \(341\) at \(R=11\).

Specialization \(z=1\) cannot decrease the valuation of any minor. Hence it cannot increase the image logarithm at precision \(2^a\): if \(\sigma_i\) denotes the least valuation of the order-\(i\) minors, that logarithm is \(\max_i(ai-\sigma_i)\), including the order-zero minor. At the earlier digits the generic slopes agree with the [proved wedge counts through nine](riemann_dyadic_wedge_eighth_full_ninth_stable_smith_digits_20261211.md). Indeed [finite sections change generic image logarithms by \(O(1)\)](hardy_dyadic_wedge_fourth_inverse_smith_slope_20261211.md). At any fixed precision the couplings to the marked unit flag involve only bounded end shells, and the unit flag itself has only \(O(1)\) room for nonzero valuations above the first, because its compressed width is \(k+O(1)\) and its mod-2 rank is \(k-3\). Thus the earlier nonunit bulk slopes are exactly the earlier multiplicity slopes of the whole wedge.

It follows that the tenth generic slope \(a_{10}\) is at least 171. At precision eleven the same comparison gives \(2a_{10}+a_{11}\ge683\), not a separate lower bound of 341 for \(a_{11}\) unless equality in the tenth is shown. Neither a matching tenth upper bound nor the capped endpoint intercept is proved here.

## Exact replay

The first loop compares the integral unit identity to independent negacyclic conductor inverses through \(R=10\), and the second computes the specialized digits. The sign of the group index in the comparison accounts for the reversal of the original Hankel blocks.

~~~js

function genB(R){
const Q=1<<(R-1),N=1<<R, mod=x=>x&(Q-1);
function mul(a,b){const h=a.length,c=new Int32Array(h);
 for(let i=0;i<h;i++)if(a[i])for(let j=0;j<h;j++)if(b[j]){const k=i+j;c[k%h]+=(k<h?1:-1)*a[i]*b[j];}
 return Array.from(c,mod);}
const B=[Array(N).fill(2),Array.from({length:N},(_,i)=>i&1?Q-1:1)];
for(let p=4;p<=R+2;p++){
 const h=1<<(p-3),F=[];for(let i=0,y=1;i<h;i++,y=5*y%(1<<p))F.push(y<(1<<(p-1))?1:-1);
 const t=Array(h).fill(0);t[0]=1;t[1]=Q-1;
 let A=mul(t,F.map(v=>(v-1)/2));A[0]=mod(A[0]+1);
 let U=Array(h).fill(0);U[0]=1;
 for(let k=1;k<h*R;k*=2){const E=mul(A,U).map((x,i)=>mod((i?0:2)-x));U=mul(U,E);}
 const Ft=mul(t,U),test=mul(F,Ft);if(test.some((x,i)=>x!==(i?0:2)))throw [R,p];
 B.push(Array.from({length:N},(_,i)=>{const a=(-i+N)%(2*h);return mod((a<h?1:-1)*(1<<(p-4))*Ft[a%h]);}));
}
return B;}

for(let R=4;R<=10;R++){
 const N=1<<R,Q=N>>1,M=4*N,B=genB(R),a=[];
 for(let i=0,x=1;i<N;i++,x=5*x%M)a.push(x);
 const F=a.map((x,i)=>-2+(5*a[(i-1+N)%N]-x)/M);
 if(F.reduce((a,b)=>a+b,0)!==-1)throw Error("nonunit");
 for(let j=0;j<=R;j++){
   const E=i=>j===0?1:((i%(1<<j)===0)?1<<j:0)-((i%(1<<(j-1))===0)?1<<(j-1):0);
   for(let i=0;i<N;i++){
     const m=(E(i)-5*E((i-1+N)%N));
     if(m%2)throw Error("numerator");
     let f=0;for(let k=0;k<N;k++)f+=F[k]*B[j][(k-i+N)%N];
     if((f-m/2)%Q)throw [R,j,i,f,m];
   }
 }
}

function rankAtOne(R){
 const N=1<<(R-1),q0=N;
 const C=new Uint16Array(N);
 for(let i=0;i<N;i++){
  const e=(j,l)=>((l%(1<<j)===0)?1<<j:0)-((l%(1<<(j-1))===0)?1<<(j-1):0);
  let s=0;for(let j=1;j<=R;j++)s+=j*(e(j,i)-5*e(j,(i-1+N)%N));
  C[i]=(s/2)&(q0-1);
 }
 const A=Array.from({length:N},(_,i)=>Uint16Array.from({length:N},(_,j)=>C[(i-j+N)%N]));
 let idx=0, digits=[];
 for(let q=q0;q>=2;q>>=1){
  let c=0;
  while(idx<N){
   let hit=-1,k=-1;for(let i=idx;i<N&&hit<0;i++)for(let j=idx;j<N;j++)if(A[i][j]&1){hit=i;k=j;break;}
   if(hit<0)break;
   [A[hit],A[idx]]=[A[idx],A[hit]];
   if(k!==idx)for(let i=idx;i<N;i++)[A[i][k],A[i][idx]]=[A[i][idx],A[i][k]];
   const row=A[idx];let b=1,p=row[idx];while((p*b&(q-1))!==1)b+=2;
   const support=[];for(let j=idx+1;j<N;j++)if(row[j])support.push(j);
   for(let i=idx+1;i<N;i++){const r=A[i],x=r[idx]*b&(q-1);if(!x)continue;r[idx]=0;for(const j of support)r[j]=(r[j]-x*row[j])&(q-1);}
   idx++;c++;
  }
  digits.push(c);
  for(let i=idx;i<N;i++)for(let j=idx;j<N;j++)A[i][j]>>=1;
 }
 return digits;
}

const expected=[1,1,3,5,11,21,43,85,171,341];
for(let R=4;R<=11;R++)
 if(rankAtOne(R).join()!==expected.slice(0,R-1).join())throw Error("specialized Smith digits");

~~~
