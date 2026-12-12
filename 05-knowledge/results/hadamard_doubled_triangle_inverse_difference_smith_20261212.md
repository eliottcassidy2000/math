# Finite differences recover the middle Smith layer in deck rank four

This extends the [top Smith trace](https://github.com/eliottcassidy2000/math/blob/3a24134d6144d3a9548254f88aeaa43714016d20/05-knowledge/results/hadamard_doubled_triangle_top_smith_trace_20261212.md) from mod p to mod p² and finishes an exact elementary-cover algorithm at every p>=5, including full deck rank four. No p-adic eigenvalue branch needs to be chosen independently.

## Integral rather than interpolated compression

Let G=F_p^r with a marked basis e_i. Write T_i=[e_i]-1 in Z_p[G]. For a multi-index beta with 0<=beta_i<p, the products T^beta form an integral basis by the triangular binomial change from the marked address basis. Those with beta nonzero are a basis of the augmentation ideal I. On the output side, for a coefficient function f(h), take each forward difference at zero indexed by a nonzero multi-index alpha, with the same bounds. This is another triangular unimodular transform and exactly quotients out the constant function, i.e. the norm vector N. In these bases the entry of the integral inverse B=p^r D^(-1):I -> R/Z_p N is

```
B(alpha,beta) = sum_l Tr(
   product_i (z^(-l_i)-1)^alpha_i (z^(l_i)-1)^beta_i / D_l
)
```

with one l per projective character direction and z a primitive p-th root. Its p-adic valuations are the reversed invariant-factor valuations r-e_i of the original Laplacian presentation. The formula follows just by applying each forward difference inside the Fourier coefficient; no norm or rounding intervenes.

For precision k retain the packet only when

```
|alpha| + |beta| <= d_l + (k-1)(p-1).
```

Indeed the product has uniformizer order at least |alpha|+|beta|, the denominator costs d_l, and the inverse different has threshold -(p-2). An element of order at least k(p-1)-(p-2) therefore has trace divisible by p^k. This is a mixed-degree budget, not separate marginal truncations. In particular one may discard whole rows or columns with degree above max_l d_l+(k-1)(p-1)-1. All reductions and bases used before taking ranks are integral, so the bound preserves Smith layers, not just real spectra. A packet is evaluated by multiplying by Phi'_p(z) and reading the degree-(p-2) coefficient after exact division by the cyclotomic uniformizer, just as in the top reader, now modulo p^k.

## Rank four needs only precision two

Take k=2. The counts of unit and valuation-one pivots of the inverse matrix are exactly the counts n4,n3 of p⁴ and p³ factors. Write b for the total generator count and e for the tree valuation. Then n2=e-b-2n3-3n4 and n1=b-n2-n3-n4.

In full rank the mod-p quadratic is nondegenerate; formally remove higher terms using its linear-gradient ideal. Over an algebraic closure the quadratic is xy-zw, and the same coordinate change preserves the p-th-power ideal. Its quotient can be counted in the Segre basis a^i b^(n-i) c^j d^(n-j). A monomial is killed precisely if each of the two exponent pairs contains an entry >=p. At degrees n<p this leaves (n+1)². For p<=n<=2p-2 it leaves 2(n+1)(2p-1-n)-(2p-1-n)², and above that none. The sum is (4p³-p)/3, including one free generator. Hence b=(4p³-p)/3-1. This gives a complete factor reader together with e and the two compressed digits; the norm is not enough without the trace.

At p=5 the mixed budget is 8. The two-digit matrix has just **269 eligible rows and columns**, versus the graph's reduced Laplacian size 1874. It gives 17 unit and 48 once-divisible pivots. Thus the critical factors at (5,25,125,625) have counts **(50,49,48,17)**. The replay checks these against direct elimination of the separate 625-by-625 scalar group-ring presentation. It also verifies every entry outside the mixed bound vanishes before compressing.

```js
function fullRankFourAtFive(){
 const p=5,q=25,L=4,r=4,N=p**r,mod=(x,q)=>(x%q+q)%q;
 const V=Array.from({length:N},(_,n)=>Array.from({length:r},(_,i)=>Math.floor(n/p**i)%p));
 const dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),p),Phi=[5,10,10,5],E=[1,0,0,0],der=[10,20,15,4];
 const plus=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]);
 const mul=(a,b,q=0)=>{const z=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)z[i+j]+=a[i]*b[j];
  for(let k=6;k>=4;k--)for(let i=0;i<4;i++)z[k-4+i]-=z[k]*Phi[i];
  return z.slice(0,4).map(x=>q?mod(x,q):x);
 };
 const z=[E];for(let i=1;i<p;i++)z.push(mul(z.at(-1),[1,1,0,0]));
 const dPi=f=>{if(f[0]%p)throw Error("division");const a=f[0]/p;return f.map((_,i)=>(f[i+1]??0)-a*(Phi[i+1]??1));};
 const invU=f=>{let c=1;while(mod(c*f[0],q)!==1)c++;const g=plus(E,f,-c).map(x=>mod(x,q));let u=E,t=E;for(let i=1;i<8;i++){t=mul(t,g,q);u=plus(u,t);}u=u.map(x=>mod(x*c,q));if(mul(u,f,q).join()!==E.join())throw Error("inverse");return u;};
 const B=V.slice(1).map(()=>new Int32Array(N-1));let vTree=-4;
 for(const l of V)if(l.find(x=>x)===1){
  const [a,b,c,d]=l,A=[0,a],Y=[c,d],Z=[0,b];let f=[64,0,0,0];
  for(const T of [A,Y,Z])for(const x of T)for(const y of T)f=plus(f,z[mod(x-y,p)],-4);
  for(const x of A)for(const y of Y)for(const w of Z){const t=x+y-w;f=plus(plus(f,z[mod(t,p)],-1),z[mod(-t,p)],-1);}
  let e=0;while(f[0]%p===0){f=dPi(f);e++;}vTree+=e;let inv=invU(f);
  let tab=Array.from({length:p},(_,b)=>Array.from({length:p},(_,a)=>{
   let n=mul(mul(der,plus(z[a],E,-1)),plus(z[mod(-b,p)],E,-1));
   for(let i=0;i<e;i++)n=dPi(n);
   return mul(inv,n,q)[3];
  }));
  const T=V.slice(1).map(v=>dot(l,v));
  for(let i=0;i<N-1;i++){const t=tab[T[i]],row=B[i];for(let j=0;j<N-1;j++)row[j]=(row[j]+t[T[j]])%q;}
 }
 const smith=(A,k)=>{
  let q=p**k,h=0,ans=[];while(A.length&&h<k){
   let i=A.findIndex(row=>row.some(x=>mod(x,p)));
   if(i<0){A=A.map(row=>Int32Array.from(row,x=>mod(x,q)/p));h++;q/=p;continue;}
   const a=A.splice(i,1)[0],j=a.findIndex(x=>mod(x,p)),u=mod(a[j],q);
   let v=1;while(mod(v*u,q)!==1)v++;
   A=A.map(row=>{const s=mod(row[j]*v,q),b=new Int32Array(row.length-1);for(let l=0;l<row.length;l++)if(l!==j)b[l-(l>j?1:0)]=mod(row[l]-s*a[l],q);return b;});
   ans[h]=(ans[h]||0)+1;
  }return ans;
 };
 const Fd=[new Int32Array(N),...B.map(r=>Int32Array.from([0,...r]))];
 for(let axis=0;axis<r;axis++){
  const stride=p**axis;
  for(let k=1;k<p;k++)for(let i=N-1;i>=0;i--)if(V[i][axis]>=k)for(let j=0;j<N;j++)Fd[i][j]=mod(Fd[i][j]-Fd[i-stride][j],q);
  for(let k=1;k<p;k++)for(let j=N-1;j>=0;j--)if(V[j][axis]>=k)for(let i=0;i<N;i++)Fd[i][j]=mod(Fd[i][j]-Fd[i][j-stride],q);
 }
 const wt=V.map(v=>v.reduce((a,b)=>a+b,0));const idx=wt.flatMap((v,i)=>v>=1&&v<=7?[i]:[]);
 if(idx.length!==269)throw Error(idx.length);
 for(let i=1;i<N;i++)for(let j=1;j<N;j++)if(wt[i]+wt[j]>8&&Fd[i][j])throw Error("support");
 const read=smith(idx.map(i=>Int32Array.from(idx,j=>Fd[i][j])),2);
 const zero=[0,0,0,0],U=Array.from({length:4},(_,i)=>zero.map((_,j)=>+(i===j))),add=(a,b,k=1)=>a.map((x,i)=>mod(x+k*b[i],p)),ix=x=>x.reduce((s,u,i)=>s+u*p**i,0);
 const F=new Int32Array(N);F[0]=64;
 const A=[zero,U[0]],Z=[zero,U[1]],Y=[U[2],U[3]];
 for(const T of [A,Y,Z])for(const x of T)for(const y of T)F[ix(add(x,y,-1))]-=4;
 for(const x of A)for(const y of Y)for(const w of Z){const t=add(add(x,y),w,-1);F[ix(t)]--;F[ix(add(zero,t,-1))]--;}
 const M=V.map(h=>Int32Array.from(V,g=>F[ix(add(h,g,-1))]));
 const direct=smith(M,5);
 const [,a,b,c,d]=direct;
 if(read[0]!==d||read[1]!==c||vTree!==a+2*b+3*c+4*d)throw Error(JSON.stringify([read,direct,vTree]));
 return {read,direct,vTree};
}
console.log(fullRankFourAtFive());
```
