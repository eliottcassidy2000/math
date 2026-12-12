# Visible-rank polynomials for the depth-two transverse cyclotomic jet

[Littlewood's projective jet dictionary](https://github.com/eliottcassidy2000/math/commit/e58b5333d237548f517a37aab16c1ff0881ec1e8) identifies the degree-\(n\) hidden forms at depth two as those vanishing with multiplicity \(e=\lceil(M-n)/(p-1)\rceil\) on all rational projective directions, where \(M=p(p-1)\). Here is a support-resolved dimension formula: it gives the top \(2p-2\) coefficients for every odd prime and the **entire all-axis polynomial at \(p=5\)**, including the multiplicity part that ordinary point evaluation does not cover.

Let \(V_p(d)\) be the mod-\(p\) visible dimension for \(d\) equal-depth axes of order \(p^2\). Then
\[
  V_p(d)=\sum_{k=0}^{M-1} \binom dk v_{p,k}, \qquad v_{p,0}=1.
\]
For \(M-2(p-1)\le k\le M-1\),
\[
           v_{p,k}=\binom{M-1}{k}-(k-1)\binom{M-p}{k},
\]
with out-of-range binomial coefficients zero. In particular \(V_p(d)\sim d^{M-1}/(M-1)!\) as \(d\to\infty\) at fixed \(p\), compared with total dimension \(p^{2d}\).

At \(p=5\) the coefficients \(v_{5,0},\ldots,v_{5,19}\) are
\[
1,19,111,458,1491,3891,8828,18659,35157,54318,
65846,61987,45383,25872,11433,3862,969,171,19,1 .
\]
Thus the visible ranks on two, three, and four axes are respectively **150, 849, 4066**, out of \(625,15625,390625\). The ternary coefficients are \(1,5,7,8,5,1\), reproducing the previously known all-axis formula.

## Support splitting and the top coefficients

Setting any one log-coordinate to zero preserves the branch kernel: on the character side it composes a cyclic character with the homomorphism sending the corresponding generator to 1. Lower-order characters are already among the branch tests. Thus the commuting zero-coordinate projections split both kernel and visible quotient by **exact monomial support**. This gives the binomial polynomial, and \(v_{p,k}\) is the visible rank of full-support forms on \(k\) variables.

In degree \(n<M\), two positive exponent vectors on support \(k\) can first have the same torus character at \(n\ge k+p-1\). When \(k\ge M-2(p-1)\), this first possible collision is already in the range \(e=1\), so no derivative tests occur in the collision degrees. Outside the full-support torus all these forms vanish automatically. In the torus, distinct characters give independent functions, and the projective test is equivalent because the degree is fixed. Below the collision threshold, ordinary evaluation on the torus already detects every monomial independently.

Write its exponent vector as \(\alpha=r+(p-1)b\), where \(1\le r_i\le p-1\). In the stated high-support range, \(\sum b_i\) can only be zero or one. For each character where it is one, \(k\) monomials collapse to one torus value, a loss of \(k-1\). The number of such characters over all \(n<M\) is the number of \(r\)'s with \(\sum (r_i-1)\le M-k-p\); the individual upper bounds are inactive there. It is \(\binom{M-p}{k}\). Summing the raw full-support monomials below \(M\) gives \(\binom{M-1}{k}\), proving the formula.

## Exact small-support character blocks

The following reduction handles **all** remaining coefficients without reading exponentially many projective directions jointly. A torus-character subspace consists of
\[
 F(X)=X^r f(Y_1,\ldots,Y_k),\qquad Y_i=X_i^{p-1},\qquad
 \deg f=B=(n-\textstyle\sum_i r_i)/(p-1).
\]
The finite torus has order prime to \(p\) and preserves the jet ideal, so the decomposition into these subspaces is exact.

At a rational direction of support \(S\), normalize a pivot in \(S\) to 1. On nonzero coordinates the map \(X_i\mapsto Y_i\) is a local coordinate change with invertible derivative and sends each nonzero residual value to 1. Off support, \(X_i^{r_i}\) contributes \(r_i\) to the vanishing budget and any nonzero power of \(Y_i\) costs an additional \(p-1\). Since that additional cost plus \(r_i\) is at least \(p\ge e\), only \(f|_{Y_{S^c}=0}\) can be visible. The exact remaining requirement is an ordinary jet of order \(e-\sum_{i\notin S}r_i\) at the all-ones point of that face, with a nonpositive requirement imposing nothing. Here vanishing to order \(m\) means all Taylor coefficients of total degree less than \(m\) vanish.

Thus for each sorted residue vector \(r\), assemble a small finite matrix on columns of degree-\(B\) monomials in \(Y\), rows from all such face jets. A Taylor row at a face is a product of binomial coefficients in the active exponents, zero if an off-face exponent is positive. Weight the rank by the number of permutations of \(r\). This computes the complete \(p=5\) coefficient list above and works at any prime with finite per-prime cost. A separately constructed matrix of direct projective Hasse jets confirms the \(p=3,5\) ranks at two, three and four axes. Higher-order cyclic axes require a different transverse cost, as in [Littlewood's Newton dictionary](https://github.com/eliottcassidy2000/math/commit/4178cb5ff4fa768a2a0a30e191cdf5331d60dffc); no extension to depth three or to mixed-characteristic precision is asserted here.

```js
function coefficients(p){
 const M=p*(p-1),C=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return Math.round(x)};
 const mod=x=>(x%p+p)%p, inv=Array(p).fill(0);for(let u=1;u<p;u++){let v=1;while(u*v%p!==1)v++;inv[u]=v}
 const v=[1];
 for(let k=1;k<M;k++){
   if(k>=M-2*(p-1)){v[k]=C(M-1,k)-(k-1)*C(M-p,k);continue;}
   let sum=0;
   const type=(r,last,S)=>{
     if(S+(k-r.length)*last>=M)return;
     if(r.length<k){for(let a=last;a<p;a++)type([...r,a],a,S+a);return;}
     let mult=1,used=0;for(let i=1;i<p;i++){const m=r.filter(a=>a===i).length;mult*=C(used+m,m);used+=m;}
     for(let B=0,N=S;N<M;B++,N+=p-1){
       const e=Math.ceil((M-N)/(p-1)),X=[];
       function vectors(k,m,g,emit){if(k===0){if(m===0)emit(g);return;}
         for(let i=0;i<=m;i++)vectors(k-1,m-i,[...g,i],emit);}
       vectors(k,B,[],b=>X.push(b));
       if(X.length===1){sum+=mult;continue;}
       const rows=new Map();
       function add(row){
         for(let i=0;i<row.length;i++)if(row[i]){
           if(!rows.has(i)){const c=inv[row[i]];rows.set(i,row.map(x=>mod(x*c)));return;}
           const c=row[i],base=rows.get(i);
           for(let j=i;j<row.length;j++)row[j]=mod(row[j]-c*base[j]);
         }
       }
       function supports(o,start,R){
         if(o.length<k){
           const outside=new Set(o),inside=Array.from({length:k},(_,i)=>i).filter(i=>!outside.has(i)).slice(1);
           for(let d=0;d<e-R;d++)vectors(inside.length,d,[],g=>{
             add(X.map(b=>o.some(i=>b[i])?0:inside.reduce((x,i,j)=>x*C(b[i],g[j])%p,1)));
           });
         }
         for(let i=start;i<k;i++)if(R+r[i]<e)supports([...o,i],i+1,R+r[i]);
       }
       supports([],0,0);sum+=mult*rows.size;
     }
   };
   type([],1,0);v[k]=sum;
 }
 return v;
}function direct(p,d){
 const M=p*(p-1),mod=x=>(x%p+p)%p,out=[];
 const C=Array.from({length:M},()=>Array(M).fill(0));
 for(let i=0;i<M;i++){C[i][0]=1;for(let j=1;j<=i;j++)C[i][j]=(C[i-1][j]+C[i-1][j-1])%p;}
 const pw=Array.from({length:p},(_,i)=>{const a=[1];while(a.length<M)a.push(a.at(-1)*i%p);return a});
 const dirs=[];
 for(let i=0;i<p**d;i++){const a=Array.from({length:d},(_,j)=>Math.floor(i/p**j)%p);if(a.find(x=>x)===1)dirs.push(a);}
 const inv=Array(p).fill(0);for(let x=1;x<p;x++){let y=1;while(x*y%p!==1)y++;inv[x]=y}
 function all(d,n){const out=[];function f(a,r){if(a.length===d-1){out.push([...a,r]);return}for(let j=0;j<=r;j++)f([...a,j],r-j);}f([],n);return out}
 for(let n=0;n<M;n++){
   const X=all(d,n),e=Math.ceil((M-n)/(p-1)),beta=[],rows=new Map();
   for(let j=0;j<e;j++)beta.push(...all(d-1,j));
   for(const a of dirs){
     const pivot=a.findIndex(x=>x),idx=Array.from({length:d},(_,i)=>i).filter(i=>i!==pivot);
     for(const b of beta){
       const R=X.map(x=>idx.reduce((w,j,i)=>b[i]>x[j]?0:w*C[x[j]][b[i]]*pw[a[j]][x[j]-b[i]]%p,1));
       for(let i=0;i<R.length;i++)if(R[i]){
         if(!rows.has(i)){const c=inv[R[i]];for(let j=i;j<R.length;j++)R[j]=mod(R[j]*c);rows.set(i,R);break}
         const c=R[i],V=rows.get(i);for(let j=i;j<R.length;j++)R[j]=mod(R[j]-c*V[j]);
       }
     }
   }
   out.push(rows.size);
 }
 return out;
}
const out=[];
for(const [p,d] of [[3,2],[3,3],[3,4],[5,2],[5,3],[5,4]]){
 const X=coefficients(p),V=direct(p,d);
 const C=(n,k)=>{let u=1;for(let i=1;i<=k;i++)u=u*(n-i+1)/i;return Math.round(u)};
 const a=X.slice(0,d+1).reduce((s,v,k)=>s+C(d,k)*v,0),b=V.reduce((s,v)=>s+v,0);
 if(a!==b)throw Error([p,d,a,b]);out.push([p,d,a]);
}
console.log(out,coefficients(5));
```
