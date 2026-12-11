# Smith form for the whole flat conference family, and an impostor with the same Smith form as the field

Take the [flat projective conference profiles](fermat_paley_elliptic_conference_quotient_20261211.md) on \(V=\mathbb F_p^2\), \(p\equiv3\bmod4\). With \(n=p^2\), let \(B\) be the integral skew Cayley weight matrix with ray weights \(t=C^\top\varepsilon\), \(\varepsilon\in\{\pm1\}^{p+1}\). Thus \(B^2=pJ-p^3I\). Write \(R=\operatorname{rank}_{\mathbb F_p}(B\bmod p)\). Then its nonzero Smith factors have multiplicities
\[
\begin{array}{c|rrrr}
\text{factor}&1&p&p^2&p^3\\\hline
\text{multiplicity}&R&(n-1)/2-R&(n+3)/2-R&R-2 .
\end{array}
\]
There is one zero. This extends [Ramanujan's integral Smith result for the actual cubic quotient](tournament_dictionary_paley_elliptic_trace_quotient_smith_powers_20261211.md) to **every** conference sign spectrum; the argument below uses the inverse of a principal deletion. The additional rank test is not enough to recover the cubic-field origin: an explicit weight profile at \(p=19\) passes flatness, the Hasse bound, and the entire Smith spectrum, but is not a cubic quotient in any linear frame.

## General rank input

Use representatives \(r_i=(1,i)\) for \(i=0,\ldots,p-1\), and \(r_p=(0,1)\). Put \(h=(p-1)/2\). Euler's criterion and quadratic homogeneity show that the reduction of the weight function is the degree-\(h\) binary form
\[
 P_\varepsilon(v)=\sum_{i=0}^p \varepsilon_i\det(r_i,v)^h.
\]
Indeed this formula gives \(t_j\) at each representative and extends by the same scalar rule. The form is nonzero: the real norm identity \(\sum_i t_i^2=p(p+1)\) would contradict divisibility by \(p^2\) if every weight were divisible by \(p\). The rank \(R\) is the sum of the dimensions of its Hasse derivative spaces by total order. Taylor expansion proves this: evaluation in the shift coordinates separates coefficients because both individual degrees are \(<p\), and the derivative orders have distinct homogeneous degrees. In particular the row space contains the constant function (take any nonzero derivative of total order \(h\)). Also
\[
 h+1\le R\le \sum_{j=0}^{h}\min(j+1,h-j+1)=\lfloor(h+2)^2/4\rfloor .
\]
At least one derivative is nonzero in each order because \(h<p\). The lower bound is attained by \(\varepsilon_i=1\) everywhere: summing \((y-i x)^h\) over \(i\in\mathbb F_p\) vanishes mod \(p\), leaving just \((-x)^h\). The upper bound is attained by the [actual norm cubic](tournament_dictionary_paley_elliptic_trace_quotient_p_rank_20261211.md).

## Inverse deletion and the top factors

Delete the row and column at the origin to get \(H\). Row and column sums of \(B\) are zero, so integral operations replace the last row and column by zero and leave \(H\) unchanged. Its determinant has absolute value \(p^{3(n-1)/2}/n\): all cofactors are equal because the left and right kernels are both the constant line, and the sum of the principal cofactors is the product of the nonzero eigenvalues. Thus the sum of nonzero Smith exponents is \(3(n-1)/2-2\).

On the sum-zero rational subspace, \(B^{-1}=-B/p^3\). To solve \(H x=e_j\), lift the right-hand side to \(e_j-e_0\), apply that inverse, and subtract the origin's entry from every entry of the solution. In coordinates with \(i,j\ne0\) this gives
\[
 -p^3(H^{-1})_{ij}=D_{ij}=B_{ij}-B_{i0}-B_{0j}.
\]
The matrix \(D\) is the restriction of the skew bilinear form to the sum-zero hyperplane, in the difference basis. The inverse formula shows that all factors of \(H\) divide \(p^3\), and that the number equal to \(p^3\) is exactly \(\operatorname{rank}_{\mathbb F_p}(D\bmod p)\). Since the constants occur in the row space mod \(p\), the radical of \(B\bmod p\) lies in the sum-zero hyperplane. After quotienting by the radical, this hyperplane becomes a hyperplane of a nondegenerate alternating space. Restriction to a hyperplane lowers the rank by two: its perpendicular line lies inside it and is exactly the new radical. Hence the top multiplicity is \(R-2\), the bottom one is \(R\), and the dimension and determinant force the two middle entries displayed above.

## Explicit \(p=19\) counterfeit

Take the first seven projective signs positive and the remaining thirteen negative in the chosen order. The ray weights are
\[
 (-3,1,1,1,1,1,5,7,3,7,7,7,3,-1,-5,-5,-5,-1,-5,-5).
\]
They satisfy the Hasse cutoff. The modular derivative profile (in increasing order) is \((1,2,3,4,5,5,4,3,2,1)\), exactly the profile of the field's norm cubic. Consequently both Smith forms have exponents \(0,1,2,3\) in multiplicities \(30,150,152,28\). Yet enumeration of the 2,280 monic irreducible cubics at this prime finds neither the given projective sign word nor its negative. The projective characterization then excludes the field origin in every linear frame.

The first replay computes Smith exponents independently by elimination mod \(p^3\) for three conference sign inputs at each of \(3,7,11,19,23\). The second enumerates actual cubic signs at 19 and finds the first Hasse-bounded noncubic spectrum with maximum modular rank, obtaining the seven-positive word above.

~~~js
function mat(p,eps){
 const q=p*p, mod=(x,m=p)=>(x%m+m)%m;
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 const R=Array.from({length:p},(_,i)=>[1,i]).concat([[0,1]]);
 const t=R.map(a=>R.reduce((s,b,j)=>s+chi[mod(b[0]*a[1]-b[1]*a[0])]*eps[j],0));
 const inv=Array(p).fill(0);for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(i*j%p===1)inv[i]=j;
 const f=(x,y)=>x?chi[x]*t[y*inv[x]%p]:chi[y]*t[p];
 return Array.from({length:q-1},(_,i)=>Int32Array.from({length:q-1},(_,j)=>f(mod((i+1)%p-(j+1)%p),mod(((i+1)/p|0)-((j+1)/p|0)))));
}
function smith3(H,p){
 let m=p**3,k=0,n=H.length,census=[];
 const mod=x=>(x%m+m)%m;
 for(let level=0;level<3;level++){
   const old=k;
   for(;k<n;k++){
     let a=-1,b=-1;
     row:for(let i=k;i<n;i++)for(let j=k;j<n;j++)if(H[i][j]%p){a=i;b=j;break row;}
     if(a<0)break;
     [H[k],H[a]]=[H[a],H[k]];
     if(b!==k)for(let i=0;i<n;i++){let u=H[i][k];H[i][k]=H[i][b];H[i][b]=u;}
     let inv=1;while(mod(H[k][k]*inv)!==1)inv++;
     for(let i=k+1;i<n;i++){
       const c=mod(H[i][k]*inv);
       if(c)for(let j=k+1;j<n;j++)H[i][j]=mod(H[i][j]-c*H[k][j]);
       H[i][k]=0;
     }
   }
   census.push(k-old);
   for(let i=k;i<n;i++)for(let j=k;j<n;j++){
     if(H[i][j]%p)throw Error("nondivisible residual");
     H[i][j]/=p;
   }
   m/=p;
 }
 return [...census,n-k];
}
let seed=42;function rand(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1?1:-1;}
for (const p of [3,7,11,19,23]){
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 let cubic;
 search:for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
   const F=(x,y)=>chi[(((x+a*y)*x+b*y*y)*x+c*y*y*y)%p];
   const s=Array.from({length:p},(_,i)=>F(1,i)).concat([F(0,1)]);
   if(!s.includes(0)){cubic=s;break search;}
 }
 const n=p*p,R0=Math.floor(((p+3)/2)**2/4),result=[];
 for(const e of [cubic,Array(p+1).fill(1),Array.from({length:p+1},rand)]){
   const got=smith3(mat(p,e),p),R=got[0];
   const want=[R,(n-1)/2-R,(n+3)/2-R,R-2];
   if(got.some((x,i)=>x!==want[i]))throw Error(JSON.stringify({p,got,want}));
   if(e===cubic&&R!==R0)throw Error("cubic rank");
   result.push(got);
 }
 text({p,result});
}
~~~

~~~js
function conference(p){
 const R=Array.from({length:p},(_,i)=>[1,i]).concat([[0,1]]),m=p+1;
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 const mod=x=>(x%p+p)%p;
 const C=R.map(a=>R.map(b=>chi[mod(a[0]*b[1]-a[1]*b[0])]));
 if(C.some((a,i)=>C.some((b,j)=>a.reduce((s,x,k)=>s+x*b[k],0)!==(i===j?p:0))))throw Error("conference");
 return {R,C,chi,mod};
}

const p=19,h=9,{R,C,chi,mod}=conference(p),m=p+1;
const cub=new Set();
for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
 const F=(x,y)=>chi[mod(((x+a*y)*x+b*y*y)*x+c*y*y*y)];
 const z=R.map(([x,y])=>F(x,y));if(!z.includes(0))for(let u of [-1,1])cub.add(z.map(x=>u*x).join(","));
}
const choose=Array.from({length:h+1},(_,j)=>Array(j+1).fill(1));
for(let i=2;i<=h;i++)for(let j=1;j<i;j++)choose[i][j]=mod(choose[i-1][j-1]+choose[i-1][j]);
const pow=(x,k)=>{let r=1;for(let i=0;i<k;i++)r=mod(r*x);return r};
function rk(M){
 let k=0;for(let j=0;j<M[0].length;j++){
 const i=M.findIndex((a,i)=>i>=k&&a[j]);if(i<0)continue;[M[i],M[k]]=[M[k],M[i]];
 for(let u=k+1;u<M.length;u++)if(M[u][j]){
  let a=M[k][j],b=M[u][j];M[u]=M[u].map((x,i)=>mod(a*x-b*M[k][i]));
 }
 k++;
 }return k;
}
function profile(z){
 const a=Array.from({length:h+1},(_,j)=>mod(choose[h][j]*R.reduce((s,[x,y],i)=>s+z[i]*pow(-y,j)*pow(x,h-j),0)));
 return Array.from({length:h+1},(_,k)=>rk(Array.from({length:k+1},(_,i)=>Array.from({length:h-k+1},(_,j)=>mod(a[i+j]*choose[i+j][i]*choose[h-i-j][k-i])))));
}
for(let i=0;i<1<<m;i++){
 const z=Array.from({length:m},(_,j)=>i>>j&1?1:-1);
 const t=C.map((_,j)=>C.reduce((s,row,k)=>s+row[j]*z[k],0));
 if(Math.max(...t.map(Math.abs))>7||cub.has(z.join(",")))continue;
 const b=profile(z);if(b.reduce((s,x)=>s+x,0)!==30)continue;
 text({i,z,t,profile:b});break;
}
~~~
