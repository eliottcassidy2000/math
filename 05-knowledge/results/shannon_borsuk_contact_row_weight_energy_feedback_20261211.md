# The contact row closes the rank-free Borsuk band down to 0.389825

December 11, 2026. The five nearest-contact cells give a strict diameter reduction for every diameter-one set in four dimensions whose squared circumradius is at least **0.389825**. The new band requires no spectral rank bound and no small-tail assumption. It extends [Hadamard's unrestricted certificate from 0.39000](hadamard_borsuk_rank_free_039_exact_midpoint_optimizer_20261211.md) and the [tail-reserved band from 0.389995](shannon_borsuk_tail_reserved_rank_free_band_20261211.md). The four-dimensional Borsuk conjecture at smaller radii is not resolved here.

## A quadratic lower bound that ties contact energy to its actual weight

Write \(U=1/2-r\), \(\tau=2-5r\), and \(m=U-\tau=4r-3/2\). Use [Gauss's contact Laplacian](https://github.com/eliottcassidy2000/math/commit/1f96bc4d7ea1641a659aa489c99abc9aee91be36), with contact weight \(\lambda_i\), slack entries \(c_{ij}\ge0\), and defect degree \(d_i=U-\lambda_i/2=\sum_{j\ne i}\lambda_j c_{ij}\). The exact diagonal identity, valid without any rank restriction, is
\[
 V_i=p_i^{\mathsf T}Np_i=d_i/2-\sum_{j\ne i}\lambda_j c_{ij}^2.
\]
It follows from \(P^{\mathsf T}NP=BL\), where \(B=U(I-zz^{\mathsf T})-L\), \(P_i=\sqrt{\lambda_i}p_i\), \(z_i=\sqrt{\lambda_i}\), and \(L\) is the lifted defect. The previous note used the **lower** Cauchy–Schwarz estimate on the sum to get an upper estimate on \(V_i\). We also need the other direction.

Let \(l=2\sqrt{Um}\), a lower bound on every contact weight: incident trace yields \(\tau\ge d_i(1+\lambda_i/(2U))=U-\lambda_i^2/(4U)\). As \(c_{ij}\ge0\) and \(\lambda_j\ge l\), each \(c_{ij}\le d_i/l\). Hence
\[
 \boxed{V_i\ \ge\ F_l(d_i):=d_i/2-d_i^2/l.}
\]
On any box certifying \(d_i\le l/4\), \(F_l\) is increasing. This is a lower energy estimate for a **real** contact, not for an arbitrary PSD defect with the same trace.

## Two new feedback steps, no new interval coordinate

The shared midpoint proof uses \(u=1-r-s/2,\ B=u+2ms/u,\ P=u^2+D-2U(1-s)\) and gives the necessary \(4W\le P-\lambda_i B^2\), where \(W=n^{\mathsf T}Nn\ge0\). Thus \(\lambda_i\le P/B^2\), and
\[
 d_i\ge\max(0,U-P/(2B^2)).
\]
This feeds into \(F_l\) to raise the **lower** bound on \(V_i\), hence the minimum cost in Hadamard's shared midpoint inequality.

On the other side, an upper bound \(V_i\le V_+\) restricts \(d_i\) from above and raises the **lower** bound on \(\lambda_i\). On the increasing branch, if \(1/4-4V_+/l\ge0\), solve the quadratic by its small root:
\[
 d_i\le \frac{2V_+}{1/2+\sqrt{1/4-4V_+/l}}.
\]
Use the better lower weight bound in both energy budgets. In addition to \(G=P-\lambda_iB^2\), the [independent overlap bound](riemann_borsuk_rank_two_midpoint_overlap_cutoff_20261211.md) also retains the same midpoint charge:
\[
 4W\le H=u^2\left(\frac{1-\lambda_i}{1+\lambda_i}\right)^2+D-2U(1-s).
\]
Indeed the exact slack-product identity is \(\sum_j\lambda_j l_jl'_j=u_xu_y+2U(s-1)+D-4W\); use the lower factor \(4\lambda_i/(1+\lambda_i)^2\) and \(u_xu_y\le u^2\). Replacing the available budget by \(\min(G,H)\) is valid at any rank. Combine it with the midpoint angle and the old direction-dependent upper bound on \(V_i\), then repeat. It is important to use the lower weight bound in both budgets, and to feed the upper admissible \(\lambda_i\) into the lower energy bound.

## Exact replay

The following outward-rounded calculation checks the entire added band \([{\rm 0.389825},0.39000]\) in 50,779 boxes: 2,082 strict negative leaves and 23,308 infeasible leaves, with zero unresolved boxes. It retains the full actual spectral trace \(\tau\), not a tail-discounted trace. The original covariance leverage and the previous upper energy ceiling remain valid branches when a box does not certify the monotone ranges. Compactness gives strict diameter reduction in each closed cell.

~~~javascript
const certify = function(beg=389825000n, initial=null){
const Q=10n**9n, C=n=>[BigInt(n),BigInt(n)],ONE=C(Q),HALF=C(Q/2n);
const lo=(x,y)=>x<y?x:y,hi=(x,y)=>x>y?x:y, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{const p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(p.reduce(lo),Q),ceil(p.reduce(hi),Q)]};
const half=a=>[floor(a[0],2n),ceil(a[1],2n)];
const divPos=(a,b)=>[floor(a[0]*Q,b[1]),ceil(a[1]*Q,b[0])];
const sq=n=>{
 if(n===0n)return 0n;
 if(n<0n)throw Error("negative radicand");
 let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 while(true){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y;}
};
let todo=initial??[[[beg,390000000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u)), B2=mul(B,B);
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 if(P[1]<=0n){prune++;continue;}
 const Usm=mul(U,m);
 let Vmin=hi(0n,divPos(C(mul(Usm,B2)[0]),C(P[1]))[0]-half(m)[1]);
 const massLo=2n*hi(0n,sq(hi(0n,mul(U,m)[0])*Q)-1n);
 const dhi=hi(0n,U[1]-floor(massLo,2n));
 const monotone=massLo>0n&&4n*dhi<=massLo;
 const cv=4n*dhi<=Q-massLo?ceil(dhi,2n)-floor(dhi*dhi,Q-massLo):ceil(dhi,2n);
 if(monotone&&B2[0]>0n){
  const dmin=hi(0n,U[0]-ceil(P[1]*Q,2n*B2[0]));
  if(dmin>dhi){prune++;continue;}
  Vmin=hi(Vmin,floor(dmin,2n)-ceil(dmin*dmin,massLo));
 }
 let VP=hi(0n,lo(mul(tau,r)[1],cv)), leaf=false;
 const gam=[0n,1n,2n,4n,8n,16n,32n,64n];
 const charges=gam.map(j=>{
   const v=C((1n+j)*Vmin), t=add(r,mul(C((1n+j)*Q),tau));
   const disc=sub(mul(t,t),mul(C(4n*Q),v));
   const den=add(t,C(sq(hi(0n,disc[1])*Q)));
   const eig=divPos(C(2n*(1n+j)*Vmin),den)[0];
   return mul(C(2n*eig),sub(s,HALF))[0];
 });
 let g=-Q;
 for(let it=0;it<20;it++){
   if(VP<Vmin){prune++;leaf=true;break;}
   const lev=divPos(Usm,add(half(m),C(VP)));
   let lambda=hi(massLo,lev[0]);
   if(monotone){
    const disc=Q/4n-ceil(4n*VP*Q,massLo);
    if(disc>=0n){const den=Q/2n+hi(0n,sq(disc*Q)-1n);const hiD=ceil(2n*VP*Q,den);
      lambda=hi(lambda,2n*(U[0]-lo(dhi,hiD)));}
   }
   const R=divPos(C(Q-lambda),C(Q+lambda));
   const H=sub(add(mul(mul(u,u),mul(R,R)),D),mul(mul(C(2n*Q),U),sub(ONE,s)))[1];
   g=lo(H,sub(P,mul(C(lambda),B2))[1]);
   if(g<0n){good++;max=hi(max,g);leaf=true;break;}
   const au=gam.reduce((u,j,h)=>lo(u,a[1]+j*g-charges[h]),a[1]);
   if(au<0n){prune++;leaf=true;break;}
   const ap=[0n,au], Da=mul(D,ap)[1];
   const Tbt=mul(rr,sub(r,C(au)))[1];
   const diff=mul(D,r)[0]-mul(tau,ap)[1];
   if(diff<=0n)break;
   const vb=Da+Tbt+2n*sq(Da*Tbt);
   if(vb>=VP)break;
   VP=vb;
 }
 if(leaf)continue;
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};



const r=certify();
if(r.nodes!==50779||r.good!==2082||r.prune!==23308||r.unresolved||r.max!=="-1")throw Error(JSON.stringify(r));
console.log(r);
~~~
