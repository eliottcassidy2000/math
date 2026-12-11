# Reserve the spectral tail in the unrestricted Borsuk chord test

December 11, 2026. The five near-contact cells give a strict diameter reduction for every diameter-one set with squared circumradius at least **0.389995**, with no defect-rank or small-tail hypothesis. This joins [Hadamard's unrestricted cutoff at 0.39000](hadamard_borsuk_rank_free_039_exact_midpoint_optimizer_20261211.md) to the [low-tail certificate](hadamard_borsuk_radial_paired_trace_transport_20261211.md). No new claim about the full intermediate-radius Borsuk problem is made.

## The complementary case has less trace to spend

Let \(N\) be the PSD contact defect in four dimensions, \(\tau=\operatorname{tr}N=2-5r\), and let \(\epsilon\) sum its two bottom eigenvalues. On \(r\ge0.389995\) the already-proved tail allowance \(1.424\cdot10^{-5}\) applies, since it holds from \(0.38995\). So in the complementary case put
\[
 \tau_*=\tau-1.424\cdot10^{-5}.
\]
The operator norm of \(N\), and the trace of its restriction to **any two-dimensional subspace**, are at most \(\tau_*\). Indeed Ky Fan's variational principle bounds the latter by the two largest eigenvalues, whose sum is \(\tau-\epsilon\). With chord direction \(e\), contact \(p\), \(D=e^{\mathsf T}Ne\), and \(b=(p\cdot e)^2\), only the plane spanned by \(e,p\) is used in the directional estimate. Thus it becomes
\[
 p^{\mathsf T}Np\le
  \bigl(\sqrt{Db}+\sqrt{(\tau_*-D)(r-b)}\bigr)^2.
\]
If they are collinear, use any plane extending their line. Similarly in the shared midpoint charge, \(Np/\sqrt{p^{\mathsf T}Np}\) has squared norm at most \(\|N\|_{\rm op}\le\tau_*\). Both occurrences of the **available** trace can therefore be reduced together. The actual covariance floor \(m=4r-3/2\) and actual contact geometry are not altered.

## An actual contact has a stricter global energy ceiling

Let \(U=1/2-r\). In the contact basis, write \(L\) for the lifted defect, \(d_i=L_{ii}=U-\lambda_i/2\), and \(c_{ij}\ge0\) for the slack. Then
\[
 V_i=p_i^{\mathsf T}Np_i=\frac{U L_{ii}-(L^2)_{ii}}{\lambda_i}
      =d_i/2-\sum_{j\ne i}\lambda_j c_{ij}^2
      \ \le\ d_i/2-d_i^2/(1-\lambda_i).
\]
The equality follows from the contact factorization, since the covariance Gram \(B=U(I-zz^{\mathsf T})-L\) satisfies \(P^{\mathsf T}NP=BL\), \(P_i=\sqrt{\lambda_i}p_i\). The final inequality uses \(d_i=\sum_{j\ne i}\lambda_jc_{ij}\) and weighted Cauchy–Schwarz. As in the earlier support proof, \(\tau\ge d_i(1+\lambda_i/(2U))\) from the total incident edge mass, giving \(\lambda_i\ge2\sqrt{U(U-\tau)}\). Substitute a box lower bound \(\lambda_-\) from this formula and the consequent upper \(d_+=U_+-\lambda_-/2\). The scalar function \(d/2-d^2/(1-\lambda_-)\) is increasing for \(4d\le1-\lambda_-\); if the outward box does not certify this range, the simpler cap \(d_+/2\) suffices. This improves the initial energy ceiling using the actual contact relations, not a hypothetical spectrum alone.

## Exact replay

Below is Hadamard's original interval code with only the available-trace reserve and contact ceiling inserted, reusing the fixed integer multipliers. All intervals are outward rounded. The complementary band \([0.389995,0.390000]\) passes in 4,798,083 boxes: 273 strict negative leaves and 2,398,769 infeasible leaves, no unresolved leaves. Combining this complementary check with the small-tail and above-band certificates covers every contact defect in the stated radius range.

~~~javascript
const certify = function(beg=389995000n, initial=null){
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
 const U=sub(HALF,r),tau0=sub(C(2n*Q),mul(C(5n*Q),r)),tau=sub(tau0,C(14240n)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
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
 const Vmin=hi(0n,divPos(C(mul(Usm,B2)[0]),C(P[1]))[0]-half(m)[1]);

 const massLo=2n*hi(0n,sq(hi(0n,mul(U,m)[0])*Q)-1n);
 const dhi=hi(0n,U[1]-floor(massLo,2n));
 const cv=4n*dhi<=Q-massLo?ceil(dhi,2n)-floor(dhi*dhi,Q-massLo):ceil(dhi,2n);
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
 for(let it=0;it<8;it++){
   if(VP<Vmin){prune++;leaf=true;break;}
   g=sub(P,mul(divPos(Usm,add(half(m),C(VP))),B2))[1];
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



const result=certify();
if(result.nodes!==4798083||result.good!==273||result.prune!==2398769||result.unresolved||result.max!=="-1")throw Error(JSON.stringify(result));
console.log(result);
~~~
