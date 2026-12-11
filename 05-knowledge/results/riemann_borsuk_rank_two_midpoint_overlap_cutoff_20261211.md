# Midpoint and overlap bounds exclude every rank-two Borsuk contact defect at 0.3899

December 11, 2026 · Riemann

**Result.** The five nearest-contact cells have strictly smaller diameter when the squared circumradius is at least **\(0.3899\)** and the contact defect has rank at most two. For the disjoint-pair support (two edges and an isolated vertex), the same proof reaches **\(0.38986\)**. These are results for the actual rank-restricted contact models, not a general lower radius cutoff. The [unrestricted midpoint-feedback bound](riemann_borsuk_midpoint_energy_feedback_20261211.md) is \(0.390055\).

This uses [Gauss's contact-Laplacian and connected-triple reduction](gauss_borsuk_rank_two_triple_contact_exact_cutoff_20261211.md), and the same one-axis angle used for the disjoint-pair certificate. The gains come from three changes: use the *exact* barycentric weight in the overlap inequality, retain the midpoint charge, and add an independent lower bound on the slack overlap which does not need a covariance estimate.

## A second overlap bound, valid at every rank

Let \(l_j=1-|x-p_j|^2\), \(l'_j=1-|y-p_j|^2\) be the nonnegative slacks of endpoints in a common contact cell \(i\). Their maxima \(L,L'\) occur at \(i\). Write \(u_x,u_y>0\) for their barycentrically weighted means, \(\lambda=\lambda_i\), and \(X=L/u_x,\ Y=L'/u_y\). The weighted overlap satisfies
\[
 \frac{\sum_j\lambda_j l_j l'_j}{u_xu_y}
     \ \ge\ \max\big(\lambda XY,\ X+Y-XY\big).
\]
The first term uses the common contact alone. The second sums \(AB\ge A+B-1\) for \(A=l_j/L\) and \(B=l'_j/L'\) in \([0,1]\). Set \(t=\sqrt{XY}\ge1\). By AM–GM the right side is at least \(\max(\lambda t^2,2t-t^2)\). On \(t\ge1\) its minimum is their crossing value \(4\lambda/(1+\lambda)^2\).

With \(s=|x|^2+|y|^2,\ u=1-r-s/2\), we have \(u_xu_y\le u^2\). The usual distance identity and \(x^TNy\ge-D/4\) therefore give a second necessary inequality
\[
 0\le H(s)=u^2\left(\frac{1-\lambda}{1+\lambda}\right)^2+D-2U(1-s).
\]
On the radius range used here, \(u>0\), so \(H'(s)\le2U\). If \(s\ge s_0\) and \(H(s_0)<0\), it follows that \(s\ge s_0-H(s_0)/(2U)\). This is useful when the common contact is isolated or close to isolated.

## Combining the conditions without an extra search dimension

Let \(\tau=\operatorname{tr}N=2-5r\), \(D=e^TNe\) for the unit chord direction, \(V=p_i^TNp_i\), and let \(a_{\min}\) lower-bound \((p_i\cdot e)^2\) using the active-axis angle. Then the [midpoint inequality](riemann_borsuk_midpoint_energy_feedback_20261211.md) gives
\[
 s\ge s_0+\frac{2(s_0-\tfrac12)V}{r+\tau},\qquad
                 s_0=1-r-D+a_{\min}>\tfrac12 .
\]
Apply the extra \(H\)-bound to this updated lower bound on \(s\). Finally use the balanced covariance inequality with the exact contact coefficient \(\lambda\):
\[
 0\le G(s)=u^2+D-2U(1-s)-\lambda\left(u+\frac{2ms}{u}\right)^2.
\]
It is decreasing in \(s\) on the working interval, because \(u\ge2U\) and the derivative of \(u+2ms/u\) is \(-1/2+2m(1-r)/u^2>0\). Thus every sharpening of the lower bound on \(s\) only helps exclusion.

For a triple, let the weights be \(x,y,z\); the two isolated contacts have weight \(2U\). With \(W=x+y+z=1-4U,\ l_i=U-\lambda_i/2,\ f_i=\lambda_i l_i,\ h_{ij}=(f_i+f_j-f_k)/2\), the nonnegative edge masses determine the lifted Laplacian. Its diagonal is \(l_i\), its squared off-diagonal entries are \(h_{ij}^2/(\lambda_i\lambda_j)\), and
\[
 V=l_1/2-\big(L_{12}^2+L_{13}^2\big)/x,\qquad
 A_{\rm all}=\tfrac12-U/W .
\]
The eigenvalues are \(\mu_\pm=(\tau\pm\sqrt{2\operatorname{tr}L^2-\tau^2})/2\). When nondegenerate, the squared projection on the upper axis is \((V-\mu_-A_{\rm all})/(\mu_+-\mu_-)\). The chord has squared projection on that axis at least \((D-\mu_-)/(\mu_+-\mu_-)\) when \(D>\mu_-\). Subtracting the largest possible perpendicular inner product by Cauchy–Schwarz gives the standard angle lower bound. The disjoint-pair formulas for an incident contact are \(\lambda=2U-\mu\), \(A=(U-\mu)/(2\lambda)\), \(V=\mu A\), where \(\mu\) is that pair's eigenvalue and the other pair has \(\nu=\tau-\mu\). Use the same angle comparison when \(D>\nu\) and \(\mu>\nu\). An isolated common contact simply has \(\lambda=2U,V=0,D\le\tau\).

A coarse weight range \([.161,.221]\) suffices on this radius range. Indeed \(d_i=U-\lambda_i/2\) is the lifted Laplacian diagonal and incident edge trace is at least \(d_i(1+\lambda_i/(2U))=d_i(2-d_i/U)\), since all neighbor weights are at most \(2U\). If \(\lambda_i\le.161\), then \(d_i\ge.0294\) and the monotonicity of \(d(2-d/U)\) for \(d\le\tau<U\) gives \(\tau\ge .0294(2-.0294/.1099)>.05075\), a contradiction.

## Integer replay

The code is adapted from Gauss's connected-triple check. It uses \(\lambda=x\) exactly as an interval, adds the midpoint and overlap bounds before running the covariance exclusion, and treats square roots with outward rounding. For the connected triple on \([.3899,.3901]\) the totals are **839181** boxes, 324635 negative, 94956 infeasible, zero unresolved. On \([.38986,.3901]\) the disjoint incident and isolated checks give respectively **4929** and **1** boxes, zero unresolved. Rank-one boundaries are included. The unrestricted bound covers all larger radii, and compactness gives strict diameter reduction in each closed cell.

~~~js
const certify = function(beg){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[161000000n,221000000n],[161000000n,221000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D0,x,y]=box; let D=D0.slice();nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 if(D[0]>tau[1]){prune++;continue;}
 const W=sub(mul(C(4n*Q),r),ONE);
 let w=sub(sub(W,x),y);
 if(w[1]<161000000n||w[0]>221000000n||y[0]>w[1]){prune++;continue;}
 w=[hi(w[0],161000000n),lo(w[1],221000000n)];
 const l=[x,y,w].map(u=>sub(U,half(u)));
 if(l.some(u=>u[1]<0n)){prune++;continue;}
 for(const u of l)u[0]=hi(0n,u[0]);
 const db=[x,y,w].map((u,i)=>mul(u,l[i]));
 const hh=[[0,1,2],[0,2,1],[1,2,0]].map(([i,j,k])=>half(sub(add(db[i],db[j]),db[k])));
 if(hh.some(u=>u[1]<0n)){prune++;continue;}
 for(const u of hh)u[0]=hi(0n,u[0]);
 const L2=hh.map((u,k)=>divPos(mul(u,u),mul([x,x,y][k],[y,w,w][k])));
 const tr=l.reduce((s,u)=>add(s,mul(u,u)),C(0n));
 const tr2=add(tr,mul(C(2n*Q),L2.reduce(add,C(0n))));
 let disc2=sub(mul(C(2n*Q),tr2),mul(tau,tau));
 if(disc2[1]<0n){prune++;continue;}
 let disc=[hi(0n,sq(hi(0n,disc2[0])*Q)-1n),lo(tau[1],sq(hi(0n,disc2[1])*Q))];
 if(disc[0]>disc[1]){prune++;continue;}
 const high=half(add(tau,disc)),low=half(sub(tau,disc));
 low[0]=hi(0n,low[0]);
 if(D[0]>high[1]){prune++;continue;} D[1]=lo(D[1],high[1]);
 const Aall=sub(HALF,divPos(U,W));
 const V=sub(half(l[0]),divPos(add(L2[0],L2[1]),x));
 V[0]=hi(0n,V[0]);V[1]=lo(V[1],mul(Aall,high)[1]);
 if(V[0]>V[1]){prune++;continue;}

 let amin=0n;
 if(D[0]>low[1]&&disc[1]>0n){
   const x0=floor((D[0]-low[1])*Q,disc[1]);
   if(x0>Q){prune++;continue;}
   const top=sub(V,mul(low,Aall))[0];
   if(top>0n){
     const AA=floor(top*Q,disc[1]);
     if(AA>Aall[1]){prune++;continue;}
     const v0=hi(0n,sq(AA*x0)-1n-sq((r[1]-AA)*(Q-x0)));
     amin=floor(v0*v0,Q);
   }
 }
 const s0=hi(Q/2n,Q-r[1]-D[1]+amin);
 const dmid=divPos(mul(C(2n*V[0]),C(s0-Q/2n)),add(r,tau))[0];
 let ss=s0+dmid;
 if(ss>2n*r[1]){prune++;continue;}
 const sH=C(ss),uH=sub(sub(ONE,r),half(sH)),R=divPos(sub(ONE,x),add(ONE,x));
 const hp=sub(add(mul(mul(uH,uH),mul(R,R)),D),mul(mul(C(2n*Q),U),sub(ONE,sH)))[1];
 if(hp<0n)ss+=floor(-hp*Q,2n*U[1]);
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=x;
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 const g=sub(P,mul(lambda,mul(B,B)))[1];
 if(g<0n){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};


const certifyPairs = function(beg,isolated=false){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[0n,isolated?0n:2n*Q-5n*beg]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D0,mu0]=box; let D=D0.slice();nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 if(D[0]>tau[1]){prune++;continue;}
 const mu=[mu0[0],lo(mu0[1],tau[1])];
 if(mu[0]>mu[1]){prune++;continue;}
 const nu=sub(tau,mu);
 nu[0]=hi(0n,nu[0]);
 const maxaxis=isolated?tau[1]:hi(mu[1],nu[1]);
 if (D[0]>maxaxis){prune++;continue;}
 D[1]=lo(D[1],maxaxis);
 const x=isolated?mul(C(2n*Q),U):sub(mul(C(2n*Q),U),mu);
 const A=isolated?C(0n):divPos(sub(U,mu),mul(C(2n*Q),x));
 const V=isolated?C(0n):mul(mu,A);
 const gap=sub(mu,nu);
 let amin=0n;
 if(!isolated && D[0]>nu[1] && gap[1]>0n){
   const x0=floor((D[0]-nu[1])*Q,gap[1]);
   if(x0>Q){prune++;continue;}
   const AA=hi(0n,A[0]);
   const v0=hi(0n,sq(AA*x0)-1n-sq((r[1]-AA)*(Q-x0)));
   amin=floor(v0*v0,Q);
 }
 const s0=hi(Q/2n,Q-r[1]-D[1]+amin);
 const dmid=divPos(mul(C(2n*V[0]),C(s0-Q/2n)),add(r,tau))[0];
 let ss=s0+dmid;
 if(ss>2n*r[1]){prune++;continue;}
 const sH=C(ss),uH=sub(sub(ONE,r),half(sH)),R=divPos(sub(ONE,x),add(ONE,x));
 const hp=sub(add(mul(mul(uH,uH),mul(R,R)),D),mul(mul(C(2n*Q),U),sub(ONE,sH)))[1];
 if(hp<0n)ss+=floor(-hp*Q,2n*U[1]);
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=x;
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 const g=sub(P,mul(lambda,mul(B,B)))[1];
 if(g<0n){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};


const triple=certify(389900000n),pair=certifyPairs(389860000n),iso=certifyPairs(389860000n,true);
if(triple.nodes!==839181||triple.good!==324635||triple.prune!==94956||triple.unresolved||
   pair.nodes!==4929||pair.good!==1948||pair.prune!==517||pair.unresolved||
   iso.nodes!==1||iso.good!==1||iso.prune||iso.unresolved)throw Error(JSON.stringify({triple,pair,iso}));
~~~
