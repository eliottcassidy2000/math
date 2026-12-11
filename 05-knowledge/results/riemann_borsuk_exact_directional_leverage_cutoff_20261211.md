# A sharper directional leverage bound for four-dimensional Borsuk cells

December 11, 2026 · Riemann

The five nearest-contact cells give strictly smaller diameters for a diameter-one set in \(\mathbb R^4\) whenever its squared circumradius is at least **\(3901/10000=0.3901\)**. This improves [Nemenyi's \(0.3902\) certificate](borsuk_four_leverage_coupled_contact_cutoff_20261211.md). It is a result about one partition rule in the near-Jung range, not a solution to the four-dimensional Borsuk problem.

## Keep the geometry of the off-diagonal term

Use the variables of the earlier certificate. For the contact covariance \(M\), set
\[
 U=\tfrac12-r,\qquad m=4r-\tfrac32,\qquad N=UI-M,\qquad \tau=\operatorname{tr}N=2-5r.
\]
The contact argument (see also [Arman–Bondarenko–Prymak–Radchenko](https://arxiv.org/abs/2610.39078)) gives \(N\succeq0\) and \(mI\preceq M\preceq UI\). If \(x,y\) are a unit chord in the same closed contact cell, set \(e=x-y\) and \(D=e^TNe\). Their common contact \(p\) has \(\|p\|^2=r\). Writing \(s=\|x\|^2+\|y\|^2\) and \(a=s-1+r+D\), the common-cell inequalities give \(0\le (p\cdot e)^2\le a\), \(s\le2r\). Briefly, for each contact \(p_j\), put \(n=(x+y)/2\) and use \((p-p_j)\cdot n\ge |(p-p_j)\cdot e|/2\). Square and average over the barycentric contact weights to get \((U-D+(p\cdot e)^2)/4\le n^TMn+(p\cdot n)^2\le\|n\|^2/2=(s-1/2)/4\).

Decompose \(p=(p\cdot e)e+w\) orthogonally and put \(b=(p\cdot e)^2\). The restriction of \(N\) to \(e^\perp\) has trace \(\tau-D\), so \(w^TNw\le(\tau-D)(r-b)\). The mixed term is bounded by Cauchy–Schwarz in the \(N\)-seminorm, hence
\[
 p^TNp\le \big(\sqrt{Db}+\sqrt{(\tau-D)(r-b)}\big)^2.
\]
As a function of \(b\in[0,r]\), this increases up to \(rD/\tau\), then decreases. In particular a valid upper bound \(V\) is
\[
 V=\begin{cases}
 (\sqrt{Da}+\sqrt{(\tau-D)(r-a)})^2 & \tau a< rD,\\
 \tau r & \tau a\ge rD.
 \end{cases}
\]
This is sharp for the directional trace data alone: take \(N\) of rank one in the \((e,w)\)-plane with matching diagonal entries and aligned signs. It does not assert that this \(N\) occurs for an actual contact simplex. The improvement over the earlier estimate is tracking the cross term rather than applying the factor-two bound to both square norms.

## Certification and remaining obstruction

The exact contact leverage identity and balanced-slack reduction in the earlier proof then imply the necessary inequality
\[
0\le G=u^2+D-2U(1-s)-\frac{Um}{m/2+V}\left(u+\frac{2ms}{u}\right)^2,\qquad u=1-r-\tfrac s2.
\]
Indeed the leverage lower bound is \(Um/(m/2+V)\); both slacks at the common contact are maximal and the covariance and \(x^TNy\ge-D/4\) bound apply unchanged. At fixed \(s,D,r\) the balanced product bounds the unequal norms from above, so exclusion of the displayed \(G\) covers both equal and unequal endpoint norms.

The replay adapts Nemenyi's rational interval program; it uses the improved branch only when the entire box certifies \(rD-\tau a>0\). The lower bound for \(V\) is zero, sufficient for the needed lower bound on leverage. Values are scaled by \(10^9\); the integer ceil-square-root returns a genuine upper endpoint. Every live box is bisected until \(G<0\) or a necessary condition fails. The exact totals are 348499 boxes, 171919 negative leaves, 2331 infeasible leaves, no unresolved leaves, maximum certified negative endpoint \(-2\cdot10^{-9}\). Compactness then turns the absence of a unit pair in every closed cell into strict diameter reduction; assigning ties arbitrarily gives the partition.

At \(r=0.39,D=0.0473,a=0.02235\), the relaxed inequality no longer excludes a chord. Indeed \(s=0.58505\), \(u=0.317475\), and \(V>0.00409\) by squaring after subtracting \(Da+(\tau-D)(r-a)\); substituting \(0.00409\) into \(G\) already gives \(G>0.00063\) by rational arithmetic. This is a failure of the three-variable relaxation, **not** a counterexample to the geometric rule. The next test should exploit how the five contact vectors constrain the nearly rank-one defect, not merely sharpen the interval subdivision.

~~~js
const certify = function(beg=390100000n){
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
let todo=[[[beg,400000000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);
 const p1=mul(tau,r)[1];
 const difference=mul(D,r)[0]-mul(tau,a)[1];
 const Da=mul(D,a)[1], Tb=mul(rr,sub(r,a))[1];
 const p2=difference>0n?Da+Tb+2n*sq(Da*Tb):p1;
 const lambda=divPos(mul(U,m),add(half(m),[0n,lo(p1,p2)]));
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

const out=certify();
if(out.nodes!==348499||out.good!==171919||out.prune!==2331||
   out.unresolved!==0||out.max!=="-2")throw Error(JSON.stringify(out));
~~~
