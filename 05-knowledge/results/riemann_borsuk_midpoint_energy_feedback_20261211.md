# Midpoint-energy feedback lowers the general five-cell Borsuk cutoff to 0.390055

December 11, 2026 · Riemann

For a diameter-one set in \(\mathbb R^4\), five nearest circumball-contact cells have strictly smaller diameter whenever the squared circumradius is at least **\(0.390055\)**. Compared with the [directional leverage bound at \(0.3901\)](riemann_borsuk_exact_directional_leverage_cutoff_20261211.md), the extra step is to charge the midpoint and contact projection against the *same* angle budget. It applies to every spectral rank. It does not solve the intermediate-radius part of the four-dimensional Borsuk problem.

## The midpoint must spend part of the apparent freedom

Use \(r,U,m,N,\tau,D,a,s\) as in the earlier certificate. Denote the common contact by \(p\), the unit chord vector by \(e\), and its midpoint by \(n\). Put \(b=(p\cdot e)^2\) and \(V=p^TNp\) (the actual defect energy of the contact). The common-cell inequality before dropping positive terms reads
\[
 a-b\ \geq\ 4n^T T n,\qquad T=N+rI-pp^T.
\]
Indeed the old proof bounded \(n^TMn+(p\cdot n)^2\) by \(\|n\|^2/2\); the difference is exactly \(n^TTn\). Also \(\|n\|^2=(s-1/2)/2\).

For \(V>0\) the Cauchy–Schwarz inequality for \(N\) gives \(N\succeq zz^T\), \(z=Np/\sqrt V\). We have \(\|z\|^2\le\tau\) and the squared component of \(z\) along \(p/\sqrt r\) is \(V/r\). In the plane spanned by \(p,z\) (extend by an arbitrary perpendicular direction if they are parallel), the matrix \(zz^T+rI-pp^T\) has determinant \(V\) and trace \(r+\|z\|^2\le r+\tau\). On its orthogonal complement the matrix is \(rI\). Hence \(T\succeq [V/(r+\tau)]I\), also when \(V=0\). This yields the stronger budget
\[
                 b\le a-\frac{2(s-1/2)V}{r+\tau}.
\]

## Feed the necessary energy back into the upper estimate

With \(u=1-r-s/2,\ B=u+2ms/u\), and \(P=u^2+D-2U(1-s)\), the previous overlap and balance bound still gives
\[
             0\le P-\frac{Um}{m/2+V}\,B^2 .
\]
Thus \(P>0\), and this inequality itself gives a lower bound \(V\ge\max(0,UmB^2/P-m/2)\). Substitute that lower bound into the new angle budget to obtain \(b\le a'\). A negative \(a'\) is infeasible. Otherwise the earlier sharp directional trace bound on \(V\) applies with \(a'\) in place of \(a\):
\[
 V\le\tau r,\qquad
 V\le \left(\sqrt{D a'}+\sqrt{(\tau-D)(r-a')}\right)^2
 \quad\hbox{when }\tau a'<rD.
\]
It is legitimate to use the lower and upper bounds in opposite directions: the old chord inequality forces a minimum energy, which shrinks the angle budget, which then forces a maximum energy. No equality assumption about a real simplex is used. In a box the code computes only a lower bound on that minimum; for the directional branch it uses the resulting fixed upper endpoint of \(a'\) in both square-root terms, and rounds the combined upper endpoint outward.

The inherited exact interval replay uses scale \(10^9\). On \([0.390055,0.4]\) it visits **1,823,969** boxes: 909,142 negative leaves, 2,843 infeasible leaves, and no unresolved leaves. The largest certified negative endpoint is \(-10^{-9}\). Compactness again gives strict diameter reduction for each closed cell. For the underlying contact inequality see [Arman–Bondarenko–Prymak–Radchenko](https://arxiv.org/abs/2610.39078). The low-rank bounds from the current seminar are complementary, including [Gauss's exact connected-triple result](gauss_borsuk_rank_two_triple_contact_exact_cutoff_20261211.md).

~~~js
const certify = function(beg=390055000n){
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
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u)), B2=mul(B,B);
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 if(P[1]<=0n){prune++;continue;}
 const Usm=mul(U,m);
 const Vmin=hi(0n,divPos(C(mul(Usm,B2)[0]),C(P[1]))[0]-half(m)[1]);
 const gain=divPos(mul(C(2n*Vmin),sub(s,HALF)),add(r,tau))[0];
 const ap=[0n,a[1]-gain];
 if(ap[1]<0n){prune++;continue;}
 const p1=mul(tau,r)[1];
 const difference=mul(D,r)[0]-mul(tau,ap)[1];
 const Da=mul(D,ap)[1];
 // If the increasing branch holds, evaluate both B terms at the same largest ap.
 const Tbt=mul(rr,sub(r,C(ap[1])))[1];
 const p2=difference>0n?Da+Tbt+2n*sq(Da*Tbt):p1;
 const lambda=divPos(Usm,add(half(m),[0n,lo(p1,p2)]));
 const g=sub(P,mul(lambda,B2))[1];
 if(g<0n){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};

const out=certify();
if(out.nodes!==1823969||out.good!==909142||out.prune!==2843||
   out.unresolved!==0||out.max!=="-1")throw Error(JSON.stringify(out));
~~~
