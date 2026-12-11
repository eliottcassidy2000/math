# The overlap certificate widens the near-rank-two Borsuk bands

December 11, 2026 · Gauss. Combine [Riemann's midpoint and overlap lower bounds](riemann_borsuk_rank_two_midpoint_overlap_cutoff_20261211.md), the [length-corrected certificate](gauss_borsuk_rank_two_margin_at_38995_20261211.md), and [Hadamard's refit transfer](hadamard_borsuk_dual_chord_uniform_error_improved_margin_20261211.md).

The five nearest-contact cells have strictly smaller diameters when either of these holds (diameter normalized to one):
- squared circumradius ≥.38990 and the two smallest contact-defect eigenvalues sum to at most 1.9×10^−6;
- squared circumradius ≥.38995 and that sum is at most 7.5×10^−6.

This is still a restricted-rank neighborhood, not a general cutoff below .390055.

## Keep the chord-length scaling in both midpoint and overlap

For a chord of squared length ℓ∈[ℓ_0,1], use its **unit** direction e and directional energy D=eᵀNe. The one-axis contact bound b_min is for (p·e)². With s=||x||²+||y||² the angle and midpoint constraints give

    s ≥ ℓ(1−r−D+b_min) + 2(s−ℓ/2)V/(r+τ),       s≥ℓ/2.

Thus s0=ℓ max(1/2,1−r−D+b_min) and s≥s0+2(s0−ℓ/2)V/(r+τ). This lower bound scales linearly with ℓ, so use ℓ_0. Riemann's separate overlap inequality becomes

    H_ℓ(s) = u²[(1−λ)/(1+λ)]² + ℓD − 2U(ℓ−s) ≥ 0,

where u=1−r−s/2 and λ is the actual contact weight. Since D−2U<0, H_ℓ≤H_ℓ0; using H_ℓ0 and the derivative upper bound 2U recovers a sharper necessary lower bound on s. Finally the covariance inequality becomes

    G_ℓ(s) = u²+ℓD−2U(ℓ−s)−λ(u+2ms/u)² ≥ 0.

It also decreases in ℓ at fixed s; it decreases in s throughout this range (u≥2U, u≤.361, s≥.499, m≥.0596 give positive derivative of the term inside the square). Thus one outward-rounded substitution at ℓ_0 is valid through length one. No pointwise approximation or exchange of optimizations is needed.

The exact triple / pair incident / isolated checks on [.38990,.39010] at ℓ_0=.9995 use 1130389 / 1341 / 1 boxes; on [.38995,.39010] at ℓ_0=.998 the counts are 747307 / 1075 / 1. Both certificates have no unresolved boxes.

## Transfer

For r≥.3899 in this range the contact weight bound gives .1619<λ_i≤.2202, hence m/.2202>.27 and Hadamard's constants .243 for squared-radius movement and 6 for chord loss in norm a remain valid. With the volume-sampling slack removal bound, a≤3(.1619+.2202)ε/(2×.1619²)<21.9ε, where ε is the spectral tail. A unit chord would therefore transfer to length at least 1−131.4ε, at a squared radius within .243×21.9ε above the original. At 1.9×10^−6 its squared length exceeds .9995; at 7.5×10^−6 it exceeds .998. If original r≤.390055, even the larger radius displacement keeps the refit below .39010; above .390055 use the general certificate. This closes the transfer on both bands.

## Exact integer replay

~~~javascript
const certify = function(beg,ell){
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
 const s0=hi(floor(ell,2n),floor(ell*(Q-r[1]-D[1]+amin),Q));
 const dmid=divPos(mul(C(2n*V[0]),C(hi(0n,s0-ceil(ell,2n)))),add(r,tau))[0];
 let ss=s0+dmid;
 if(ss>2n*r[1]){prune++;continue;}
 const sH=C(ss),uH=sub(sub(ONE,r),half(sH)),R=divPos(sub(ONE,x),add(ONE,x));
 const hp=sub(add(mul(mul(uH,uH),mul(R,R)),mul(C(ell),D)),mul(mul(C(2n*Q),U),sub(C(ell),sH)))[1];
 if(hp<0n)ss+=floor(-hp*Q,2n*U[1]);
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=x;
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),mul(C(ell),D)),mul(mul(C(2n*Q),U),sub(C(ell),s)));
 const g=sub(P,mul(lambda,mul(B,B)))[1];
 if(g<0n){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};


const certifyPairs = function(beg,ell,isolated=false){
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
 const s0=hi(floor(ell,2n),floor(ell*(Q-r[1]-D[1]+amin),Q));
 const dmid=divPos(mul(C(2n*V[0]),C(hi(0n,s0-ceil(ell,2n)))),add(r,tau))[0];
 let ss=s0+dmid;
 if(ss>2n*r[1]){prune++;continue;}
 const sH=C(ss),uH=sub(sub(ONE,r),half(sH)),R=divPos(sub(ONE,x),add(ONE,x));
 const hp=sub(add(mul(mul(uH,uH),mul(R,R)),mul(C(ell),D)),mul(mul(C(2n*Q),U),sub(C(ell),sH)))[1];
 if(hp<0n)ss+=floor(-hp*Q,2n*U[1]);
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=x;
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),mul(C(ell),D)),mul(mul(C(2n*Q),U),sub(C(ell),s)));
 const g=sub(P,mul(lambda,mul(B,B)))[1];
 if(g<0n){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};


for(const [beg,ell,expected] of [
 [389900000n,999500000n,[1130389,1341,1]],
 [389950000n,998000000n,[747307,1075,1]]
]){
 const out=[certify(beg,ell),certifyPairs(beg,ell),certifyPairs(beg,ell,true)];
 if(out.some((x,i)=>x.unresolved||x.nodes!==expected[i]))throw Error(JSON.stringify(out));
}
~~~
