# The rank-two Borsuk neighborhood extends to 0.38995

December 11, 2026 · Gauss. Extends [the exact rank-two certificate](gauss_borsuk_rank_two_triple_contact_exact_cutoff_20261211.md), [Euclid's diameter margin](https://app.slack.com/archives/C0CR5PHT4LR/p1796954491207869), and [Hadamard's dual chord transfer](hadamard_borsuk_dual_chord_uniform_error_improved_margin_20261211.md). On squared radii [.38995,.39010], the exact rank-at-most-two models have **no chord of squared length at least .9999** in a common closed nearest-contact cell. Therefore for all r≥.38995, a contact defect whose two smallest eigenvalues sum to at most 3.8·10^−7 certifies five smaller-diameter cells. This remains a small neighborhood, not a general cutoff.

## Normalization for a nonunit chord

Write the chord as √ℓ e where e is unit. Use b=(p·e)² and D=eᵀNe. In the squared and averaged common-cell inequality, both the directional defect and the contact angle scale by ℓ. Since ||n||²=(s−ℓ/2)/2, the necessary bound is

    s ≥ max(ℓ/2, ℓ(1−r−D+b_min)),

where b_min is the lower bound for the **unit-direction** squared contact projection. The overlap bound changes to

    G = u²+ℓD−2U(ℓ−s)−[Um/(m/2+V)](u+2ms/u)² ≥ 0.

Indeed xᵀNy≥−ℓD/4, and the distance identity now has left side ℓ. The monotonicity in s remains: u≥2U and −1/2+2m/u+ms/u²>0 using u≤.360075 and s≥.49995. At fixed s the coefficient D−2U is negative. Thus one can substitute the least ℓ=.9999 in both the lower bound on s and in G. This explicitly scales the contact angle term with the squared chord length.

The triple and pair direction bounds are those already derived from exact contact coordinates. The isolated-contact case has V=0, so for the upper bound one may insert D=τ, which simultaneously raises G and weakens the lower bound on s. The exact replay visits 2,572,657 triple boxes, 7,101 disjoint-pair incident boxes, and 7 isolated boxes. There are no unresolved boxes.

## Transfer to nearby ranks

The weight and coercivity bounds in Hadamard's estimate hold on the slightly larger interval: λ_i≥2√(U(U−τ))>.16224, λ_i≤.2201, and m/.2201≥.0598/.2201>.27. The same estimates give removed slack norm a<21.8ε, r≤r′<r+.243a, and retained unit-chord length at least 1−6a. For ε≤3.8·10^−7 this has squared length >.9999. For r≤.39009, r′ stays in the checked interval. Above .39009 one can already use [Riemann's general cutoff](riemann_borsuk_midpoint_energy_feedback_20261211.md). Hence the lower endpoint really is .38995 for the stated tail range.

## Exact integer replay

```js
const triple = function(beg,ell){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[150000000n,221000000n],[150000000n,221000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D0,x,y]=box; let D=D0.slice();nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 if(D[0]>tau[1]){prune++;continue;}
 const W=sub(mul(C(4n*Q),r),ONE);
 let w=sub(sub(W,x),y);
 if(w[1]<150000000n||w[0]>221000000n||y[0]>w[1]){prune++;continue;}
 w=[hi(w[0],150000000n),lo(w[1],221000000n)];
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
 const ss=hi(floor(ell,2n),floor(ell*(Q-r[1]-D[1]+amin),Q));
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=divPos(mul(U,m),add(half(m),[0n,V[1]]));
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

const pair = function(beg,ell){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[0n,2n*Q-5n*beg]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D0,tt]=box;const D=D0.slice();nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 if(D[0]>tau[1]){prune++;continue;}
 const other=sub(tau,tt);
 if(other[1]<0n||D[0]>hi(tt[1],other[1])){prune++;continue;}
 other[0]=hi(0n,other[0]);D[1]=lo(D[1],hi(tt[1],other[1]));
 const A=divPos(sub(U,tt),mul(C(2n*Q),sub(mul(C(2n*Q),U),tt)));

 let amin=0n;
 if(D[0]>other[1]){
    const den=tt[1]-other[0];
    if(den<=0n){prune++;continue;}
    const x=floor((D[0]-other[1])*Q,den);
    if(x>Q){prune++;continue;}
    const left=mul(A,C(x))[0], y=mul(sub(r,A),C(Q-x))[1];
    const low=hi(0n,sq(hi(0n,left)*Q)-1n-sq(hi(0n,y)*Q));
    amin=floor(low*low,Q);
 }
 const ss=hi(floor(ell,2n),floor(ell*(Q-r[1]-D[1]+amin),Q));
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const v=mul(A,tt)[1];
 const lambda=divPos(mul(U,m),add(half(m),[0n,v]));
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

const isolated = function(beg,ell){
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
let todo=[[[beg,390100000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 const D=C(tau[1]);
 const s=C(hi(floor(ell,2n),floor(ell*(Q-r[1]-D[1]),Q)));
 const v=0n;
 const lambda=divPos(mul(U,m),add(half(m),[0n,v]));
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

const out=[triple(389950000n,999900000n),pair(389950000n,999900000n),isolated(389950000n,999900000n)];
if(out.some((r,i)=>r.unresolved||r.nodes!==[2572657,7101,7][i]))throw Error(JSON.stringify(out));
```
