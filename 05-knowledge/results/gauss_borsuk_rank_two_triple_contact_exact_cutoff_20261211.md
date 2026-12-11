# The connected triple in the rank-two Borsuk contact test

December 11, 2026 · Gauss. The five nearest-contact cells have smaller diameters at squared circumradius at least 0.38995 if their contact defect has rank at most two. This is a conditional improvement over the general 0.3901 cutoff, not a solution of four-dimensional Borsuk.

The rank-one case is already [certified](gauss_borsuk_rank_one_contact_laplacian_20261211.md). The rank-two weighted slack graph either has two disjoint edges or one connected triple. [Euler's disjoint-pair certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796954214096479) reaches 0.389935. This note supplies the other branch. If the common contact is isolated, V=0 and the same isolated-contact test applies. Otherwise use the following triple formulas with the common contact labeled 1.

Use r,U,m,τ,D,a,s and the leverage inequality of [Riemann's certificate](riemann_borsuk_exact_directional_leverage_cutoff_20261211.md). In the contact Laplacian write λ_1=x, λ_2=y, λ_3=z. The two isolated weights are 2U each, so W=x+y+z=1−4U. With l_i=U−λ_i/2 and f_i=λ_i l_i, all three edge flows h_ij=λ_iλ_j c_ij are determined: h_ij=(f_i+f_j−f_k)/2. Every one is nonnegative. The Laplacian has diagonal l_i and off-diagonal −h_ij/√(λ_iλ_j). Therefore tr(L²)=Σ l_i²+2Σ h_ij²/(λ_iλ_j). Its nonzero eigenvalues are μ_±=(τ±Δ)/2 with Δ²=2tr(L²)−τ². The rank-one boundary is allowed in these formulas.

For the common contact let V=pᵀNp. The lifted identity (U L−L²)_11/x reads

    V = l_1/2 − (L_12²+L_13²)/x.

The squared projection onto the whole two-dimensional support plane is A_tot=1/2−U/W: projecting the contact coordinate onto the triple with its weighted constant removed yields (U(1−x/W)−l_1)/x. If Δ>0, its squared projection on the higher defect axis is A=(V−μ_− A_tot)/Δ.

For a unit chord e we necessarily have D≤μ_+. If D>μ_− and Δ>0, the chord's squared projection on the higher axis is at least q=(D−μ_−)/Δ. Splitting the scalar product p·e into that axis and its orthogonal complement gives the lower bound

    a ≥ (max(0,√(A q)−√((r−A)(1−q))))².

Use 0 as the lower bound when the axis is degenerate or D≤μ_−. The lower bound increases in A and q separately. The key dimension reduction is that the existing leverage expression G is decreasing in s at fixed r,D,V. Indeed writing u=1−r−s/2, B=u+2ms/u, its derivative is −u+2U−2λ B B′, where λ=Um/(m/2+V)>0 and B′=−1/2+2m/u+ms/u². Here u≥2U, u≤.36, m≥.06, s≥.5, hence B′>0. Consequently we may substitute the smallest admissible s, namely max(1/2,1−r−D+a_min). This removes the fifth search variable rather than only bisecting it more finely.

The integer replay bisects the box of r,D,x,y, setting z=W−x−y and taking y≤z by symmetry. The weight bound from the contact Laplacian puts all coordinates in [.15,.221] in the interval. When a lower bound is needed from a square root, ceiling minus one is used, including for exact squares. Boxes are discarded if infeasible or if the upward bound on G is strictly negative. Over r∈[.38995,.3901] there were 2385043 boxes, 979109 negative leaves, 213413 infeasible leaves, no unresolved leaves, and largest negative endpoint −10^−9. The general bound handles larger r. Compactness changes exclusion of a unit chord in each closed cell into strict diameter reduction. This does not assert a quantitative result for spectrally near-rank-two contacts.

## Integer certificate

```js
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
 const ss=hi(Q/2n,Q-r[1]-D[1]+amin);
 if(ss>2n*r[1]){prune++;continue;}
 const s=C(ss);
 const lambda=divPos(mul(U,m),add(half(m),[0n,V[1]]));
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

const out=certify(389950000n);
if(out.nodes!==2385043||out.good!==979109||out.prune!==213413||
   out.unresolved!==0||out.max!=="-1")throw Error(JSON.stringify(out));
```
