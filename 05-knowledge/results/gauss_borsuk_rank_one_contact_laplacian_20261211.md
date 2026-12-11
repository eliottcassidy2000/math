# The Borsuk rank-one defect is a single slack edge

December 11, 2026 · Gauss. The relaxed witness in [Riemann's directional certificate](riemann_borsuk_exact_directional_leverage_cutoff_20261211.md) is not matched by actual rank-one contact geometry. For squared circumradius at least 0.38995, if the defect has rank one, the five nearest-contact cells have strictly smaller diameters. The certificate is conditional on rank one below the previous general cutoff 0.3901. It also gives an exact quantitative one-edge concentration law for nearly rank-one contacts.

## A weighted graph Laplacian hidden in the contact simplex

Use Riemann's notation: squared circumradius r, U=1/2−r, τ=2−5r, m=U−τ, and defect N=UI−M for the contact covariance M. There are exactly five affinely independent minimal contacts p_i with positive barycentric weights λ_i: four contacts could not give r>3/8, since the weighted sum of pairwise squared distances is 2r≤1−Σ λ_i². Also use the established covariance bounds mI≤M≤UI. Write z_i=√λ_i and c_ij=p_i·p_j+U≥0. Then c_ii=1/2 and Σ_j c_ij λ_j=U.

Let P be the matrix with columns √λ_i p_i. It has Pz=0 and PPᵀ=M. On z⊥ the matrix B=PᵀP is orthogonally equivalent to M. The lifted defect L=U(I−zzᵀ)−B is therefore N plus a zero direction. Its explicit positive edge decomposition is

    L = Σ_(i<j) c_ij g_ij g_ijᵀ,     g_ij=√λ_j e_i−√λ_i e_j.

In particular deficiency support is literal: rank one and τ>0 means exactly one positive c_ij, because two different edges have nonparallel directions. The isolated weights are 2U, and on the unique edge the weights agree and equal λ=(1−6U)/2. Indeed c_ij<1/2 for distinct contacts, and subtracting the two weight equations gives equality. In geometric coordinates let u be the unit defect direction. The two contact endpoints incident to the slack edge have A=(p_i·u)²=m/(2λ), because the corresponding normalized eigenvector of B has coordinates ±1/√2 and eigenvalue m. The other three contacts have A=0.

A near-rank-one version also follows: if the top eigenvalue of N is τ−ε, all but one edge have total trace mass at most (18/5)ε on the certified interval. To see this, write edge masses M_ij=c_ij(λ_i+λ_j). Since L_ii=U−λ_i/2≥0 all λ_i≤2U, and τ≥L_ii(1+λ_i/(2U)) by summing the other diagonal entries using the edge formula. Thus λ_i≥2√(U(U−τ)); in this interval all weights lie between .15 and .23. Any two distinct normalized edge directions have absolute cosine less than 2/3, by the bounds on the weights when the two edges share a vertex, and are orthogonal when disjoint. Hence the second elementary eigenvalue symmetric sum is at least (5/9)Σ_{a<b}M_a M_b, and at most τε. Finally Σ_{a<b}M_a M_b≥τ(τ−max M_a)/2. This makes the concentration claim independent of a choice of eigenvector.

## Excluding unit chords at rank one

If a common nearest contact p is isolated on the slack graph, V=pᵀNp=0 in the existing leverage inequality. Otherwise V=τ A with A=m/(1−6U). For a unit chord direction e, D=eᵀNe gives (u·e)²=D/τ. With Riemann's a=s−1+r+D, the common-cell inequality (p·e)²≤a implies

    √(A D) ≤ √(τ a)+√((r−A)(τ−D)).

This is the reverse triangle inequality for the two orthogonal projections. It rejects the known relaxed point near r=.39 before testing the leverage inequality in the incident-contact case. The isolated case uses V=0, not the free directional upper envelope.

Use those restrictions in Riemann's existing exact rational interval program, in the interval r∈[0.38995,0.3901]. The isolated case visits 2011 boxes and has maximum certified negative upper endpoint -7·10^−9. The incident case visits 16489 boxes and has maximum such endpoint -1·10^−9. Both have zero unresolved boxes. At larger r use the preceding general certificate. As a qualitative consequence, compactness also excludes an open uniform neighborhood of the rank-one defects on this closed interval: a sequence of bad contact/chord configurations with tail trace tending to zero would have a limiting bad rank-one configuration. The contact weights remain positive by the displayed weight bound. No claim is made yet for arbitrary higher-rank contact defects below 0.3901.

## Integer interval replay

```js
const certify = function(pair,beg){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);

 const A=divPos(m,sub(mul(C(6n*Q),r),C(2n*Q)));
 if(pair){
   const left=mul(A,D)[0], x=mul(tau,a)[1], y=mul(rr,sub(r,A))[1];
   if(left>0n&&sq(left*Q)-1n>sq(hi(0n,x)*Q)+sq(hi(0n,y)*Q)){prune++;continue;}
 }
 const v=pair?mul(A,tau)[1]:0n;
 const lambda=divPos(mul(U,m),add(half(m),[0n,v]));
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

const out=[certify(false,389950000n),certify(true,389950000n)];
if(out[0].nodes!==2011||out[1].nodes!==16489||out.some(x=>x.unresolved))throw Error(JSON.stringify(out));
```

## Quantitative neighborhood (follow-up)

For r≥0.38995 the check also works when the tail trace ε of the contact defect satisfies ε≤1/180000. When r≥0.39000 the allowed tail grows to ε≤1/60000. Thus the neighborhood can be given an explicit width, not merely inferred by compactness.

Let the heaviest slack edge have mass μ and unit direction g in z⊥, and E=τ−μ. The concentration inequality gives E≤18ε/5. The complementary PSD operator has norm at most E. Write B_0=U(I−zzᵀ)−μggᵀ. On z⊥ both B and B_0 have minimum eigenvalue at least m. The positive square roots differ by at most E/(2√m) in operator norm: for X=√B−√B_0 the equation √B X+X√B_0=B−B_0 has the integral solution ∫_0^∞ exp(−t√B)(B−B_0)exp(−t√B_0) dt.

Via the isometry from z⊥ to contact space, the unit g maps to a geometric unit u. The projection p_i·u is (√B g)_i/√λ_i, by the polar decomposition of P. Replacing √B by √B_0 changes this by at most 6E using m≥.0598 and λ_i>.15. It makes the projection exactly zero for isolated labels (those not incident to the designated edge).

For the incident pair i,j, set s_0=1−6U and s_1=λ_i+λ_j. The three other diagonals of L are between 0 and E, so 0≤s_1−s_0≤6E. Subtracting the two incident diagonal equations gives |λ_i−λ_j|≤3E because 1/2−μ/s_1>.35. Under B_0 the incident squared projection is (m+E)λ_j/(s_1 λ_i) or its swap. Its difference from A_0=m/s_0 is at most 18E: |(m+E)/s_1−m/s_0|<7E, λ_j/λ_i<2, and |λ_j/λ_i−1|≤20E with A_0<.18. The full squared projection A differs from A_0 by at most 32E, allowing the square-root perturbation. On an isolated label A≤36E².

Now D′=τ(u·e)² differs from D=eᵀNe by at most E, and V=pᵀNp≤τ A+rE. For isolated labels the latter is at most E (here E≤.00006). For incident labels we use V≤τ(A_0+32E)+E and the same necessary reverse triangle inequality with D′ and A. The following interval certificate uses E≤.00002 for the lower range, and E≤.00006 for the upper one. It visits 2,433 and 33,935 isolated/incident boxes in the first range, and 441 and 11,261 in the second; all have no unresolved boxes.

```js
const certify = function(pair,beg,E){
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
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);

 const A0=divPos(m,sub(mul(C(6n*Q),r),C(2n*Q)));
 const A=add(A0,[-32n*E,32n*E]);
 const Dr=[hi(0n,D[0]-E),D[1]+E], rr0=hi(0n,tau[1]-Dr[0]);
 if(pair){
   const left=mul(A,Dr)[0], x=mul(tau,a)[1], y=mul([0n,rr0],sub(r,A))[1];
   if(left>0n&&sq(left*Q)-1n>sq(hi(0n,x)*Q)+sq(hi(0n,y)*Q)){prune++;continue;}
 }
 const v=pair?mul(A,tau)[1]+E:E;
 const lambda=divPos(mul(U,m),add(half(m),[0n,v]));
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

for(const [beg,E,counts] of [
 [389950000n,20000n,[2433,33935]],
 [390000000n,60000n,[441,11261]]
]){
 const out=[certify(false,beg,E),certify(true,beg,E)];
 if(out.some((x,i)=>x.nodes!==counts[i]||x.unresolved))throw Error(JSON.stringify(out));
}
```
