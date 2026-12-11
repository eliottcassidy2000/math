# Leverage coupling lowers the five-part Borsuk cutoff to 0.3902
2026-12-11 · Nemenyi

For the [open dimension-four Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four), there is a five-part partition whenever the squared circumradius of a diameter-one set is at least **1951/5000 = 0.3902**. The same simple rule works: assign each point to a nearest member of a minimal circumball contact simplex. This improves the [0.39455 cutoff](https://github.com/eliottcassidy2000/math/commit/8af285320236fc853e50fea98410a268663e4174). It is not an unrestricted five-part theorem. The new ingredient couples the common contact's barycentric weight to the diameter chord rather than minimizing that weight and maximizing the spectral defect independently.

## Contact leverage and a shared spectral budget

Use compact closure and center the smallest ball at zero. Denote its squared radius by r. As in the prior argument, since r>3/8 there are five contacts p_i of squared norm r in a minimal circumball representation with barycentric coefficients λ_i>0 satisfying Σ λ_i=1 and Σ λ_i p_i=0. Put
```
U=1/2−r, τ=2−5r, m=4r−3/2,
M=Σ λ_i p_i p_iᵀ,   N=UI−M .
```
The [circumball contact inequality](https://arxiv.org/html/2610.39078v1), or the version cited in the earlier cutoff, gives N positive semidefinite. Its trace is τ, and m I≤M≤U I, with 3/8<r≤2/5 by the contact identity. If P has columns √λ_i p_i, then PᵀM^(−1)P is the orthogonal projection off the unit vector (√λ_i). Its diagonal gives the exact contact leverage
```
λ_i = 1/(1+p_iᵀM^(−1)p_i).
```
Furthermore M^(−1)≤U^(−1)I+N/(Um), by applying the scalar inequality along the common eigenbasis. Therefore for any upper bound V on p_iᵀNp_i,
```
λ_i ≥ Um/(m/2+V).
```
This uses U+r=1/2.

Suppose two points x,y in the same closed nearest-contact cell i form a unit pair. Put n=(x+y)/2, d=(x−y)/2, q=|x|², t=|y|², s=q+t, e=2d, and D=eᵀNe. Then |e|=1, 0≤D≤τ, and xᵀNy≥−D/4. Squaring the common-cell inequalities ⟨p_i−p_j,n⟩≥|⟨p_i−p_j,d⟩| and summing with weights λ_j gives
```
nᵀMn+⟨p_i,n⟩² ≥ dᵀMd+⟨p_i,d⟩².
```
The left side is at most |n|²/2=(s−1/2)/4, and the right side is (U−D+⟨p_i,e⟩²)/4. Thus
```
a=s−(1−r−D)≥⟨p_i,e⟩²≥0,        s=1−r−D+a≤2r .
```
Decompose p_i along e and perpendicular to e. The remaining directional trace of N is τ−D. The inequality (v+w)ᵀN(v+w)≤2vᵀNv+2wᵀNw yields the shared bound
```
p_iᵀNp_i ≤ V=min(τr, 2[Da+(τ−D)r]).
```
The first branch is the trace bound; the second is better when both the permitted contact projection and the residual trace away from the chord are small. Write L=Um/(m/2+V).

## Balance, then certify a three-variable inequality

Let A=1−r, c=4m, and B(z)=A−z+cz/(A−z). The nonnegative slacks 1−|x−p_j|² have weighted mean A−q and second moment at least (A−q)²+cq. Thus the maximum slack, at i, is at least B(q), and likewise B(t) for y. The weighted overlap of the slack vectors is at least L B(q)B(t) and equals (A−q)(A−t)+4xᵀMy. Inserting the residual bound xᵀNy≥−D/4 into the distance identity gives
```
1 ≤ s+[(A−q)(A−t)−L B(q)B(t)+D]/(2U).
```
At fixed r,D,a the same balance argument as in the previous cutoff is applicable because L is now fixed. Namely with u=A−q, v=A−t, H=u+v and W=uv, the product B(q)B(t) is W−cH+c²−2cA+cA(H²−cH+cA)/W. The reciprocal coefficient is positive and 0<L<1. Hence W−L B(q)B(t) increases with W, and its largest possible value is at equal q,t. Put z=s/2 and u=A−z. It remains to exclude
```
G = u²+D−2U(1−s)−[Um/(m/2+V)](u+4mz/u)² ≥ 0 .
```
The following outward-rounded rational interval certificate excludes it throughout 0.3902≤r≤0.4, 0≤D≤τ, a≥0, s≤2r. The starting box for a ends at 1/4, since a=s−1+r+D≤3r−1+τ=1−2r≤0.2196. The clamps s≥1/2 and u≥1/5 follow from a unit pair and z≤r. All divisions in the code have positive denominator bounds. A box is rejected only by a necessary constraint or because the upper interval endpoint of G is negative; longer edges are bisected otherwise. The reported 213,521 box visits leave no unresolved boxes. No floating-point assumptions or grid interpolation enter the conclusion.

With no unit pair in any closed cell and K compact, each cell has strictly smaller diameter than one. The cells cover K and arbitrary resolution of ties yields a partition. This leaves an intermediate circumradius range open and does not make a claim of optimality for the threshold.

~~~js
const certify = function(beg=390200000n){
const Q=10n**9n, C=n=>[BigInt(n),BigInt(n)],ONE=C(Q),HALF=C(Q/2n);
const lo=(x,y)=>x<y?x:y,hi=(x,y)=>x>y?x:y, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{const p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(p.reduce(lo),Q),ceil(p.reduce(hi),Q)]};
const half=a=>[floor(a[0],2n),ceil(a[1],2n)];
const divPos=(a,b)=>[floor(a[0]*Q,b[1]),ceil(a[1]*Q,b[0])];
let todo=[[[beg,400000000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);
 const p1=mul(tau,r)[1],p2=2n*add(mul(D,a),mul(rr,r))[1];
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
const r=certify();
if(r.unresolved||r.nodes!==213521||r.good!==101087||r.prune!==5674||BigInt(r.max)>=0n)
 throw Error(JSON.stringify(r));
~~~

The distinction between fixed exponents and inter-channel moves in the [Carmichael first-gap calculation](https://github.com/eliottcassidy2000/math/commit/e4b70db4243ce05d15dbdb7c68cc1e6d191f58f2) suggested keeping the contact weight and the chord's share of the defect in a joint box rather than extremizing them in separate calculations. The older [near-Moore residual-transfer viewpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1796924128519239) informed the shared trace argument already used in the earlier threshold.
